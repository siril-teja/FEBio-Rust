#!/usr/bin/env python3
"""Run the upstream FEBio test suite through febio-rs and compare with FEBio's gold standards
(OPEN_ITEMS V5).

The suite (github.com/febiosoftware/TestSuite) carries no licence file, so it is not vendored:
it is fetched at run time at a pinned commit. Every Verify/*.feb model is run with the Rust
core (one thread, no plot file). A model the core cannot run fails fast at input with the first
unsupported feature; those messages are grouped into a coverage table. Models that run are
compared with FEBio's Linux gold standards (code/linuxGoldStandards.py):

  steps, iters, rhs, refs   time steps, equilibrium iterations, residual evaluations and
                            stiffness reformations (exact match expected)
  data                      the last value of the model's first data record; for a model
                            with no <logfile> records, FEBio's test task logs solution_norm
                            (L2 norm of the total solution vector), which febio-rs prints
                            with -solution-norm

usage: run_testsuite.py [--exe febio-rs] [--src DIR] [--work DIR] [--jobs N] [--timeout S]
                        [--report FILE.md] [--json FILE.json] [--check]

--check exits non-zero unless every model in expected.txt (next to this script) runs and
matches its gold standard (statistics identical, data value within RTOL): the CI gate.
"""
import argparse
import ast
import collections
import json
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

REPO = "https://github.com/febiosoftware/TestSuite.git"
SHA = "91b07ac566a3338cd4ce2e934411c4e7f5ea8e41"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
RTOL = 1e-6  # data value agreement
# a reference below this is round-off zero (e.g. co11, co12: solution_norm ~ 5e-14), so the
# difference is taken as absolute
ZERO = 1e-10
# models whose counts differ from the gold standard for a known, investigated reason
NOTES = {
    "co16": "Coulomb stick-slip (mu = 0.99) on one symmetric facet pair: round-off differences grow "
            "exponentially over the run. FEBio's own Linux build here (PARDISO) gives "
            "[50, 496, 756, 67], also not the gold standard; data within 8e-6.",
    "co44": "Sliding-elastic stick-slip at mu = 0.99 (the sliding-elastic twin of co16): "
            "FEBio's own build here gives [50, 419, 606, 60], one residual evaluation from "
            "febio-rs; neither is the gold standard. Data within 2e-7.",
    "co48": "Two-pass sliding-elastic friction with slip_tol = 0: at first contact the slip "
            "increment of the secondary-pass points is zero, so their slip direction w/|w| is "
            "set by round-off (|w| ~ 1e-15, of opposite sign in FEBio and febio-rs). Off by "
            "one reformation; data within 2e-7.",
    "co21": "Two-pass friction; a separated node projects exactly onto an edge shared by two "
            "facets at equal distance, and the facet picked depends on the last bit of the "
            "positions (FEBio keeps the first). Off by one iteration; data within 3e-7.",
    "co37": "Facet-on-facet contact on Ogden: round-off differences grow over the run. "
            "FEBio's own build here gives [30, 348, 434, 48], also not the gold standard; "
            "data within 7e-4.",
    "ma26": "Reactive viscoelasticity: at a step's first evaluation (old positions) the "
            "trigger strain is round-off zero (~1e-16) against FEBio's threshold 10 eps, so "
            "whether a bond generation forms there depends on the last bits of F. FEBio's own "
            "build here gives [500, 1450, 1979, 1450] as febio-rs does; data within 7e-13.",
    "ma27": "As ma26 (distortion-dependent relaxation). FEBio's own build here gives "
            "[500, 1450, 1950, 1450] as febio-rs does; data within 2e-12.",
}


def fetch(src):
    """clone the suite at the pinned commit into src (or check an existing clone)"""
    if not os.path.isdir(os.path.join(src, ".git")):
        os.makedirs(src, exist_ok=True)
        subprocess.run(["git", "init", "-q", src], check=True)
        subprocess.run(["git", "-C", src, "remote", "add", "origin", REPO], check=True)
    head = subprocess.run(["git", "-C", src, "rev-parse", "HEAD"], capture_output=True, text=True)
    if head.stdout.strip() != SHA:
        subprocess.run(["git", "-C", src, "fetch", "-q", "--depth", "1", "origin", SHA], check=True)
        subprocess.run(["git", "-C", src, "checkout", "-q", "FETCH_HEAD"], check=True)


def gold(src):
    """stdResults of code/linuxGoldStandards.py, read as data (never executed)"""
    text = open(os.path.join(src, "code", "linuxGoldStandards.py")).read()
    tree = ast.parse(text)
    for node in tree.body:
        if isinstance(node, ast.Assign) and node.targets[0].id == "stdResults":
            return ast.literal_eval(node.value)
    return {}


STATS = [
    ("steps", "Number of time steps completed"),
    ("iters", "Total number of equilibrium iterations"),
    ("rhs", "Total number of right hand evaluations"),
    ("refs", "Total number of stiffness reformations"),
]


def last_record_value(log):
    """FEBio test-runner rule: line 5 after the last 'Data Record #1', second field"""
    val, line_no, inside = None, 0, False
    for line in log.splitlines():
        if "Data Record #1" in line:
            inside, line_no = True, 0
        elif inside:
            line_no += 1
            if line_no == 5:
                parts = line.split()
                val = parts[1] if len(parts) > 1 else None
                inside = False
    return val


def run_one(exe, feb, work, timeout):
    name = os.path.basename(feb)[:-4]
    log = os.path.join(work, name + ".log")
    if os.path.exists(log):
        os.remove(log)
    cmd = [exe, "-i", feb, "-o", log, "-plot-format", "none", "-qoi", "none",
           "-threads", "1", "-silent", "-solution-norm"]
    r = {"name": name}
    try:
        p = subprocess.run(cmd, cwd=os.path.dirname(feb), capture_output=True, text=True,
                           timeout=timeout)
        r["rc"] = p.returncode
        err = (p.stderr.strip().splitlines() or [""])[-1]
        r["err"] = err.split(".feb: ", 1)[-1][:200]
        m = re.search(r"solution_norm = (\S+)", p.stdout)
        r["norm"] = float(m.group(1)) if m else None
    except subprocess.TimeoutExpired:
        r["rc"], r["err"], r["norm"] = "timeout", "timeout", None
    if os.path.exists(log):
        text = open(log, errors="replace").read()
        for k, pat in STATS:
            m = re.search(pat + r"[ .]*:\s*(\d+)", text)
            if m:
                r[k] = int(m.group(1))
        r["normal"] = "N O R M A L   T E R M I N A T I O N" in text
        r["record"] = last_record_value(text)
    else:
        r["normal"] = False
    return r


def blocker(err):
    """group input errors by feature: drop ids, block names and numbers"""
    e = re.sub(r"\((block|domain) [^)]*\)+", "", err)
    e = re.sub(r'Other\("([^"]*)"\)', r"\1", e)
    e = re.sub(r"\b\d+(\.\d+)?\b", "N", e)
    return re.sub(r"\s+", " ", e).strip()


def compare(r, g):
    """(stats match, data relative error or None)"""
    ours = [r.get(k) for k, _ in STATS]
    stats_ok = ours == list(g[1:5])
    data = r["record"] if r.get("record") is not None else r.get("norm")
    try:
        ref, val = float(g[6]), float(data)
        rel = abs(val - ref) / (abs(ref) if abs(ref) >= ZERO else 1.0)
    except (TypeError, ValueError):
        rel = None
    return stats_ok, rel


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--exe", default=os.path.join(ROOT, "rust", "febio_core", "target", "release", "febio-rs"))
    ap.add_argument("--src", default=os.path.join(ROOT, "rust", "bench", "results", "testsuite", "src"))
    ap.add_argument("--work", default=os.path.join(ROOT, "rust", "bench", "results", "testsuite", "run"))
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--timeout", type=float, default=600)
    ap.add_argument("--report", default=os.path.join(HERE, "REPORT.md"))
    ap.add_argument("--json")
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()

    fetch(a.src)
    os.makedirs(a.work, exist_ok=True)
    g = gold(a.src)
    verify = os.path.join(a.src, "Verify")
    febs = sorted(os.path.join(verify, f) for f in os.listdir(verify) if f.endswith(".feb"))
    with ThreadPoolExecutor(max(1, a.jobs)) as ex:
        res = list(ex.map(lambda f: run_one(a.exe, f, a.work, a.timeout), febs))
    if a.json:
        json.dump(res, open(a.json, "w"), indent=1)

    ran = [r for r in res if r["normal"]]
    errored = [r for r in res if not r["normal"] and r["rc"] == 1]
    blocked = [r for r in res if not r["normal"] and r["rc"] != 1]
    rows, n_stats, n_data = [], 0, 0
    for r in ran:
        gr = g.get(r["name"])
        if gr is None:
            rows.append((r["name"], [r.get(k) for k, _ in STATS], None, None, None))
            continue
        ok, rel = compare(r, gr)
        n_stats += ok
        n_data += rel is not None and rel <= RTOL
        rows.append((r["name"], [r.get(k) for k, _ in STATS], list(gr[1:5]), ok, rel))
    hist = collections.Counter(blocker(r["err"]) for r in blocked)

    out = []
    w = out.append
    w("# FEBio test suite through febio-rs\n")
    w(f"Generated by `rust/bench/testsuite/run_testsuite.py` against "
      f"[febiosoftware/TestSuite]({REPO[:-4]}) at `{SHA[:7]}` (not vendored: no licence file). "
      f"Gold standards: `code/linuxGoldStandards.py`.\n")
    w("| | models |\n|---|---|")
    w(f"| Verify models | {len(res)} |")
    w(f"| run to normal termination | {len(ran)} |")
    w(f"| with a gold standard | {sum(1 for x in rows if x[2] is not None)} |")
    w(f"| steps/iters/rhs/refs identical | {n_stats} |")
    w(f"| data value within {RTOL:g} | {n_data} |")
    w(f"| error termination (ran, did not converge) | {len(errored)} |")
    w(f"| refused at input (unsupported feature) | {len(blocked)} |\n")
    w("## Models that run\n")
    w("Statistics are `[steps, iters, rhs, refs]`. Data is the relative difference of the "
      "final data value (`solution_norm` when the model defines no data record); the absolute "
      f"difference when the gold value is round-off zero (below {ZERO:g}).\n")
    w("| model | febio-rs | FEBio gold | stats | data rel. diff |\n|---|---|---|---|---|")
    for name, ours, ref, ok, rel in rows:
        w(f"| {name} | {ours} | {ref if ref else '—'} | "
          f"{'—' if ok is None else ('same' if ok else 'differs')} | "
          f"{'—' if rel is None else f'{rel:.1e}'} |")
    notes = [(n, NOTES[n]) for n, _, _, ok, _ in rows if ok is False and n in NOTES]
    if notes:
        w("\nNotes on models whose statistics differ:\n")
        for n, t in notes:
            w(f"- {n}: {t}")
    if errored:
        w("\n## Error terminations\n")
        for r in errored:
            w(f"- {r['name']}: {r['err']}")
    w("\n## First unsupported feature (models refused at input)\n")
    w("| models | first blocker |\n|---|---|")
    for e, n in hist.most_common():
        w(f"| {n} | {e.replace('|', '/')} |")
    open(a.report, "w").write("\n".join(out) + "\n")
    if a.check:
        expected = [x.split("#")[0].strip() for x in open(os.path.join(HERE, "expected.txt"))]
        good = {name for name, _, ref, ok, rel in rows if ok and rel is not None and rel <= RTOL}
        bad = [x for x in expected if x and x not in good]
        if bad:
            print("models no longer matching FEBio's gold standards: " + ", ".join(bad))
            return 1
    print(f"{len(ran)}/{len(res)} ran; stats identical {n_stats}, data within {RTOL:g} {n_data}; "
          f"report: {a.report}")


if __name__ == "__main__":
    sys.exit(main())
