#!/usr/bin/env python3
"""Solve Finley et al. (2018) spine models with the Rust static solver (ROADMAP 4.1, 4.11)
and compare with C++ FEBio on the same prepared .feb file.

Compared: equations, converged time steps, equilibrium iterations of every step,
augmentations, the spine QoIs (rigid-body rotation, intradiscal pressure, facet contact
force; rust/bench/qoi.py definitions; FEBio's from its 12-digit log and float32 plot
file) and wall time.

usage: fsolve.py --febio PATH/febio4 --workdir DIR [--models 59F_L45_hybrid,...]
                 [--threads 4] [--solver pardiso] [--max-residual 1e20] [--json out.json]
"""
import argparse
import json
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(HERE, "..", "finley"))
sys.path.insert(0, os.path.join(HERE, ".."))
import run_finley as F  # noqa: E402
import qoi as Q  # noqa: E402


def febio_steps(log):
    """[(time, iterations)] of the converged steps (failed attempts not counted)."""
    it, out = 0, []
    for line in log.splitlines():
        if "------- converged at time" in line:
            out.append((float(line.split(":")[1]), it))
            it = 0
        elif line.startswith("Retrying time step"):
            it = 0
        elif re.match(r"\s*Nonlinear solution status: time=", line):
            it += 1
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--febio", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--models", default="59F_L45_hybrid")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--solver", default="pardiso")
    ap.add_argument("--max-residual", type=float, default=0.0,
                    help="add <max_residual> to the Control block of both runs (FEBio option; "
                         "a step whose squared residual norm reaches it is retried)")
    ap.add_argument("--json")
    a = ap.parse_args()
    os.makedirs(a.workdir, exist_ok=True)
    src = F.unpack(a.workdir)
    subprocess.run(["cargo", "build", "--release", "--quiet", "--example", "solve"],
                   cwd=os.path.join(ROOT, "rust", "febio_core"), check=True)
    exe = os.path.join(ROOT, "rust", "febio_core", "target", "release", "examples", "solve")
    results = []
    for model in a.models.split(","):
        feb = F.prepare(src, a.workdir, model)
        if a.max_residual > 0:
            text = open(feb, encoding="latin-1").read()
            if "<max_residual>" not in text:
                text = text.replace("<Control>", f"<Control>\n\t\t<max_residual>{a.max_residual:g}</max_residual>", 1)
                open(feb, "w", encoding="latin-1").write(text)
        fr = F.run(a.workdir, feb, "febio", os.path.abspath(a.febio), a.solver, a.threads, 0)
        flog = open(os.path.join(a.workdir, "febio_r0", model + ".log"), encoding="latin-1").read()
        fsteps = febio_steps(flog)
        t0 = time.time()
        p = subprocess.run([exe, feb, "--threads", str(a.threads)], capture_output=True, text=True)
        wall = time.time() - t0
        out = p.stdout.splitlines()
        rsteps = [(float(l.split()[1]), int(l.split()[2])) for l in out if l.startswith("step ")]
        rq = dict(rom_deg={}, idp={}, facet_force={})
        for l in out:
            v = l.split()
            if l.startswith("qoi rom"):
                rq["rom_deg"][v[2]] = float(v[3])
            elif l.startswith("qoi idp"):
                rq["idp"][v[2]] = float(v[3])
            elif l.startswith("qoi facet"):
                rq["facet_force"][v[2]] = float(v[3])
        neq = next((int(l.split()[1]) for l in out if l.startswith("equations")), None)
        same_t = len(fsteps) == len(rsteps) and all(abs(x[0] - y[0]) <= 1e-5 * max(abs(y[0]), 1e-3)
                                                   for x, y in zip(fsteps, rsteps))
        diff_steps = [i for i, (x, y) in enumerate(zip(fsteps, rsteps)) if x[1] != y[1]]
        fq = fr["qoi"] or dict(rom_deg={}, idp={}, facet_force={})
        # rigid bodies that do not move (fixed) are reported by both
        cmp = Q.compare(fq, rq)
        r = dict(model=model, rc=p.returncode, err=p.stderr[-500:], neq=(fr["neq"], neq),
                 steps=(len(fsteps), len(rsteps)), same_times=same_t,
                 iterations=(sum(x[1] for x in fsteps), sum(y[1] for y in rsteps)),
                 steps_with_other_iterations=diff_steps[:20],
                 wall=(fr["wall"], wall), qoi_febio=fq, qoi_rust=rq, qoi_rel_diff=cmp)
        results.append(r)
        print(f"{model}: equations {fr['neq']}/{neq}; steps {len(fsteps)}/{len(rsteps)} times "
              f"{'=' if same_t else '!='}; iterations {r['iterations'][0]}/{r['iterations'][1]} "
              f"({len(diff_steps)} steps differ); wall FEBio {fr['wall']:.1f}s, Rust {wall:.1f}s")
        for g in ("rom_deg", "idp", "facet_force"):
            print(f"   {g}: rel diff {cmp[g]}  febio {fq[g]}  rust {rq[g]}")
        if p.returncode:
            print("   rust:", p.stderr[-300:])
    if a.json:
        json.dump(results, open(a.json, "w"), indent=1)


if __name__ == "__main__":
    main()
