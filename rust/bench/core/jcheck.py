#!/usr/bin/env python3
"""Check the Rust FE core (ROADMAP 4.3-4.6) against C++ FEBio.

Runs the first --steps steps of a Finley et al. (2018) model with febio4 and writes, with
12 significant digits (FEBio log data records), the nodal displacements and internal
forces, per element J and the Cauchy stress averaged over the integration points, and the
rigid bodies' center of mass, rotation and reactions. From the reference mesh and FEBio's
displacements, the febio_core examples recompute
* `jcheck`: J and stress of every deformable element (elements 4.3, materials 4.4-4.5);
* `fcheck`: rigid-body center of mass and rigid-node positions, nodal internal forces of
  solids and springs, rigid-body reactions, and pressure-load equilibrium (4.6);
and report the largest relative differences.

usage: jcheck.py --febio PATH/febio4 --workdir DIR [--models 49F_L15_tet10,...] [--steps 2]
"""
import argparse
import os
import re
import struct
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(HERE, "..", "finley"))
import run_finley as F  # noqa: E402


def last_block(path):
    """{item id: [values]} of the last step of a FEBio data-record file."""
    rows, cur = {}, None
    for line in open(path):
        if line.startswith("*Step"):
            cur = {}
            rows = cur
        elif line.startswith("*") or not line.strip():
            continue
        else:
            v = line.split()
            rows[int(v[0])] = [float(x) for x in v[1:]]
    return rows


def blocks(path):
    """[(time, {item id: [values as text]})] for every step of a FEBio data-record file."""
    out = []
    for line in open(path):
        if line.startswith("*Step"):
            out.append([None, {}])
        elif line.startswith("*Time"):
            out[-1][0] = line.split("=")[1].strip()
        elif line.startswith("*") or not line.strip():
            continue
        else:
            v = line.split()
            out[-1][1][int(v[0])] = v[1:]
    return out


def write_fdump(path, ufile, rfile):
    """text dump for fcheck: time; nodes (id ux uy uz Rx Ry Rz); rigid bodies at step 0
    and at the last step (id x y z qx qy qz qw Fx Fy Fz Mx My Mz)"""
    t, u = blocks(ufile)[-1]
    r = blocks(rfile)
    with open(path, "w") as f:
        f.write(f"{t}\n")
        for tab in (u, r[0][1], r[-1][1]):
            f.write(f"{len(tab)}\n")
            for k in sorted(tab):
                f.write(f"{k} {' '.join(tab[k])}\n")


# fcheck metrics and their limits. The pressure check is an equilibrium check, so FEBio's
# convergence tolerance bounds it; all others compare the same quantity.
FCHECK = [
    ("COM diff / size", 1e-9),
    ("rigid node position diff / max displacement", 1e-6),
    ("internal forces .*?max diff / max force", 1e-5),
    ("at spring nodes, max diff / max spring force", 1e-5),
    ("force diff / gross nodal force", 1e-5),
    ("moment diff / gross nodal moment", 1e-5),
    ("equilibrium residual / max pressure force", 1e-4),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--febio", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--models", default="59F_L45_hybrid,49F_L45_hex,49F_L15_tet10")
    ap.add_argument("--steps", type=int, default=2)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    os.makedirs(a.workdir, exist_ok=True)
    src = F.unpack(a.workdir)
    crate = os.path.join(ROOT, "rust", "febio_core")
    subprocess.run(["cargo", "build", "--release", "--example", "jcheck", "--example", "fcheck"],
                   cwd=crate, check=True)
    exe = os.path.join(crate, "target", "release", "examples", "jcheck")
    fexe = os.path.join(crate, "target", "release", "examples", "fcheck")
    worst = 0.0
    failed = []
    for model in a.models.split(","):
        feb = F.prepare(src, a.workdir, model)
        t = open(feb, encoding="latin-1").read()
        t = re.sub(r"<time_steps>\d+</time_steps>", f"<time_steps>{a.steps}</time_steps>", t)
        stem = f"{model}_j{a.steps}"
        rec = (f'\t\t\t<node_data data="ux;uy;uz;Rx;Ry;Rz" file="{stem}_u.txt"></node_data>\n'
               f'\t\t\t<element_data data="J;sx;sy;sz;sxy;syz;sxz" file="{stem}_e.txt"></element_data>\n'
               f'\t\t\t<rigid_body_data data="x;y;z;qx;qy;qz;qw;Fx;Fy;Fz;Mx;My;Mz" file="{stem}_r.txt"></rigid_body_data>\n')
        t, n = re.subn(r"(<logfile[^>]*>)", r"\1\n" + rec.replace("\\", "\\\\"), t, count=1)
        assert n == 1, "no <logfile> section"
        open(os.path.join(a.workdir, stem + ".feb"), "w", encoding="latin-1").write(t)
        env = dict(os.environ, OMP_NUM_THREADS=str(a.threads))
        subprocess.run([os.path.abspath(a.febio), "-i", stem + ".feb", "-silent", "-noconfig"],
                       cwd=a.workdir, env=env, check=False, capture_output=True)
        u = last_block(os.path.join(a.workdir, stem + "_u.txt"))
        e = last_block(os.path.join(a.workdir, stem + "_e.txt"))
        dump = os.path.join(a.workdir, stem + ".jdump")
        with open(dump, "wb") as f:
            f.write(struct.pack("<q", len(u)))
            for nid in sorted(u):
                f.write(struct.pack("<q3d", nid, *u[nid][:3]))
            f.write(struct.pack("<q", len(e)))
            for eid in sorted(e):
                f.write(struct.pack("<q7d", eid, *e[eid]))
        out = subprocess.run([exe, os.path.join(a.workdir, stem + ".feb"), dump], capture_output=True, text=True)
        print(f"{model}: {out.stdout.strip()} {out.stderr.strip()[-300:]}")
        m = re.search(r"J max rel diff ([0-9.eE+-]+)", out.stdout)
        ms = re.search(r"stress max rel diff ([0-9.eE+-]+)", out.stdout)
        worst = max(worst, float(m.group(1)) if m else float("inf"), float(ms.group(1)) if ms else float("inf"))
        fdump = os.path.join(a.workdir, stem + ".fdump")
        write_fdump(fdump, os.path.join(a.workdir, stem + "_u.txt"), os.path.join(a.workdir, stem + "_r.txt"))
        out = subprocess.run([fexe, os.path.join(a.workdir, stem + ".feb"), fdump], capture_output=True, text=True)
        print("  " + out.stdout.strip().replace("\n", "\n  ") + " " + out.stderr.strip()[-300:])
        for pat, lim in FCHECK:
            mf = re.search(pat + r" ([0-9.eE+-]+)", out.stdout)
            if mf is None or not float(mf.group(1)) < lim:
                failed.append(f"{model}: {pat} above {lim:g}")
    print(f"worst relative difference (J and stress): {worst:.3e}")
    for f in failed:
        print("FAIL " + f)
    sys.exit(0 if worst < 1e-5 and not failed else 1)


if __name__ == "__main__":
    main()
