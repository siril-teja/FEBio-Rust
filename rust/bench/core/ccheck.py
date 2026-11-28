#!/usr/bin/env python3
"""Check the Rust FE core's sliding-elastic contact (ROADMAP 4.7) against C++ FEBio.

Model: two neo-Hookean blocks. The lower block (fixed at its base) has a curved top; the
upper block, meshed so its nodes do not line up with the lower ones, is pushed down onto
it and slid sideways (prescribed displacement of its top face). The contact interface is
two-pass with auto penalty. FEBio runs it with penalty contact and tight convergence
tolerances. From FEBio's 12-digit displacements of every step (projections carry over
from one state to the next, as in FEBio) the Rust core recomputes every facet's contact
gap and pressure (FEBio's `contact gap` / `contact pressure` face data) and checks
equilibrium f_int = f_contact at the contact nodes with FEBio's internal forces
(`Rx;Ry;Rz`).

Augmented Lagrangian contact is not compared here: its pressures, and which points stay
in contact, depend on FEBio's Lagrange multipliers, which FEBio does not log. The
augmentation is covered by the unit tests (rust/febio_core/tests/contact.rs).

With --finley, also 49F L4-L5 hybrid (Finley et al. 2018, sliding-elastic facet contact)
in extension (the model's moment reversed so that the facets engage), penalty contact,
tight tolerances, 10 steps: slow (several minutes), not run in CI.

usage: ccheck.py --febio PATH/febio4 --workdir DIR [--n 8] [--finley]
"""
import argparse
import math
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))


def blocks(path):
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


def write_dump(path, prefix, surfaces):
    """every logged step (FEBio carries each point's projection from one update to the
    next, so the check replays them), then the last step's face data"""
    steps = blocks(prefix + "u.txt")
    with open(path, "w") as f:
        f.write(f"{len(steps)}\n")
        for t, u in steps:
            f.write(f"{t}\n{len(u)}\n")
            for k in sorted(u):
                f.write(f"{k} {' '.join(u[k])}\n")
        for s in surfaces:
            _, d = blocks(prefix + s + ".txt")[-1]
            f.write(f"{s}\n{len(d)}\n")
            for k in sorted(d):
                f.write(f"{k} {' '.join(d[k])}\n")


def records(prefix, surfaces):
    r = f'<node_data data="ux;uy;uz;Rx;Ry;Rz" file="{prefix}u.txt"/>'
    for s in surfaces:
        r += f'<face_data data="contact gap;contact pressure" surface="{s}" file="{prefix}{s}.txt"/>'
    return r


def blocks_model(n, prefix, laugon=False, steps=5):
    """two-block contact model, febio_spec 4.0"""
    nodes, elems = [], []

    def block(x0, x1, y0, y1, nx, ny, nz, zb, zt):
        base = len(nodes)
        for k in range(nz + 1):
            for j in range(ny + 1):
                for i in range(nx + 1):
                    x = x0 + (x1 - x0) * i / nx
                    y = y0 + (y1 - y0) * j / ny
                    z0, z1 = zb(x, y), zt(x, y)
                    nodes.append((x, y, z0 + (z1 - z0) * k / nz))
        nid = lambda i, j, k: base + 1 + i + (nx + 1) * (j + (ny + 1) * k)
        el = []
        for k in range(nz):
            for j in range(ny):
                for i in range(nx):
                    el.append([nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k),
                               nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1),
                               nid(i, j + 1, k + 1)])
        elems.append(el)
        return nid

    bump = lambda x, y: 1.0 + 0.03 * math.sin(math.pi * x) * math.sin(math.pi * y)
    lo = block(0.0, 1.0, 0.0, 1.0, n, n, 2, lambda x, y: 0.0, bump)
    m = n + 1
    up = block(0.1, 0.9, 0.12, 0.92, m, m, 2, lambda x, y: 1.035, lambda x, y: 1.5)
    # outward facet normals: lower top +z, upper bottom -z
    lower_top = [(lo(i, j, 2), lo(i + 1, j, 2), lo(i + 1, j + 1, 2), lo(i, j + 1, 2))
                 for j in range(n) for i in range(n)]
    upper_bot = [(up(i, j, 0), up(i, j + 1, 0), up(i + 1, j + 1, 0), up(i + 1, j, 0))
                 for j in range(m) for i in range(m)]
    base = [lo(i, j, 0) for j in range(n + 1) for i in range(n + 1)]
    top = [up(i, j, 2) for j in range(m + 1) for i in range(m + 1)]
    tol = "<dtol>1e-9</dtol><etol>1e-10</etol><rtol>1e-10</rtol>" if not laugon else \
          "<dtol>0.001</dtol><etol>0.01</etol><rtol>0</rtol>"
    L = []
    w = L.append
    w('<?xml version="1.0" encoding="ISO-8859-1"?>')
    w('<febio_spec version="4.0">')
    w('<Module type="solid"/>')
    w('<Control><analysis>STATIC</analysis>')
    w(f'<time_steps>{steps}</time_steps><step_size>{1.0 / steps}</step_size>')
    w('<solver type="solid"><symmetric_stiffness>non-symmetric</symmetric_stiffness>')
    w(f'<max_refs>50</max_refs>{tol}<lstol>0.9</lstol>')
    w('<qn_method type="BFGS"><max_ups>10</max_ups></qn_method></solver>')
    w('<time_stepper type="default"><max_retries>5</max_retries><opt_iter>10</opt_iter>'
      f'<dtmin>0.001</dtmin><dtmax>{1.0 / steps}</dtmax></time_stepper>')
    w('</Control>')
    w('<Material>'
      '<material id="1" name="soft" type="neo-Hookean"><density>1</density><E>1</E><v>0.3</v></material>'
      '<material id="2" name="stiff" type="neo-Hookean"><density>1</density><E>3</E><v>0.2</v></material>'
      '</Material>')
    w('<Mesh><Nodes name="all">')
    for i, (x, y, z) in enumerate(nodes):
        w(f'<node id="{i + 1}">{x:.12g},{y:.12g},{z:.12g}</node>')
    w('</Nodes>')
    eid = 0
    for name, el in zip(("lower", "upper"), elems):
        w(f'<Elements type="hex8" name="{name}">')
        for e in el:
            eid += 1
            w(f'<elem id="{eid}">' + ",".join(map(str, e)) + '</elem>')
        w('</Elements>')
    for name, fs in (("lower_top", lower_top), ("upper_bottom", upper_bot)):
        w(f'<Surface name="{name}">')
        for i, f in enumerate(fs):
            w(f'<quad4 id="{i + 1}">' + ",".join(map(str, f)) + '</quad4>')
        w('</Surface>')
    w('<NodeSet name="base">' + ",".join(map(str, base)) + '</NodeSet>')
    w('<NodeSet name="top">' + ",".join(map(str, top)) + '</NodeSet>')
    w('<SurfacePair name="pair"><primary>upper_bottom</primary><secondary>lower_top</secondary></SurfacePair>')
    w('</Mesh>')
    w('<MeshDomains><SolidDomain name="lower" mat="soft"/><SolidDomain name="upper" mat="stiff"/></MeshDomains>')
    w('<Boundary>')
    w('<bc name="fix" type="zero displacement" node_set="base"><x_dof>1</x_dof><y_dof>1</y_dof><z_dof>1</z_dof></bc>')
    w('<bc name="pz" type="prescribed displacement" node_set="top"><dof>z</dof><value lc="1">-0.08</value><relative>0</relative></bc>')
    w('<bc name="px" type="prescribed displacement" node_set="top"><dof>x</dof><value lc="1">0.04</value><relative>0</relative></bc>')
    w('<bc name="py" type="zero displacement" node_set="top"><y_dof>1</y_dof></bc>')
    w('</Boundary>')
    w('<Contact><contact name="c" type="sliding-elastic" surface_pair="pair">'
      f'<laugon>{"AUGLAG" if laugon else "PENALTY"}</laugon><tolerance>0.2</tolerance><gaptol>0</gaptol>'
      '<penalty>1</penalty><auto_penalty>1</auto_penalty><two_pass>1</two_pass>'
      '<search_tol>0.01</search_tol><search_radius>0.2</search_radius><seg_up>0</seg_up>'
      '<tension>0</tension><minaug>0</minaug><maxaug>10</maxaug></contact></Contact>')
    w('<LoadData><load_controller id="1" type="loadcurve"><interpolate>LINEAR</interpolate>'
      '<points><pt>0,0</pt><pt>1,1</pt></points></load_controller></LoadData>')
    w('<Output><logfile>' + records(prefix, ["upper_bottom", "lower_top"]) + '</logfile></Output>')
    w('</febio_spec>')
    return "\n".join(L) + "\n", ["upper_bottom", "lower_top"]


def finley_model(workdir, prefix):
    """49F L4-L5 hybrid in extension, penalty contact, tight tolerances, 10 steps"""
    sys.path.insert(0, os.path.join(HERE, "..", "finley"))
    import run_finley as F
    src = F.unpack(workdir)
    t = open(F.prepare(src, workdir, "49F_L45_hybrid"), encoding="latin-1").read()
    pairs = re.findall(r'<SurfacePair name="([^"]+)">\s*<master surface="([^"]+)"/>\s*<slave surface="([^"]+)"/>', t)
    surfaces = [s for p in pairs for s in (p[2], p[1])]
    reps = [(r"<time_steps>\d+</time_steps>", "<time_steps>10</time_steps>"),
            (r"<step_size>[^<]*</step_size>", "<step_size>1</step_size>"),
            (r"<dtol>[^<]*</dtol>", "<dtol>1e-9</dtol>"),
            (r"<etol>[^<]*</etol>", "<etol>1e-10</etol>"),
            (r"<rtol>[^<]*</rtol>", "<rtol>1e-10</rtol>"),
            (r"<laugon>1</laugon>", "<laugon>0</laugon>"),
            (r'(<force bc="Rx" lc="2">)7500(\.0)?(</force>)', r"\g<1>-7500\3")]
    for pat, rep in reps:
        t, k = re.subn(pat, rep, t)
        assert k >= 1, pat
    t = re.sub(r"(<logfile[^>]*>)", lambda mm: mm.group(1) + "\n" + records(prefix, surfaces), t, count=1)
    return t, surfaces


def run(a, exe, name, text, surfaces, prefix, eq, gates):
    feb = os.path.join(a.workdir, name + ".feb")
    open(feb, "w", encoding="latin-1").write(text)
    env = dict(os.environ, OMP_NUM_THREADS=str(a.threads))
    subprocess.run([os.path.abspath(a.febio), "-i", name + ".feb", "-silent", "-noconfig"],
                   cwd=a.workdir, env=env, check=False, capture_output=True)
    dump = os.path.join(a.workdir, name + ".cdump")
    write_dump(dump, os.path.join(a.workdir, prefix), surfaces)
    args = [exe, feb, dump] + (["--equilibrium"] if eq else [])
    out = subprocess.run(args, capture_output=True, text=True)
    print(f"{name}: " + out.stdout.strip().replace("\n", "\n  ") + " " + out.stderr.strip()[-300:])
    failed = []
    for pat, lim in gates:
        mm = re.search(pat + r" ([0-9.eE+-]+)", out.stdout)
        if mm is None or not float(mm.group(1)) < lim:
            failed.append(f"{name}: {pat} above {lim:g}")
    mm = re.search(r"\((\d+) in contact\)", out.stdout)
    if mm is None or int(mm.group(1)) == 0:
        failed.append(f"{name}: no facets in contact")
    return failed


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--febio", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--n", type=int, default=8)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--finley", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.workdir, exist_ok=True)
    crate = os.path.join(ROOT, "rust", "febio_core")
    subprocess.run(["cargo", "build", "--release", "--example", "ccheck"], cwd=crate, check=True)
    exe = os.path.join(crate, "target", "release", "examples", "ccheck")
    gap = ("gap max diff / max \\|gap\\|", 1e-9)
    pres = ("pressure max diff / max pressure", 1e-8)
    equil = ("equilibrium residual / max contact force", 1e-5)
    failed = []
    text, surfs = blocks_model(a.n, "pen_")
    failed += run(a, exe, "blocks_penalty", text, surfs, "pen_", True, [gap, pres, equil])
    if a.finley:
        text, surfs = finley_model(a.workdir, "fin_")
        failed += run(a, exe, "49F_L45_hybrid_extension", text, surfs, "fin_", True, [gap, pres, equil])
    for f in failed:
        print("FAIL " + f)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
