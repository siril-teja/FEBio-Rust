#!/usr/bin/env python3
"""Check the Rust static solver (ROADMAP 4.1a-c) against C++ FEBio.

Models (febio_spec 4.0): a neo-Hookean block, fixed at its base, with its top face
prescribed (compression and shear), a follower pressure on one side face and discrete
springs from the top corners to fixed ground nodes; hex8 and tet10 variants, fixed time
steps and the automatic time stepper (with a dtmax load curve, i.e. must points). FEBio and
the Rust solver run the same file; compared: the converged time points (to FEBio's printed precision), the iterations
and retries of every step, and the final nodal displacements (relative to the largest).

Rigid-body cases (4.1b): the bottom and top element layers are rigid bodies, the base
fixed, the cap loaded with forces and moments (springs and pressure act on its nodes).
Contact cases (4.1c): ccheck.py's two-block models (sliding-elastic, sliding2,
node-on-facet; hex8 and tet10; penalty and augmented Lagrangian).

Output (4.9): every model also writes a plot file with all plot variables the Rust core
supports (and, with rigid bodies, a rigid_body_data log record); FEBio's and the Rust
core's .xplt and log data records are compared with xplt_compare.py.

usage: scheck.py --febio PATH/febio4 --workdir DIR [--n 4] [--threads 1]
"""
import argparse
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
KUHN = [(0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6), (0, 5, 1, 6)]


def model(n, elem="hex8", auto=False, steps=10, pressure=True, springs=True, sym=True, amp=1.0, must=True,
          rigid=False):
    nodes, hexes, mids = [], [], {}
    nz = n + 1
    for k in range(nz + 1):
        for j in range(n + 1):
            for i in range(n + 1):
                x, y, z = i / n, j / n, 1.5 * k / nz
                nodes.append((x + 0.05 * y * z, y, z + 0.03 * x * y))
    nid = lambda i, j, k: 1 + i + (n + 1) * (j + (n + 1) * k)
    for k in range(nz):
        for j in range(n):
            for i in range(n):
                hexes.append([nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k),
                              nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1),
                              nid(i, j + 1, k + 1)])
    side = [(nid(n, j, k), nid(n, j + 1, k), nid(n, j + 1, k + 1), nid(n, j, k + 1))
            for k in range(nz) for j in range(n)]
    base = [nid(i, j, 0) for j in range(n + 1) for i in range(n + 1)]
    top = [nid(i, j, nz) for j in range(n + 1) for i in range(n + 1)]

    def mid(a, b):
        key = (min(a, b), max(a, b))
        if key not in mids:
            pa, pb = nodes[a - 1], nodes[b - 1]
            nodes.append(tuple((u + v) / 2 for u, v in zip(pa, pb)))
            mids[key] = len(nodes)
        return mids[key]

    if elem == "tet10":
        def tet10(c):
            a, b, cc, e = c
            return [a, b, cc, e, mid(a, b), mid(b, cc), mid(cc, a), mid(a, e), mid(b, e), mid(cc, e)]
        elems = [tet10([h[a] for a in kt]) for h in hexes for kt in KUHN]
        # side x = 1 of each hex: nodes 1,2,6,5 (0-based); Kuhn cuts it along 1-6
        faces = []
        for q in side:
            for t in ((q[0], q[1], q[2]), (q[0], q[2], q[3])):
                faces.append(t + (mid(t[0], t[1]), mid(t[1], t[2]), mid(t[2], t[0])))
        ftype = "tri6"
        sb, st = set(base), set(top)
        base = sorted(sb | {v for (a, b), v in mids.items() if a in sb and b in sb})
        top = sorted(st | {v for (a, b), v in mids.items() if a in st and b in st})
    else:
        elems, faces, ftype = hexes, side, "quad4"
    # ground nodes for springs (not in any element)
    corners = [nid(0, 0, nz), nid(n, n, nz)]
    ground = []
    for c in corners:
        x, y, z = nodes[c - 1]
        nodes.append((x, y, z + 0.5))
        ground.append(len(nodes))
    L = []
    w = L.append
    w('<?xml version="1.0" encoding="ISO-8859-1"?>')
    w('<febio_spec version="4.0"><Module type="solid"/>')
    w(f'<Control><analysis>STATIC</analysis><time_steps>{steps}</time_steps><step_size>{1.0 / steps}</step_size>')
    w(f'<solver type="solid"><symmetric_stiffness>{"symmetric" if sym else "non-symmetric"}</symmetric_stiffness>')
    w('<max_refs>15</max_refs><dtol>0.001</dtol><etol>0.01</etol><rtol>0</rtol><lstol>0.9</lstol>')
    w('<qn_method type="BFGS"><max_ups>10</max_ups></qn_method></solver>')
    if auto:
        w('<time_stepper type="default"><max_retries>5</max_retries><opt_iter>6</opt_iter>'
          '<dtmin>0.001</dtmin>' + ('<dtmax lc="2">1</dtmax>' if must else '<dtmax>1</dtmax>') + '</time_stepper>')
    w('</Control>')
    w('<Material><material id="1" name="m" type="neo-Hookean"><density>1</density><E>1</E><v>0.3</v></material>')
    if rigid:
        w('<material id="2" name="base" type="rigid body"><density>1</density></material>'
          '<material id="3" name="cap" type="rigid body"><density>2</density></material>')
    w('</Material>')
    w('<Mesh><Nodes name="all">')
    for i, (x, y, z) in enumerate(nodes):
        w(f'<node id="{i + 1}">{x:.12g},{y:.12g},{z:.12g}</node>')
    w('</Nodes>')
    # with rigid: the bottom layer of elements is a fixed rigid base, the top layer a
    # loaded rigid cap
    per_layer = len(elems) // nz
    parts = ([("base", elems[:per_layer]), ("block", elems[per_layer:-per_layer]),
              ("cap", elems[-per_layer:])] if rigid else [("block", elems)])
    eid = 0
    for name, el in parts:
        w(f'<Elements type="{elem}" name="{name}">')
        for c in el:
            eid += 1
            w(f'<elem id="{eid}">' + ",".join(map(str, c)) + '</elem>')
        w('</Elements>')
    w(f'<Surface name="side">' + "".join(f'<{ftype} id="{i + 1}">' + ",".join(map(str, f)) + f'</{ftype}>'
                                          for i, f in enumerate(faces)) + '</Surface>')
    w('<NodeSet name="base">' + ",".join(map(str, base)) + '</NodeSet>')
    w('<NodeSet name="top">' + ",".join(map(str, top)) + '</NodeSet>')
    w('<NodeSet name="ground">' + ",".join(map(str, ground)) + '</NodeSet>')
    if springs:
        w('<DiscreteSet name="sp">' + "".join(f'<delem>{c},{g}</delem>' for c, g in zip(corners, ground)) +
          '</DiscreteSet>')
    w('</Mesh>')
    w('<MeshDomains><SolidDomain name="block" mat="m"/>')
    if rigid:
        w('<SolidDomain name="base" mat="base"/><SolidDomain name="cap" mat="cap"/>')
    w('</MeshDomains>')
    if springs:
        w('<Discrete><discrete_material id="1" name="sp" type="nonlinear spring"><scale>1</scale>'
          '<measure>elongation</measure><force lc="3">1</force></discrete_material>'
          '<discrete dmat="1" discrete_set="sp"/></Discrete>')
    w('<Boundary>')
    if not rigid:
        w('<bc name="fix" type="zero displacement" node_set="base"><x_dof>1</x_dof><y_dof>1</y_dof><z_dof>1</z_dof></bc>')
    w('<bc name="g" type="zero displacement" node_set="ground"><x_dof>1</x_dof><y_dof>1</y_dof><z_dof>1</z_dof></bc>')
    if not rigid:
        w(f'<bc name="pz" type="prescribed displacement" node_set="top"><dof>z</dof><value lc="1">{-0.3 * amp:.12g}</value><relative>0</relative></bc>')
        w(f'<bc name="px" type="prescribed displacement" node_set="top"><dof>x</dof><value lc="1">{0.25 * amp:.12g}</value><relative>0</relative></bc>')
    w('</Boundary>')
    if rigid:
        # base fixed; cap: compression, shear and moments about all three axes
        w('<Rigid><rigid_bc name="rb_base" type="rigid_fixed"><rb>base</rb><Rx_dof>1</Rx_dof><Ry_dof>1</Ry_dof>'
          '<Rz_dof>1</Rz_dof><Ru_dof>1</Ru_dof><Rv_dof>1</Rv_dof><Rw_dof>1</Rw_dof></rigid_bc>')
        for name, ty, dof, v in (("fz", "rigid_force", "Rz", -0.25 * amp), ("fx", "rigid_force", "Rx", 0.05 * amp),
                                 ("mx", "rigid_moment", "Ru", 0.04 * amp), ("my", "rigid_moment", "Rv", -0.03 * amp),
                                 ("mz", "rigid_moment", "Rw", 0.02 * amp)):
            w(f'<rigid_load name="{name}" type="{ty}"><rb>cap</rb><dof>{dof}</dof>'
              f'<value lc="1">{v:.12g}</value><load_type>LOAD</load_type></rigid_load>')
        w('</Rigid>')
    if pressure:
        w('<Loads><surface_load type="pressure" surface="side"><pressure lc="1">0.08</pressure>'
          '<symmetric_stiffness>1</symmetric_stiffness><linear>0</linear></surface_load></Loads>')
    w('<LoadData><load_controller id="1" type="loadcurve"><interpolate>SMOOTH</interpolate>'
      '<points><pt>0,0</pt><pt>0.4,0.5</pt><pt>1,1</pt></points></load_controller>'
      '<load_controller id="2" type="loadcurve"><interpolate>STEP</interpolate>'
      '<points><pt>0,0.15</pt><pt>0.35,0.15</pt><pt>0.7,0.3</pt></points></load_controller>'
      '<load_controller id="3" type="loadcurve"><interpolate>LINEAR</interpolate><extend>EXTRAPOLATE</extend>'
      '<points><pt>-1,-0.5</pt><pt>0,0</pt><pt>0.2,0.06</pt><pt>1,0.8</pt></points></load_controller></LoadData>')
    rb = ('<rigid_body_data data="' + ";".join(RIGID_LOG) + '"/>') if rigid else ""
    w(f'<Output><logfile><node_data data="ux;uy;uz" file="u.txt"/>{rb}</logfile></Output>')
    w('</febio_spec>')
    return "\n".join(L) + "\n"


PLOT_VARS = ["displacement", "reaction forces", "stress", "relative volume", "Euler angle",
             "rigid force", "rigid torque", "contact force", "contact gap", "contact pressure",
             "contact traction"]
RIGID_LOG = ["x", "y", "z", "qx", "qy", "qz", "qw", "Fx", "Fy", "Fz", "Mx", "My", "Mz", "vx", "vy",
             "vz", "ax", "ay", "az", "omx", "omy", "omz", "alx", "aly", "alz", "thx", "thy", "thz",
             "R11", "R23", "R31", "EulerX", "EulerY", "EulerZ"]


def with_plot(text):
    """add a <plotfile> with PLOT_VARS to a model"""
    plot = '<plotfile type="febio">' + "".join(f'<var type="{v}"/>' for v in PLOT_VARS) + "</plotfile>"
    if "<Output>" in text:
        return text.replace("<Output>", "<Output>" + plot, 1)
    return text.replace("</febio_spec>", f"<Output>{plot}</Output></febio_spec>")


def febio_run(febio, path, threads):
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    log = subprocess.run([febio, "-i", os.path.basename(path), "-silent", "-noconfig"], cwd=os.path.dirname(path),
                         env=env, capture_output=True, text=True).stdout
    flog = open(path[:-4] + ".log").read()
    # per-step lines from the log: '------- converged at time : t' after each step's iterations
    it, nretry, steps = 0, 0, []
    for line in flog.splitlines():
        if "------- converged at time" in line:
            steps.append([float(line.split(":")[1]), it, nretry])
            it, nretry = 0, 0
        elif line.startswith("Retrying time step"):
            it, nretry = 0, nretry + 1
        elif re.match(r"\s*Nonlinear solution status: time=", line):
            it += 1
    u = {}
    for line in open(os.path.join(os.path.dirname(path), "u.txt")):
        if line.startswith("*Step"):
            u = {}
        elif line.startswith("*") or not line.strip():
            continue
        else:
            v = line.split()
            u[int(v[0])] = [float(x) for x in v[1:]]
    fails = re.findall(r"failed to converge at time\s*:\s*([-0-9.eE+]+)", flog)
    failed = "N O R M A L   T E R M I N A T I O N" not in flog
    return steps, u, (float(fails[-1]) if failed and fails else None)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--febio", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--n", type=int, default=3)
    ap.add_argument("--threads", type=int, default=1)
    a = ap.parse_args()
    febio = os.path.abspath(a.febio)
    os.makedirs(a.workdir, exist_ok=True)
    subprocess.run(["cargo", "build", "--release", "--quiet", "--example", "solve"],
                   cwd=os.path.join(ROOT, "rust", "febio_core"), check=True)
    exe = os.path.join(ROOT, "rust", "febio_core", "target", "release", "examples", "solve")
    cases = [
        ("hex8_fixed", dict(elem="hex8")),
        ("hex8_auto", dict(elem="hex8", auto=True)),
        ("hex8_unsym", dict(elem="hex8", sym=False)),
        ("tet10_auto", dict(elem="tet10", auto=True)),
        # one step of the whole load fails (inverted elements): retries with cutbacks
        ("hex8_retry", dict(elem="hex8", auto=True, steps=1, amp=2.8, must=False)),
        # rigid base (fixed) and cap (forces and moments), springs and pressure on rigid nodes
        ("hex8_rigid", dict(elem="hex8", rigid=True, auto=True)),
        ("tet10_rigid", dict(elem="tet10", rigid=True, sym=False)),
    ]
    # contact (4.1c): ccheck.py's two blocks pushed together and slid, FEBio's penalty and
    # augmented Lagrangian enforcement
    import ccheck
    contact = []
    for kind, elem, aug in (("sliding-elastic", "hex8", False), ("sliding-elastic", "tet10", True),
                            ("sliding2", "hex8", True), ("sliding2", "tet10", False),
                            ("sliding-node-on-facet", "hex8", False), ("sliding-node-on-facet", "hex8", True)):
        text, _ = ccheck.blocks_model(4, "", contact=kind, elem=elem, steps=5)
        if aug:
            text = text.replace("<laugon>PENALTY</laugon>", "<laugon>AUGLAG</laugon>")
        contact.append((f"{kind}_{elem}{'_aug' if aug else ''}", text))
    cases = [(name, with_plot(model(a.n, **kw))) for name, kw in cases] + \
        [(name, with_plot(text)) for name, text in contact]
    import xplt_compare
    ok = True
    for name, text in cases:
        d = os.path.join(a.workdir, name)
        os.makedirs(d, exist_ok=True)
        path = os.path.join(d, name + ".feb")
        open(path, "w").write(text)
        fsteps, fu, ffail = febio_run(febio, path, a.threads)
        out = os.path.join(d, "rust_u.txt")
        rd = os.path.join(d, "rust")
        os.makedirs(rd, exist_ok=True)
        rplot, rlog = os.path.join(rd, name + ".xplt"), os.path.join(rd, name + ".log")
        r = subprocess.run([exe, path, out, "--threads", str(a.threads), "--plot", rplot, "--logfile", rlog],
                           capture_output=True, text=True)
        if r.returncode != 0 or ffail is not None:
            # both may give up (max retries) at the same time
            m = re.search(r"failed to converge at time ([-0-9.eE+]+)", r.stderr)
            rfail = float(m.group(1)) if m else None
            same = rfail is not None and ffail is not None and abs(rfail - ffail) <= 1e-5 * abs(ffail)
            print(f"{name}: febio fails at {ffail}, rust at {rfail}: {'same' if same else 'DIFFERENT'}")
            ok &= same
            continue
        rsteps = [[float(l.split()[1]), int(l.split()[2]), int(l.split()[5])] for l in r.stdout.splitlines() if l.startswith("step")]
        ru = {int(l.split()[0]): [float(x) for x in l.split()[1:]] for l in open(out)}
        umax = max(abs(x) for v in fu.values() for x in v[:3])
        du = max(abs(x - y) for k, v in fu.items() for x, y in zip(v[:3], ru[k])) / umax
        same_t = len(fsteps) == len(rsteps) and all(abs(p[0] - q[0]) <= 1e-5 * max(abs(q[0]), 1e-3) for p, q in zip(fsteps, rsteps))
        same_i = [p[1:] for p in fsteps] == [q[1:] for q in rsteps]
        print(f"{name}: steps febio {len(fsteps)} rust {len(rsteps)}; times {'=' if same_t else '!='}; "
              f"iterations {'=' if same_i else '!='} (febio {sum(p[1] for p in fsteps)}, rust "
              f"{sum(q[1] for q in rsteps)}; retries {sum(q[2] for q in rsteps)}); max |du|/|u|max {du:.2e}")
        if not same_i:
            print("   febio (iterations, retries)", [p[1:] for p in fsteps], "\n   rust ", [q[1:] for q in rsteps])
        if not same_t:
            print("   febio t", [round(p[0], 6) for p in fsteps], "\n   rust t ", [round(q[0], 6) for q in rsteps])
        ok &= du < 1e-6 and same_t and same_i
        if same_t:
            report = []
            same_plot = xplt_compare.compare(path[:-4] + ".xplt", rplot, 1e-5, report.append)
            same_log = xplt_compare.compare_logs(path[:-4] + ".log", rlog, 1e-5, report.append)
            print(f"   plot file {'=' if same_plot else '!='}; log records {'=' if same_log else '!='}")
            if not (same_plot and same_log):
                print("\n".join("   " + x for x in report))
            ok &= same_plot and same_log
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
