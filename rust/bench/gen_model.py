#!/usr/bin/env python3
"""Generate parametric FEBio 4.0 benchmark models (hex8 / hex20 block, large-deformation).

usage: gen_model.py --n NX [--elem hex8|hex20|quad4] [--solver pardiso] [--newton] [--steps S]
                    [--mat neo|mr] [--load disp|pressure] [--prestrain] -o out.feb
Block [0,1]x[0,1]x[0,2], bottom face fixed, top face given a combined compression + shear.
--load pressure: the top face is sheared by a prescribed x displacement and compressed by a
                 follower pressure instead of a prescribed z displacement.
--prestrain:     the material is wrapped in "prestrain elastic" with a constant prestrain gradient.
--tied M:       the block is split at z=1 into two parts with separate interface nodes, joined
                 by a tied-node-on-facet interface enforced by M (PENALTY, AUGLAG or LAGMULT; hex8).
--joint M:      the top face is bonded to a small rigid body A, joined by a rigid spherical joint
                 enforced by M (PENALTY, AUGLAG or LAGMULT) to a rigid body B that is moved in x
                 and z (replaces the prescribed top displacements; hex8).
--elem quad4:    a shell plate [0,1]x[0,2] (thickness 0.1) in the x-y plane instead of the block;
                 edge y=0 clamped, edge y=2 given an out-of-plane (bending) + in-plane displacement.
"""
import argparse
import os

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True, help="elements per edge in x,y (z gets 2n)")
    ap.add_argument("--elem", default="hex8", choices=["hex8", "hex20", "quad4"])
    ap.add_argument("--solver", default="pardiso")
    ap.add_argument("--newton", action="store_true", help="full Newton (refactor every iteration)")
    ap.add_argument("--steps", type=int, default=5)
    ap.add_argument("--mat", default="neo", choices=["neo", "mr"])
    ap.add_argument("--load", default="disp", choices=["disp", "pressure"])
    ap.add_argument("--prestrain", action="store_true")
    ap.add_argument("--tied", choices=["PENALTY", "AUGLAG", "LAGMULT"])
    ap.add_argument("--joint", choices=["PENALTY", "AUGLAG", "LAGMULT"])
    ap.add_argument("-o", required=True)
    a = ap.parse_args()
    if a.elem == "quad4" and a.load == "pressure":
        ap.error("--load pressure is for solid elements")
    if (a.tied or a.joint) and a.elem != "hex8":
        ap.error("--tied and --joint are for hex8")
    if a.joint and a.load != "disp":
        ap.error("--joint replaces the top-face load")
    if a.elem == "quad4":
        return shell(a)
    nx = ny = a.n; nz = 2 * a.n
    hx, hy, hz = 1.0 / nx, 1.0 / ny, 2.0 / nz
    quad = a.elem == "hex20"
    # node grid: for hex20 use the half-step grid, keep only serendipity nodes
    r = 2 if quad else 1
    NX, NY, NZ = r * nx + 1, r * ny + 1, r * nz + 1
    nid = {}
    nodes = []
    for k in range(NZ):
        for j in range(NY):
            for i in range(NX):
                if quad and ((i % 2) + (j % 2) + (k % 2)) >= 2:
                    continue  # face/body centers not used by hex20
                nid[(i, j, k)] = len(nodes) + 1
                nodes.append((i * hx / r, j * hy / r, k * hz / r))
    elems = []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                I, J, K = r * i, r * j, r * k
                c = [(0,0,0),(r,0,0),(r,r,0),(0,r,0),(0,0,r),(r,0,r),(r,r,r),(0,r,r)]
                e = [nid[(I+a_, J+b_, K+c_)] for a_, b_, c_ in c]
                if quad:
                    m = [(1,0,0),(2,1,0),(1,2,0),(0,1,0),(1,0,2),(2,1,2),(1,2,2),(0,1,2),
                         (0,0,1),(2,0,1),(2,2,1),(0,2,1)]
                    e += [nid[(I+a_, J+b_, K+c_)] for a_, b_, c_ in m]
                elems.append(e)
    lower_top, upper_bot = [], []
    if a.tied:
        # duplicate the nodes of the layer z=1; the upper half of the block uses the copies
        km = nz // 2
        dup = {}
        for j in range(NY):
            for i in range(NX):
                dup[nid[(i, j, km)]] = len(nodes) + 1
                nodes.append(nodes[nid[(i, j, km)] - 1])
        half = nx * ny * km
        elems = elems[:half] + [[dup.get(n, n) if q < 4 else n for q, n in enumerate(e)] for e in elems[half:]]
        for e in elems[:half][-nx * ny:]:
            lower_top.append(e[4:8])  # outward normal +z
        for e in elems[half:half + nx * ny]:
            upper_bot.append([e[0], e[3], e[2], e[1]])  # outward normal -z
    rigid = []  # (block name, material name, element)
    if a.joint:
        for name, zc in (("rbA", 2.15), ("rbB", 2.45)):
            n0 = len(nodes)
            h = 0.05
            for dx, dy, dz in [(-1,-1,-1),(1,-1,-1),(1,1,-1),(-1,1,-1),(-1,-1,1),(1,-1,1),(1,1,1),(-1,1,1)]:
                nodes.append((0.5 + dx * h, 0.5 + dy * h, zc + dz * h))
            rigid.append((name, name[-1], list(range(n0 + 1, n0 + 9))))
    bot = [nid[(i, j, 0)] for j in range(NY) for i in range(NX) if (i, j, 0) in nid]
    top = [nid[(i, j, NZ - 1)] for j in range(NY) for i in range(NX) if (i, j, NZ - 1) in nid]
    # top faces (outward normal +z), for the pressure load
    faces = []
    for j in range(ny):
        for i in range(nx):
            I, J, K = r * i, r * j, r * nz
            c = [(0,0),(r,0),(r,r),(0,r)]
            f = [nid[(I+a_, J+b_, K)] for a_, b_ in c]
            if quad:
                f += [nid[(I+a_, J+b_, K)] for a_, b_ in [(1,0),(2,1),(1,2),(0,1)]]
            faces.append(f)

    L = []
    w = L.append
    header(a, w)
    w('<Mesh><Nodes name="all">')
    for i, (x, y, z) in enumerate(nodes):
        w(f'<node id="{i+1}">{x:.10g},{y:.10g},{z:.10g}</node>')
    w('</Nodes>')
    parts = [("part", 0, len(elems))] if not a.tied else [("part", 0, len(elems) // 2), ("part2", len(elems) // 2, len(elems))]
    for name, b, e_ in parts:
        w(f'<Elements type="{a.elem}" name="{name}">')
        for i in range(b, e_):
            w(f'<elem id="{i+1}">' + ",".join(map(str, elems[i])) + '</elem>')
        w('</Elements>')
    for k, (name, _, e) in enumerate(rigid):
        w(f'<Elements type="hex8" name="{name}"><elem id="{len(elems) + k + 1}">' + ",".join(map(str, e)) + '</elem></Elements>')
    w('<NodeSet name="bottom">' + ",".join(map(str, bot)) + '</NodeSet>')
    w('<NodeSet name="top">' + ",".join(map(str, top)) + '</NodeSet>')
    if a.tied:
        for name, fl in (("lower_top", lower_top), ("upper_bot", upper_bot)):
            w(f'<Surface name="{name}">')
            for i, f in enumerate(fl):
                w(f'<quad4 id="{i+1}">' + ",".join(map(str, f)) + '</quad4>')
            w('</Surface>')
        w('<SurfacePair name="tie"><primary>upper_bot</primary><secondary>lower_top</secondary></SurfacePair>')
    if a.load == "pressure":
        ft = "quad8" if quad else "quad4"
        w('<Surface name="top_face">')
        for i, f in enumerate(faces):
            w(f'<{ft} id="{i+1}">' + ",".join(map(str, f)) + f'</{ft}>')
        w('</Surface>')
    w('</Mesh>')
    w('<MeshDomains>' + "".join(f'<SolidDomain name="{n}" mat="mat"/>' for n, _, _ in parts)
      + "".join(f'<SolidDomain name="{n}" mat="{m}"/>' for n, m, _ in rigid) + '</MeshDomains>')
    w('<Boundary>')
    w('<bc name="fix" type="zero displacement" node_set="bottom"><x_dof>1</x_dof><y_dof>1</y_dof><z_dof>1</z_dof></bc>')
    if a.joint:
        w('<bc name="cap" type="rigid" node_set="top"><rb>A</rb></bc>')
    elif a.load == "disp":
        w('<bc name="pz" type="prescribed displacement" node_set="top"><dof>z</dof><value lc="1">-0.5</value><relative>0</relative></bc>')
    if not a.joint:
        w('<bc name="px" type="prescribed displacement" node_set="top"><dof>x</dof><value lc="1">0.3</value><relative>0</relative></bc>')
        w('<bc name="py" type="zero displacement" node_set="top"><y_dof>1</y_dof></bc>')
    w('</Boundary>')
    if a.joint:
        w('<Rigid><rigid_bc name="fixB" type="rigid_fixed"><rb>B</rb>'
          '<Ry_dof>1</Ry_dof><Ru_dof>1</Ru_dof><Rv_dof>1</Rv_dof><Rw_dof>1</Rw_dof></rigid_bc>'
          '<rigid_bc name="bx" type="rigid_displacement"><rb>B</rb><dof>x</dof><value lc="1">0.3</value><relative>0</relative></rigid_bc>'
          '<rigid_bc name="bz" type="rigid_displacement"><rb>B</rb><dof>z</dof><value lc="1">-0.4</value><relative>0</relative></rigid_bc>'
          f'<rigid_connector name="joint" type="rigid spherical joint"><body_a>A</body_a><body_b>B</body_b><laugon>{a.joint}</laugon>'
          '<tolerance>0</tolerance><gaptol>0</gaptol><angtol>0</angtol><force_penalty>100</force_penalty>'
          '<moment_penalty>100</moment_penalty><joint_origin>0.5,0.5,2.3</joint_origin><minaug>0</minaug><maxaug>10</maxaug>'
          '</rigid_connector></Rigid>')
    if a.load == "pressure":
        w('<Loads><surface_load name="p" type="pressure" surface="top_face">'
          '<pressure lc="1">0.25</pressure><linear>0</linear><symmetric_stiffness>1</symmetric_stiffness></surface_load></Loads>')
    if a.tied:
        w(f'<Contact><contact type="tied-node-on-facet" surface_pair="tie"><laugon>{a.tied}</laugon>'
          '<tolerance>0.01</tolerance><penalty>100</penalty><minaug>0</minaug><maxaug>10</maxaug>'
          '<search_tolerance>0.01</search_tolerance></contact></Contact>')
    footer(a, w)
    open(a.o, "w").write("\n".join(L) + "\n")
    ndof = 3 * (len(nodes) - len(bot))
    print(f"{a.o}: {len(nodes)} nodes, {len(elems)} {a.elem}, ~{ndof} dofs")


def material(a):
    if a.mat == "neo":
        el = '<density>1</density><E>1</E><v>0.3</v>'
        typ = "neo-Hookean"
    else:
        el = '<density>1</density><c1>0.2</c1><c2>0.05</c2><k>20</k>'
        typ = "Mooney-Rivlin"
    if not a.prestrain:
        return f'<material id="1" name="mat" type="{typ}">{el}</material>'
    # the uncoupled wrapper carries the bulk modulus itself
    ptyp, k = ("prestrain elastic", "") if a.mat == "neo" else ("uncoupled prestrain elastic", "<k>20</k>")
    return (f'<material id="1" name="mat" type="{ptyp}"><density>1</density>{k}'
            f'<elastic type="{typ}">{el}</elastic>'
            '<prestrain type="prestrain gradient"><ramp lc="1">1</ramp>'
            '<F0>1.05,0,0,0,1,0,0,0,0.95</F0></prestrain></material>')


def header(a, w):
    qn = "<max_ups>0</max_ups>" if a.newton else "<max_ups>10</max_ups>"
    w('<?xml version="1.0" encoding="ISO-8859-1"?>')
    w('<febio_spec version="4.0">')
    w('<Module type="solid"/>')
    w('<Control><analysis>STATIC</analysis>')
    w(f'<time_steps>{a.steps}</time_steps><step_size>{1.0/a.steps}</step_size>')
    w('<solver type="solid"><symmetric_stiffness>symmetric</symmetric_stiffness>')
    w('<max_refs>50</max_refs><dtol>0.001</dtol><etol>0.01</etol><rtol>0</rtol><lstol>0.9</lstol>')
    w(f'<qn_method type="BFGS">{qn}</qn_method>')
    w(f'<linear_solver type="{a.solver}"/></solver>')
    w('<time_stepper type="default"><max_retries>5</max_retries><opt_iter>10</opt_iter>'
      f'<dtmin>0.001</dtmin><dtmax>{1.0/a.steps}</dtmax></time_stepper>')
    w('</Control>')
    rb = ""
    if a.joint:
        rb = "".join(f'<material id="{i}" name="{n}" type="rigid body"><density>1</density><E>1</E><v>0.3</v></material>'
                     for i, n in ((2, "A"), (3, "B")))
    w(f'<Material>{material(a)}{rb}</Material>')


def footer(a, w):
    w('<LoadData><load_controller id="1" type="loadcurve"><interpolate>LINEAR</interpolate>'
      '<points><pt>0,0</pt><pt>1,1</pt></points></load_controller></LoadData>')
    w('<Output><plotfile type="febio"><var type="displacement"/></plotfile>'
      f'<logfile><node_data data="ux;uy;uz" delim="," file="{os.path.splitext(os.path.basename(a.o))[0]}_disp.txt"/></logfile></Output>')
    w('</febio_spec>')


def shell(a):
    nx, ny = a.n, 2 * a.n
    hx, hy = 1.0 / nx, 2.0 / ny
    nid = {}
    nodes = []
    for j in range(ny + 1):
        for i in range(nx + 1):
            nid[(i, j)] = len(nodes) + 1
            nodes.append((i * hx, j * hy, 0.0))
    elems = [[nid[(i, j)], nid[(i + 1, j)], nid[(i + 1, j + 1)], nid[(i, j + 1)]]
             for j in range(ny) for i in range(nx)]
    bot = [nid[(i, 0)] for i in range(nx + 1)]
    top = [nid[(i, ny)] for i in range(nx + 1)]
    L = []
    w = L.append
    header(a, w)
    w('<Mesh><Nodes name="all">')
    for i, (x, y, z) in enumerate(nodes):
        w(f'<node id="{i+1}">{x:.10g},{y:.10g},{z:.10g}</node>')
    w('</Nodes>')
    w('<Elements type="quad4" name="part">')
    for i, e in enumerate(elems):
        w(f'<elem id="{i+1}">' + ",".join(map(str, e)) + '</elem>')
    w('</Elements>')
    w('<NodeSet name="bottom">' + ",".join(map(str, bot)) + '</NodeSet>')
    w('<NodeSet name="top">' + ",".join(map(str, top)) + '</NodeSet>')
    w('</Mesh>')
    w('<MeshDomains><ShellDomain name="part" mat="mat"><shell_thickness>0.1</shell_thickness></ShellDomain></MeshDomains>')
    w('<Boundary>')
    w('<bc name="fix" type="zero displacement" node_set="bottom"><x_dof>1</x_dof><y_dof>1</y_dof><z_dof>1</z_dof></bc>')
    w('<bc name="fixs" type="zero shell displacement" node_set="bottom"><sx_dof>1</sx_dof><sy_dof>1</sy_dof><sz_dof>1</sz_dof></bc>')
    w('<bc name="pz" type="prescribed displacement" node_set="top"><dof>z</dof><value lc="1">0.4</value><relative>0</relative></bc>')
    w('<bc name="py" type="prescribed displacement" node_set="top"><dof>y</dof><value lc="1">-0.1</value><relative>0</relative></bc>')
    w('</Boundary>')
    footer(a, w)
    open(a.o, "w").write("\n".join(L) + "\n")
    ndof = 6 * (len(nodes) - len(bot))
    print(f"{a.o}: {len(nodes)} nodes, {len(elems)} quad4 shells, ~{ndof} dofs")

if __name__ == "__main__":
    main()
