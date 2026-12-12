#!/usr/bin/env python3
"""Spine quantities of interest (QoI) from an FEBio run.

  * range of motion: rotation of every rigid body at the last logged state (log file,
    rigid_body_data qx;qy;qz;qw), in degrees
  * intradiscal pressure (IDP): per nucleus material (name contains "nucleus", any
    case), the mean hydrostatic pressure -(sxx+syy+szz)/3 over its elements at the
    last plot state, in the model's stress unit (MPa)
  * facet contact force: per contact surface, the magnitude of FEBio's total contact
    force vector ("contact force" plot variable, FEContactSurface::GetContactForce)

The plot file must contain "stress" (for IDP) and "contact force" (for facet forces).
Values come from the .xplt (float32), so equal runs give exactly equal QoIs.
"""
import math
import sys
import os
import re

from .xplt import read_xplt


def rotations_from_log(log):
    blocks = re.findall(r"Data = qx;qy;qz;qw\n(.*?)\n\n", log, re.S)
    out = {}
    if blocks:
        for line in blocks[-1].strip().splitlines():
            v = line.split()
            q = [float(x) for x in v[1:5]]
            out[v[0]] = 2.0 * math.degrees(math.atan2(math.sqrt(q[0] ** 2 + q[1] ** 2 + q[2] ** 2), q[3]))
    return out


def rotations_from_rb_file(path):
    """Rotation (deg) of each rigid body in the last record of a rigid_body_data file
    written with data="x;y;z;qx;qy;qz;qw" (lines: id x y z qx qy qz qw)."""
    out, last = {}, {}
    for line in open(path):
        v = line.split()
        if len(v) == 8 and not line.startswith("*"):
            last[v[0]] = [float(x) for x in v[4:8]]
    for k, q in last.items():
        out[k] = 2.0 * math.degrees(math.atan2(math.sqrt(q[0] ** 2 + q[1] ** 2 + q[2] ** 2), q[3]))
    return out


def material_names(feb_text):
    return {int(i): n for i, n in re.findall(r'<material id="(\d+)" name="([^"]*)"', feb_text)}


def qoi(feb_path, xplt_path, log_text=None):
    """QoIs of one run: dict(rom_deg={body: deg}, idp={material: p}, facet_force={surface: |F|})."""
    with open(feb_path, encoding="latin-1") as f:
        names = material_names(f.read())
    res = dict(rom_deg=rotations_from_log(log_text) if log_text else {}, idp={}, facet_force={})
    if not os.path.exists(xplt_path):
        return res
    p = read_xplt(xplt_path)
    res.update(_plot_qoi(p, names, p.last))
    return res


def _plot_qoi(p, names, state):
    """IDP and facet forces of one plot state."""
    idp, ff = {}, {}
    stress = state.get("stress", {})
    for k, dom in enumerate(p.domains, start=1):
        name = names.get(dom["part"], dom["name"])
        if "nucleus" not in name.lower() or k not in stress:
            continue
        s = stress[k]
        n = len(s) // 6
        if n:
            pm = sum(-(s[6 * e] + s[6 * e + 1] + s[6 * e + 2]) / 3.0 for e in range(n)) / n
            # several domains can share a material: average by element count
            acc = idp.setdefault(name, [0.0, 0])
            acc[0] += pm * n
            acc[1] += n
    cf = state.get("contact force", {})
    for surf in p.surfaces:
        v = cf.get(surf["id"])
        if v and len(v) >= 3:
            ff[surf["name"]] = math.sqrt(v[0] ** 2 + v[1] ** 2 + v[2] ** 2)
    return dict(idp={k: v[0] / v[1] for k, v in idp.items()}, facet_force=ff)


def _log_steps(log):
    """Per converged step of a febio4 log: (step, time, iterations, reformations, retries),
    and the rigid-body rotations (deg) logged at each time."""
    steps, it, rf, rt = [], 0, 0, 0
    for line in log.splitlines():
        if line.strip().startswith("number of iterations"):
            it = int(line.split(":")[1])
        elif line.strip().startswith("stiffness matrix reformations"):
            rf = int(line.split("=")[1])
        elif "Retrying time step" in line:
            rt += 1
        elif line.startswith("------- converged at time :"):
            steps.append((len(steps) + 1, float(line.split(":")[1]), it, rf, rt))
            rt = 0
    rot = {}
    for t, block in re.findall(r"Time = (\S+)\nData = qx;qy;qz;qw\n(.*?)\n\n", log, re.S):
        d = {}
        for line in block.strip().splitlines():
            v = line.split()
            q = [float(x) for x in v[1:5]]
            d[v[0]] = 2.0 * math.degrees(math.atan2(math.sqrt(q[0] ** 2 + q[1] ** 2 + q[2] ** 2), q[3]))
        rot[float(t)] = d
    return steps, rot


def write_record(feb_path, xplt_path, log_text, path, meta=()):
    """The per-step QoI record (same CSV as the Rust core's <stem>.qoi.csv) of a febio4
    run, one row per plot state: ROM from the log (rigid_body_data qx;qy;qz;qw), IDP and
    facet forces from the plot file (float32). meta: extra (key, value) header lines."""
    import hashlib
    with open(feb_path, "rb") as f:
        raw = f.read()
    names = material_names(raw.decode("latin-1"))
    sha = hashlib.sha256(raw).hexdigest()
    steps, rot = _log_steps(log_text or "")
    p = read_xplt(xplt_path, last_only=False)
    ids = sorted({k for d in rot.values() for k in d}, key=lambda x: (len(x), x))
    with open(path, "w") as f:
        f.write("# FEBio-Rust QoI record\n# engine: febio4\n"
                f"# input: {feb_path}\n# input_sha256: {sha}\n")
        for k, v in meta:
            f.write(f"# {k}: {v}\n")
        header = None
        for i, (t, state) in enumerate(p.states):
            q = _plot_qoi(p, names, state)
            if header is None:
                header = (["step", "time", "iterations", "reformations", "retries"]
                          + [f"rom_deg:{k}" for k in ids]
                          + [f"idp:{_csv(k)}" for k in q["idp"]]
                          + [f"facet_force:{_csv(k)}" for k in q["facet_force"]])
                f.write(",".join(header) + "\n")
            # plot times are float32: match the logged step within that precision
            st = (0, 0.0, 0, 0, 0)
            if i:
                st = next((x for x in steps if abs(x[1] - t) <= 1e-6 * max(1.0, abs(t))),
                          (i, float(t), 0, 0, 0))
            r = next((d for tl, d in rot.items() if abs(tl - st[1]) <= 1e-9 * max(1.0, abs(tl))), {})
            row = [st[0], repr(st[1]), st[2], st[3], st[4]]
            row += [repr(r.get(k, 0.0)) for k in ids]
            row += [repr(v) for v in q["idp"].values()] + [repr(v) for v in q["facet_force"].values()]
            f.write(",".join(str(x) for x in row) + "\n")
        f.write(f"# status: {'normal' if 'N O R M A L' in (log_text or '') else 'error'}\n")


def _csv(s):
    return "".join("_" if (c in ',"' or c.isspace()) else c for c in s)


def compare(a, b):
    """Largest difference per QoI group between two qoi() results, relative to the
    largest magnitude in that group (so a facet that carries no load cannot dominate).
    inf if a quantity exists in only one result; None if the group is empty."""
    out = {}
    for group in ("rom_deg", "idp", "facet_force"):
        keys = set(a[group]) | set(b[group])
        if not keys:
            out[group] = None
            continue
        scale = max([abs(v) for v in a[group].values()] + [abs(v) for v in b[group].values()] + [1e-30])
        worst = 0.0
        for k in keys:
            x, y = a[group].get(k), b[group].get(k)
            worst = float("inf") if (x is None or y is None) else max(worst, abs(x - y) / scale)
        out[group] = worst
    return out


# Tolerances used by the CI gate: rotations come from the log (12 digits), IDP and
# contact forces from the plot file (float32).
TOL = {"rom_deg": 1e-9, "idp": 1e-6, "facet_force": 1e-6}


if __name__ == "__main__":
    log = open(sys.argv[3], encoding="latin-1").read() if len(sys.argv) > 3 else None
    r = qoi(sys.argv[1], sys.argv[2], log)
    for g, d in r.items():
        print(g, {k: round(v, 6) for k, v in d.items()})
