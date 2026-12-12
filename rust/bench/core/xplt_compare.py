#!/usr/bin/env python3
"""Compare two FEBio plot files (.xplt, uncompressed states) written for the same model,
e.g. by C++ FEBio and by the Rust core (ROADMAP 4.9).

Checked: the chunk structure of the root and mesh sections (ids, sizes and every
non-float payload byte for byte, except the software string) and, state by state, every
plot variable per region, relative to the largest magnitude of that variable / region over
all states of either file. Rigid body reaction forces ("rigid force", the "Force" item of the rigid body
objects) are residual-level quantities on free bodies, so they are compared relative to the
largest rigid body reaction of the model.

usage: xplt_compare.py A.xplt B.xplt [--tol 1e-5]
"""
import argparse
import struct
import sys

BRANCH = {
    0x01000000, 0x01010000, 0x01020000, 0x01020001, 0x01021000, 0x01023000, 0x01024000,
    0x01025000, 0x01026000, 0x01040000, 0x01041000, 0x01041100, 0x01042000, 0x01042100,
    0x01042101, 0x01042200, 0x01043000, 0x01043100, 0x01043101, 0x01043200, 0x01044000,
    0x01044100, 0x01044101, 0x01045000, 0x01045100, 0x01046000, 0x01046100, 0x01046101,
    0x01047000, 0x01047100, 0x01047101, 0x01047200, 0x01050000, 0x01051000, 0x01052000,
    0x01050006,
}
FLOATS = {0x01041200, 0x01050004, 0x01050005}
SOFTWARE = 0x01010006
FACET = 0x01047201
# fixed-size (64 byte) names: FEBio leaves bytes after the terminator uninitialized
NAMES = {0x01020004, 0x01045102}
CLASSES = ((0x01023000, 0x02020300, "node"), (0x01024000, 0x02020400, "domain"),
           (0x01025000, 0x02020500, "surface"))
OBJECT_ITEMS = ["Position", "Velocity", "Acceleration", "Euler angles (deg)", "Angular velocity",
                "Angular acceleration", "Force", "Moment"]
# compared relative to the largest value over all regions (rigid bodies)
GLOBAL_SCALE = {"rigid force", "object Force"}


def chunks(d, a, b):
    p = a
    while p + 8 <= b:
        c, s = struct.unpack_from("<II", d, p)
        yield c, p + 8, p + 8 + s
        p += 8 + s


def find(d, a, b, path):
    if not path:
        return [(a, b)]
    out = []
    for c, s, e in chunks(d, a, b):
        if c == path[0]:
            out += find(d, s, e, path[1:])
    return out


def tree(d, a, b):
    return [(c, tree(d, s, e) if c in BRANCH else d[s:e]) for c, s, e in chunks(d, a, b)]


def structure(x, y, path, diffs):
    if len(x) != len(y):
        diffs.append(f"{path}: {len(x)} vs {len(y)} chunks")
    for i, ((ca, va), (cb, vb)) in enumerate(zip(x, y)):
        p = f"{path}/{ca:08x}[{i}]"
        if ca != cb:
            diffs.append(f"{p}: id {ca:08x} vs {cb:08x}")
        elif isinstance(va, list) != isinstance(vb, list):
            diffs.append(f"{p}: branch vs leaf")
        elif isinstance(va, list):
            structure(va, vb, p, diffs)
        elif ca == SOFTWARE:
            continue
        elif ca in NAMES:
            if va.split(b"\0")[0] != vb.split(b"\0")[0]:
                diffs.append(f"{p}: name {va.split(b'\0')[0]!r} vs {vb.split(b'\0')[0]!r}")
        elif len(va) != len(vb):
            diffs.append(f"{p}: {len(va)} vs {len(vb)} bytes")
        elif ca in FLOATS:
            fa, fb = struct.unpack(f"<{len(va) // 4}f", va), struct.unpack(f"<{len(vb) // 4}f", vb)
            if ca == 0x01041200:  # node coordinates: (id, x, y, z)
                ia = struct.unpack(f"<{len(va) // 4}i", va)[0::4]
                ib = struct.unpack(f"<{len(vb) // 4}i", vb)[0::4]
                if ia != ib:
                    diffs.append(f"{p}: node ids differ")
            if any(abs(u - v) > 1e-6 * max(abs(u), abs(v), 1.0) for u, v in zip(fa, fb)):
                diffs.append(f"{p}: floats differ")
        elif ca == FACET:
            # (id, nf, nodes...): FEBio leaves the entries past the nf nodes uninitialized
            ia, ib = struct.unpack(f"<{len(va) // 4}i", va), struct.unpack(f"<{len(vb) // 4}i", vb)
            if ia[:2 + ia[1]] != ib[:2 + ib[1]]:
                diffs.append(f"{p}: facet differs")
        elif va != vb:
            diffs.append(f"{p}: payload differs")


def dictionary(d):
    names = {}
    for dic, _, cls in CLASSES:
        names[cls] = []
        for s, e in find(d, 4, len(d), [0x01000000, 0x01020000, dic, 0x01020001]):
            raw = d[find(d, s, e, [0x01020004])[0][0]:][:64]
            names[cls].append(raw.split(b"\0")[0].decode())
    return names


def states(d, names):
    out = []
    for s, e in find(d, 4, len(d), [0x02000000]):
        t = struct.unpack_from("<f", d, find(d, s, e, [0x02010000, 0x02010002])[0][0])[0]
        st = {}
        for _, sid, cls in CLASSES:
            for vs, ve in find(d, s, e, [0x02020000, sid, 0x02020001]):
                vid = None
                for c, a, b in chunks(d, vs, ve):
                    if c == 0x02020002:
                        vid = struct.unpack_from("<I", d, a)[0]
                    elif c == 0x02020003:
                        for r, ra, rb in chunks(d, a, b):
                            st[(names[cls][vid - 1], r)] = struct.unpack(f"<{(rb - ra) // 4}f", d[ra:rb])
        for os_, oe in find(d, s, e, [0x02040000, 0x01051000]):
            oid = None
            for c, a, b in chunks(d, os_, oe):
                if c == 0x01050001:
                    oid = struct.unpack_from("<I", d, a)[0]
                elif c in (0x01050004, 0x01050005):
                    st[("object " + ("position" if c == 0x01050004 else "rotation"), oid)] = \
                        struct.unpack(f"<{(b - a) // 4}f", d[a:b])
                elif c == 0x01050006:
                    for r, ra, rb in chunks(d, a, b):
                        st[("object " + OBJECT_ITEMS[r], oid)] = struct.unpack(f"<{(rb - ra) // 4}f", d[ra:rb])
        out.append((t, st))
    return out


def compare(path_a, path_b, tol=1e-5, out=print):
    """True when the files agree; prints a report through `out`."""
    a, b = open(path_a, "rb").read(), open(path_b, "rb").read()
    ok = True
    diffs = []
    for cid in (0x01000000, 0x01040000):
        ta = tree(a, *find(a, 4, len(a), [cid])[0])
        tb = tree(b, *find(b, 4, len(b), [cid])[0])
        structure(ta, tb, f"{cid:08x}", diffs)
    if diffs:
        ok = False
        out(f"  structure: {len(diffs)} differences")
        for x in diffs[:20]:
            out("    " + x)
    sa, sb = states(a, dictionary(a)), states(b, dictionary(b))
    if len(sa) != len(sb):
        ok = False
        out(f"  states: {len(sa)} vs {len(sb)}")
    # scale: largest magnitude of a variable / region over all states of both files
    scale = {}
    for _, x in sa + sb:
        for k, u in x.items():
            key = (k[0], None) if k[0] in GLOBAL_SCALE else k
            scale[key] = max(scale.get(key, 0.0), max(map(abs, u), default=0.0))
    worst = {}
    for (ta, xa), (tb, xb) in zip(sa, sb):
        if ta != tb:
            ok = False
            out(f"  state time {ta} vs {tb}")
        for k in set(xa) | set(xb):
            if k not in xa or k not in xb or len(xa[k]) != len(xb[k]):
                ok = False
                out(f"  t={ta}: {k} missing or of different size")
                continue
            sc = scale[(k[0], None) if k[0] in GLOBAL_SCALE else k]
            err = max((abs(p - q) for p, q in zip(xa[k], xb[k])), default=0.0)
            rel = err / sc if sc > 0 else 0.0
            if rel >= worst.get(k[0], (-1.0,))[0]:
                worst[k[0]] = (rel, ta, k[1], sc)
    for name in sorted(worst):
        rel, t, region, sc = worst[name]
        bad = rel > tol
        ok &= not bad
        out(f"  {name:28s} max rel diff {rel:9.2e} (t={t:g}, region {region}, scale {sc:.3e})"
            f"{'  FAIL' if bad else ''}")
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--tol", type=float, default=1e-5)
    o = ap.parse_args()
    ok = compare(o.a, o.b, o.tol)
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()


def log_records(path):
    """FEBio log data records: {(record name, step): {item: [values]}}"""
    out = {}
    text = open(path, encoding="latin-1").read()
    for blk in text.split("\nData Record #")[1:]:
        lines = blk.split("\n")
        step = int(lines[2].split("=")[1])
        name = lines[4].split("=", 1)[1].strip()
        rows = {}
        for ln in lines[5:]:
            if ln.startswith("File ="):
                continue
            v = ln.replace(",", " ").split()
            try:
                vals = [float(x) for x in v]
            except ValueError:
                break
            if not vals:
                break
            rows[int(vals[0])] = vals[1:]
        out[(name, step)] = rows
    return out


def compare_logs(path_a, path_b, tol=1e-5, out=print):
    """Compare the data records of two log files (same records): per record and field,
    relative to the largest magnitude of that field over all items and steps; force and
    moment fields (F*, M*, R*) relative to the largest of the record's force / moment
    fields."""
    a, b = log_records(path_a), log_records(path_b)
    ok = set(a) == set(b)
    if not ok:
        out(f"  log records differ: {sorted(set(a) ^ set(b))[:6]}")
    names = sorted({k[0] for k in a if k in b})
    for name in names:
        fields = name.split(";")
        keys = [k for k in a if k[0] == name and k in b]
        scale = [0.0] * len(fields)
        for k in keys:
            for r in list(a[k].values()) + list(b[k].values()):
                for j, v in enumerate(r):
                    scale[j] = max(scale[j], abs(v))
        group = lambda f: f[0] if f[0] in "FMR" and len(f) == 2 else f
        gs = {}
        for j, f in enumerate(fields):
            gs[group(f)] = max(gs.get(group(f), 0.0), scale[j])
        worst = [0.0] * len(fields)
        for k in keys:
            if set(a[k]) != set(b[k]):
                ok = False
                out(f"  {name} step {k[1]}: items differ")
                continue
            for item, r in a[k].items():
                for j, (x, y) in enumerate(zip(r, b[k][item])):
                    sc = gs[group(fields[j])]
                    worst[j] = max(worst[j], abs(x - y) / sc if sc > 0 else 0.0)
        for j, f in enumerate(fields):
            bad = worst[j] > tol
            ok &= not bad
            out(f"  log {f:8s} max rel diff {worst[j]:9.2e}{'  FAIL' if bad else ''}")
    return ok
