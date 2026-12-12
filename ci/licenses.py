#!/usr/bin/env python3
"""Rust dependency licences: keep Licence.md's crate table current and enforce the policy.

  python3 ci/licenses.py            rewrite the crate table in Licence.md
  python3 ci/licenses.py --check    fail if the table is stale, a direct dependency is not
                                    pinned with "=x.y.z", or a licence does not allow
                                    commercial use (see ALLOWED)
  python3 ci/licenses.py --notices FILE
                                    write the licence texts of every crate compiled into
                                    the febio-rs binary (for release archives)

Reads `cargo metadata --locked` of the three Rust projects, so it needs the crates in the
local cargo registry (any cargo build or fetch provides them).
"""
import json
import os
import re
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PROJECTS = ["febio_rs_solver", "febio_core", "febio_py"]
# platforms the dependency graph is resolved for (release targets plus Intel macOS);
# drops cfg-only dependencies such as loom that no real build compiles
PLATFORMS = ["x86_64-unknown-linux-gnu", "aarch64-unknown-linux-gnu",
             "x86_64-apple-darwin", "aarch64-apple-darwin"]
LICENCE_MD = os.path.join(ROOT, "Licence.md")
BEGIN, END = "<!-- crates:begin -->", "<!-- crates:end -->"

# SPDX identifiers that allow commercial use, modification and redistribution (permissive).
ALLOWED = {
    "MIT", "Apache-2.0", "Apache-2.0 WITH LLVM-exception", "BSD-2-Clause", "BSD-3-Clause",
    "Zlib", "Unlicense", "0BSD", "ISC", "BSL-1.0", "CC0-1.0", "Unicode-3.0", "Unicode-DFS-2016",
}


def metadata(project):
    out = subprocess.run(
        ["cargo", "metadata", "--format-version", "1", "--locked"]
        + [a for t in PLATFORMS for a in ("--filter-platform", t)],
        cwd=os.path.join(ROOT, "rust", project), check=True, capture_output=True, text=True,
    ).stdout
    return json.loads(out)


def allowed(expr):
    """True if the SPDX expression can be satisfied with ALLOWED licences only."""
    tokens = re.findall(r"\(|\)|[^\s()]+(?: WITH [^\s()]+)?", expr.replace("/", " OR "))
    pos = 0

    def parse_or():
        nonlocal pos
        ok = parse_and()
        while pos < len(tokens) and tokens[pos] == "OR":
            pos += 1
            ok = parse_and() or ok
        return ok

    def parse_and():
        nonlocal pos
        ok = parse_atom()
        while pos < len(tokens) and tokens[pos] == "AND":
            pos += 1
            ok = parse_atom() and ok
        return ok

    def parse_atom():
        nonlocal pos
        t = tokens[pos]
        pos += 1
        if t == "(":
            ok = parse_or()
            pos += 1  # ")"
            return ok
        return t in ALLOWED

    try:
        ok = parse_or()
    except IndexError:
        return False
    return ok and pos == len(tokens)


def collect():
    """{(name, version): {licence, repository, projects:set, kinds:set}} and unpinned deps."""
    crates, unpinned, binary = {}, [], set()
    for project in PROJECTS:
        md = metadata(project)
        pkgs = {p["id"]: p for p in md["packages"]}
        local = {i for i, p in pkgs.items() if p["source"] is None}
        for i in local:
            for d in pkgs[i]["dependencies"]:
                if d["source"] is not None and not re.fullmatch(r"=\d+\.\d+\.\d+", d["req"]):
                    unpinned.append(f"{pkgs[i]['name']}: {d['name']} = \"{d['req']}\"")
        nodes = {n["id"]: n for n in md["resolve"]["nodes"]}
        # kind of use: reach each crate from the local packages through normal, build or dev edges
        kinds = {}
        stack = [(i, "normal") for i in local]
        while stack:
            i, kind = stack.pop()
            for dep in nodes[i]["deps"]:
                for dk in dep["dep_kinds"]:
                    if i not in local and dk["kind"] == "dev":
                        continue
                    k = kind if kind != "normal" else (dk["kind"] or "normal")
                    seen = kinds.setdefault(dep["pkg"], set())
                    if k not in seen:
                        seen.add(k)
                        stack.append((dep["pkg"], k))
        for i, ks in kinds.items():
            p = pkgs[i]
            if i in local:
                continue
            key = (p["name"], p["version"])
            c = crates.setdefault(key, {"licence": p["license"] or "(none)",
                                        "repository": p["repository"] or "",
                                        "authors": ", ".join(re.sub(r"\s*<[^>]*>", "", a) for a in p.get("authors") or []),
                                        "projects": set(), "kinds": set(),
                                        "dir": os.path.dirname(p["manifest_path"])})
            c["projects"].add(project)
            c["kinds"] |= ks
            if project == "febio_core" and "normal" in ks:
                binary.add(key)
    return crates, sorted(set(unpinned)), binary


def table(crates):
    short = {"febio_rs_solver": "solver", "febio_core": "core", "febio_py": "py"}
    rows = ["| crate | version | licence | commercial use | used by | use |",
            "|---|---|---|---|---|---|"]
    for (name, ver), c in sorted(crates.items()):
        used = ", ".join(short[p] for p in PROJECTS if p in c["projects"])
        kind = "compiled in" if "normal" in c["kinds"] else ("build only" if "build" in c["kinds"] else "tests only")
        ok = "yes" if allowed(c["licence"]) else "**NO**"
        link = f"[{name}]({c['repository']})" if c["repository"] else name
        rows.append(f"| {link} | {ver} | {c['licence']} | {ok} | {used} | {kind} |")
    return "\n".join(rows)


MIT = """
MIT License

Copyright (c) {}

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
"""


def notices(crates, binary, path):
    names = re.compile(r"^(LICEN[CS]E|COPYING|NOTICE|COPYRIGHT)", re.I)
    with open(path, "w") as out:
        out.write("Third-party licences of the crates compiled into febio-rs\n")
        out.write("(generated by ci/licenses.py --notices)\n")
        for key in sorted(binary):
            c = crates[key]
            out.write("\n" + "=" * 78 + f"\n{key[0]} {key[1]}  ({c['licence']})\n" + "=" * 78 + "\n")
            dirs = [c["dir"]]
            vendor = os.path.join(c["dir"], "vendor")  # vendored C sources (METIS, GKlib)
            if os.path.isdir(vendor):
                dirs += [os.path.join(vendor, v) for v in sorted(os.listdir(vendor))
                         if os.path.isdir(os.path.join(vendor, v))]
            files = []
            for d in dirs:
                files +=[os.path.join(d, f) for f in sorted(os.listdir(d))
                          if names.match(f) and os.path.isfile(os.path.join(d, f))]
            if not files:
                # the published crate carries no licence file: state its licence, with the
                # standard MIT text and the authors from its manifest where it is MIT
                out.write(f"(no licence file in the published crate; licence {c['licence']}, "
                          f"source {c['repository']})\n")
                if c["licence"] == "MIT":
                    out.write(MIT.format(c["authors"] or key[0] + " authors"))
            for f in files:
                out.write(f"\n--- {os.path.relpath(f, c['dir'])} ---\n")
                with open(f, errors="replace") as fh:
                    out.write(fh.read())


def main():
    crates, unpinned, binary = collect()
    if "--notices" in sys.argv:
        notices(crates, binary, sys.argv[sys.argv.index("--notices") + 1])
        return 0
    with open(LICENCE_MD) as fh:
        text = fh.read()
    head, rest = text.split(BEGIN, 1)
    _, tail = rest.split(END, 1)
    new = f"{head}{BEGIN}\n{table(crates)}\n{END}{tail}"
    if "--check" not in sys.argv:
        with open(LICENCE_MD, "w") as fh:
            fh.write(new)
        print(f"{len(crates)} crates written to Licence.md")
    bad = [f"{n} {v}: {c['licence']}" for (n, v), c in sorted(crates.items()) if not allowed(c["licence"])]
    errors = []
    if "--check" in sys.argv and new != text:
        errors.append("Licence.md crate table is stale: run python3 ci/licenses.py")
    errors += [f"not pinned to an exact version: {u}" for u in unpinned]
    errors += [f"licence not on the commercial-use allow list: {b}" for b in bad]
    for e in errors:
        print("error:", e, file=sys.stderr)
    if not errors:
        print(f"ok: {len(crates)} crates, all direct dependencies pinned, all licences allow commercial use")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
