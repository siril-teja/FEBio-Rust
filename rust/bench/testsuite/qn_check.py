#!/usr/bin/env python3
"""Compare febio-rs with C++ FEBio under another quasi-Newton method (ROADMAP 4.1d).

The test-suite models febio-rs runs use BFGS. This script rewrites each one to the given
method (default Broyden) and runs it through febio-rs and a febio4 build. It then prints both
runs' statistics: time steps, iterations, residual evaluations and reformations. Same
counts mean the two followed the same iteration path.

usage: qn_check.py --febio4 PATH [--exe febio-rs] [--src DIR] [--work DIR] [--method Broyden]
                   MODEL [MODEL ...]

febio4 needs its shared libraries on LD_LIBRARY_PATH. --src is the TestSuite checkout that
run_testsuite.py fetched.
"""
import argparse
import os
import re
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
STATS = ("Number of time steps completed", "Total number of equilibrium iterations",
         "Total number of right hand evaluations", "Total number of stiffness reformations")


def rewrite(txt, method):
    """the model with its quasi-Newton method set to method"""
    if re.search(r'<qn_method[^>]*type="', txt):
        return re.sub(r'(<qn_method[^>]*type=")[^"]*"', r'\g<1>%s"' % method, txt)
    if "<qn_method" in txt:
        return txt.replace("<qn_method", '<qn_method type="%s"' % method, 1)
    if "<qnmethod>" in txt:
        return re.sub(r"<qnmethod>[^<]*</qnmethod>", "<qnmethod>%s</qnmethod>" % method, txt)
    if '<solver type="solid">' in txt:
        return txt.replace('<solver type="solid">',
                           '<solver type="solid"><qn_method type="%s"/>' % method, 1)
    return txt.replace("<Control>", "<Control><qnmethod>%s</qnmethod>" % method, 1)


def stats(log):
    """(steps, iters, rhs, refs) from a log file, None when it did not finish"""
    try:
        txt = open(log).read()
    except OSError:
        return None
    vals = [re.search(re.escape(k) + r"[ .]*:\s*(\d+)", txt) for k in STATS]
    return tuple(int(v.group(1)) for v in vals) if all(vals) else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--febio4", required=True)
    ap.add_argument("--exe", default=os.path.join(ROOT, "rust", "febio_core", "target", "release", "febio-rs"))
    ap.add_argument("--src", default=os.path.join(ROOT, "rust", "bench", "results", "testsuite", "src"))
    ap.add_argument("--work", default=os.path.join(ROOT, "rust", "bench", "results", "qn_check"))
    ap.add_argument("--method", default="Broyden")
    ap.add_argument("models", nargs="+")
    a = ap.parse_args()
    same = 0
    for m in a.models:
        txt = rewrite(open(os.path.join(a.src, "Verify", m + ".feb")).read(), a.method)
        res = []
        for name, cmd in (("cpp", [a.febio4, "-i", m + ".feb", "-silent"]), ("rs", [a.exe, m + ".feb"])):
            d = os.path.join(a.work, name)
            os.makedirs(d, exist_ok=True)
            open(os.path.join(d, m + ".feb"), "w").write(txt)
            subprocess.run(cmd, cwd=d, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=1800)
            res.append(stats(os.path.join(d, m + ".log")))
        ok = res[0] is not None and res[0] == res[1]
        same += ok
        print(f"{m:6s} febio4 {res[0]}  febio-rs {res[1]}  {'same' if ok else 'DIFFERENT'}")
    print(f"{same}/{len(a.models)} with identical statistics")


if __name__ == "__main__":
    main()
