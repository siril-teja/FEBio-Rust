#!/usr/bin/env python3
"""Thread-count determinism at spine scale: run the first steps of a Finley model with
febio-rs on 1 thread and on N threads and require byte-identical QoI records (ROM, IDP,
facet forces, iteration counts) and logs (iteration lines, data records; timings excluded).

The unit tests check the solver's serial/parallel equivalence on small matrices; a
thread-count dependence in the LU's parallel updates once showed only on full spine
matrices (n = 112,764), so this check runs one.

usage: thread_check.py --febio-rs PATH --workdir DIR [--model 49F_L45_hybrid] [--steps 2] [--threads 4]
"""
import argparse
import glob
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_finley as F  # noqa: E402

ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--febio-rs", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--model", default="49F_L45_hybrid")
    ap.add_argument("--steps", type=int, default=2)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    os.makedirs(a.workdir, exist_ok=True)
    src = next(os.path.dirname(f) for f in glob.glob(os.path.join(ROOT, "models", "finley2018", "*F", a.model + ".feb")))
    feb = F.prepare(src, a.workdir, a.model)
    text = open(feb, encoding="latin-1").read()
    text, n = re.subn(r"<time_steps>\d+</time_steps>", f"<time_steps>{a.steps}</time_steps>", text)
    assert n == 1
    short = os.path.join(a.workdir, f"{a.model}_{a.steps}.feb")
    open(short, "w", encoding="latin-1").write(text)
    out = {}
    for t in (1, a.threads):
        base = os.path.join(a.workdir, f"{a.model}_t{t}")
        subprocess.run([os.path.abspath(a.febio_rs), "-i", short, "-o", base + ".log", "-plot-format", "none",
                        "-qoi", base + ".csv", "-threads", str(t), "-silent"], check=True)
        qoi = [l for l in open(base + ".csv") if not l.startswith("#")]
        # the whole log except wall-clock timings
        log = [l for l in open(base + ".log", errors="replace") if not re.search(r"sec\)\s*$", l)]
        out[t] = (qoi, log)
    same = out[1] == out[a.threads]
    print(f"{a.model}, {a.steps} steps: QoI record and log on 1 and {a.threads} threads "
          + ("byte-identical" if same else "DIFFER"))
    print("".join(out[1][0]), end="")
    if not same:
        print("".join(out[a.threads][0]), end="")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
