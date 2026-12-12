"""Parameter sweeps and load cases: many runs side by side (ROADMAP 5.3), with febio4 or
the in-process Rust core (ROADMAP 4.10)."""
import itertools
import os
from concurrent.futures import ThreadPoolExecutor

from . import mem as _mem
from .feb import set_values
from .run import run


def grid(params):
    """Cartesian product of parameter values: {path: [v1, v2, ...]} -> [ {path: v}, ... ]
    (last path varies fastest)."""
    keys = list(params)
    return [dict(zip(keys, vals)) for vals in itertools.product(*(params[k] for k in keys))]


def sweep(feb, cases, workdir, threads=1, jobs=None, solver="rust", febio=None, timeout=None,
          engine="auto", plot=False, plot_format=None, record=True, mem_fraction=0.8):
    """Run one copy of `feb` per case, `jobs` at a time, each on `threads` threads.

    cases    list of {path: value} edits (see febio_rs.set_values), e.g. from grid();
             a case may also be {} (the unmodified model)
    workdir  case i runs in workdir/case_<i>/
    jobs     concurrent runs. Default: case 0 runs alone first, then the others run
             min(CPU count // threads, mem_fraction * available memory / per-run memory)
             at a time, at least 1, where per-run memory is case 0's peak (febio4: its
             process; core: the growth of this process's peak, at least the solver's
             buffers). sweep.jobs_used tells the choice.
    mem_fraction  share of the available memory the sweep may plan for (default 0.8)
    engine   as in febio_rs.run: "auto" (default; the Rust core in this process where it
             applies, runs in threads with the GIL released), "core" or "febio"
    plot     Rust core: write a plot file per case (default False: batch runs keep only the
             text log; qoi() comes from the solver in double precision). febio4 always
             writes the model's plot file. plot_format as in febio_rs.run.
    record   write each case's QoI record case_<i>/<stem>.qoi.csv (default True)
    Returns the Results in case order. Each run is deterministic, so the results do not
    depend on jobs or on scheduling.
    """
    os.makedirs(workdir, exist_ok=True)
    name = os.path.basename(feb)

    def one(i):
        d = os.path.join(workdir, f"case_{i}")
        os.makedirs(d, exist_ok=True)
        dst = os.path.join(d, name)
        set_values(feb, dst, cases[i])
        return run(dst, febio=febio, solver=solver, threads=threads, timeout=timeout, engine=engine,
                   plot=plot, plot_format=plot_format, record=record)

    results = []
    if jobs is None:
        jobs = max(1, (os.cpu_count() or 1) // max(1, threads))
        if len(cases) > 1 and jobs > 1:
            results.append(one(0))
            need = per_run_mb(results[0])
            avail = _mem.available_mb()
            if need and avail:
                jobs = max(1, min(jobs, int(mem_fraction * avail / need)))
    sweep.jobs_used = jobs
    with ThreadPoolExecutor(max_workers=jobs) as ex:
        return results + list(ex.map(one, range(len(results), len(cases))))


def per_run_mb(r):
    """Memory one run needs (MB) for planning concurrent runs: the febio4 process's peak,
    or for the in-process core the growth of the process peak during the run (at least
    the solver's buffers). None if unknown."""
    s = r.summary()
    if s.get("engine") == "core":
        vals = [v for v in (s.get("rss_growth_mb"), s.get("solver_mb")) if v]
        return max(vals) if vals else None
    return s.get("peak_rss_mb")
