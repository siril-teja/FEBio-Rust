"""The Rust FE core in-process (ROADMAP 4.10): PyO3 extension febio_rs._core.

    from febio_rs import core
    core.build()                      # once: cargo build of rust/febio_py, copied next to this file
    r = core.solve("model.feb", threads=4)
    r.ok, r.u, r.node_ids, r.steps    # NumPy arrays and step statistics
    r.qoi()                           # ROM, IDP, facet force in double precision
    r.plot(), r.data()                # FEBio plot file and log data records (written by default)

The solver runs with the GIL released, so threads of one Python process can solve models
side by side (febio_rs.sweep(..., engine="core")). Results do not depend on the thread
count or on scheduling.
"""
import os
import shutil
import subprocess
import sysconfig
import time

from . import log as _log
from . import mem as _mem
from .xplt import read_xplt

_HERE = os.path.dirname(os.path.abspath(__file__))
_CRATE = os.path.join(_HERE, "..", "..", "rust", "febio_py")

try:
    from . import _core
except ImportError:  # not built yet
    _core = None


def available():
    """True when the extension module is importable."""
    return _core is not None


def build(release=True, quiet=False):
    """Build rust/febio_py with cargo and install the module next to this file.
    Returns the path of the installed module. Needs cargo and the Python headers."""
    global _core
    crate = os.path.abspath(_CRATE)
    args = ["cargo", "build", "--locked", "--manifest-path", os.path.join(crate, "Cargo.toml")]
    if release:
        args.append("--release")
    if quiet:
        args.append("--quiet")
    subprocess.run(args, check=True)
    lib = os.path.join(crate, "target", "release" if release else "debug", "lib_core.so")
    if not os.path.exists(lib):  # macOS
        lib = lib[:-3] + ".dylib"
    dst = os.path.join(_HERE, "_core" + sysconfig.get_config_var("EXT_SUFFIX"))
    # copy, then rename over the old module: overwriting a loaded library in place
    # crashes the processes that have it mapped
    tmp = dst + ".tmp"
    shutil.copyfile(lib, tmp)
    os.replace(tmp, dst)
    if _core is None:
        import importlib
        _core = importlib.import_module(__package__ + "._core")
    return dst


def _module():
    if _core is None:
        raise ImportError("febio_rs._core is not built: run febio_rs.core.build() "
                          "or `python -m febio_rs build-core`")
    return _core


def read(feb):
    """Read a .feb file with the Rust reader: dict(node_ids, nodes (n x 3), materials,
    surfaces, node_sets)."""
    return _module().read(os.path.abspath(feb))


class CoreResult:
    """Outcome of one in-process solve. Mirrors febio_rs.Result: summary(), data(), plot(),
    qoi(); plus the solution arrays u (n x 3), x0 (n x 3), node_ids (n)."""

    def __init__(self, feb, out, wall, plot_path, log_path):
        self.feb = feb
        self.xplt_path = plot_path
        self.log_path = log_path
        self.wall = wall
        self.ok = out["ok"]
        self.error = out["error"]
        self.equations = out["equations"]
        self.elapsed = out["elapsed"]
        self.node_ids = out["node_ids"]
        self.x0 = out["x0"]
        self.u = out["u"]
        self.steps = out["steps"]
        self.rigid = out["rigid"]
        self._qoi = out["qoi"]
        #: heap bytes of the solver's large buffers by part (matrix pattern, element caches,
        #: linear solver matrix / symbolic / factor) at the end of the run
        self.memory = dict(out.get("memory", {}))
        self.peak_rss_mb = self.rss_growth_mb = None
        self.record_path = None

    @property
    def log(self):
        """Text of the log file ('' without one)."""
        if self.log_path and os.path.exists(self.log_path):
            with open(self.log_path, encoding="latin-1") as f:
                return f.read()
        return ""

    @property
    def returncode(self):
        return 0 if self.ok else 1

    @property
    def stdout(self):
        return ""

    @property
    def stderr(self):
        return self.error or ""

    def summary(self):
        """The keys of febio_rs.Result.summary (timings from the core's profile; None where
        the core has no equivalent), plus steps and retries."""
        s = _log.summary(self.log) if self.log_path else {}
        out = dict(s, ok=self.ok, equations=self.equations,
                   iterations=sum(x["iterations"] for x in self.steps),
                   reformations=sum(x["reformations"] for x in self.steps),
                   rhs_evaluations=sum(x["rhs_evaluations"] for x in self.steps),
                   time_total=self.elapsed, wall=self.wall)
        out.update(steps=len(self.steps), retries=sum(x["retries"] for x in self.steps), engine="core",
                   solver_mb=self.solver_mb, peak_rss_mb=self.peak_rss_mb,
                   rss_growth_mb=self.rss_growth_mb)
        return out

    @property
    def solver_mb(self):
        """Heap of the solver's large buffers at the end of the run (MB; see memory)."""
        return sum(self.memory.values()) / _mem.MB

    def data(self):
        """Data records of the log file (febio_rs.log.data)."""
        return _log.data(self.log)

    def plot(self, last_only=True):
        """The plot file (febio_rs.xplt.Plot)."""
        if not self.xplt_path:
            raise ValueError("solved with plot=False")
        if getattr(self, "plot_format", "xplt") in ("vtk", "vtk.gz"):
            raise ValueError("solved with plot_format='vtk': read the .vtk files "
                             "(<stem>.N.vtk, <stem>.vtk.series) with ParaView or meshio")
        return read_xplt(self.xplt_path, last_only=last_only)

    def qoi(self):
        """Spine QoIs at the final state, in double precision: dict(rom_deg={rigid material id:
        deg}, idp={nucleus material: mean pressure}, facet_force={contact surface: |F|}).
        febio_rs.qoi on the plot and log files gives the same values to float32 precision."""
        return self._qoi

    def __repr__(self):
        s = self.summary()
        return (f"CoreResult({os.path.basename(self.feb)}: ok={s['ok']}, iterations={s['iterations']}, "
                f"total={s['time_total']:.3f} s)")


def solve(feb, threads=1, plot=True, log=True, workdir=None, check=False, plot_format=None,
          record=True):
    """Solve a .feb file with the Rust core in this process.

    threads   worker threads (the result does not depend on it)
    plot/log  True: write <stem>.xplt (or <stem>.N.vtk) / <stem>.log next to the model;
              a path: write there; False: no file. qoi(), u and steps do not need either.
    plot_format  "xplt" (binary, FEBio Studio) or "vtk" (ASCII, one file per state plus
              <stem>.vtk.series, ParaView), "vtk.gz" (the same, gzip-compressed); None: the model's <plotfile type>
    record    True: write the per-step QoI record <stem>.qoi.csv (ROM, IDP, facet force per
              converged step, with the input's SHA-256 and the run's metadata); a path:
              write there; False: none
    workdir   copy the model there first
    check     raise RuntimeError unless the run converges to the end
    """
    feb = os.path.abspath(feb)
    if workdir:
        os.makedirs(workdir, exist_ok=True)
        dst = os.path.join(os.path.abspath(workdir), os.path.basename(feb))
        if dst != feb:
            shutil.copyfile(feb, dst)
        feb = dst
    stem = os.path.splitext(feb)[0]
    if plot_format not in (None, "xplt", "febio", "vtk", "vtk.gz"):
        raise ValueError(f"plot_format must be 'xplt', 'vtk' or 'vtk.gz', not {plot_format!r}")
    pp = stem + ".xplt" if plot is True else (os.path.abspath(plot) if plot else None)
    lp = stem + ".log" if log is True else (os.path.abspath(log) if log else None)
    rp = stem + ".qoi.csv" if record is True else (os.path.abspath(record) if record else None)
    rss0 = max(_mem.current_rss_mb() or 0.0, _mem.process_peak_mb() or 0.0)
    t0 = time.time()
    out = _module().solve(feb, threads=threads, plot=pp, plot_format=plot_format, log=lp,
                          record=rp)
    r = CoreResult(feb, out, time.time() - t0, pp, lp)
    r.record_path = rp
    # the core runs in this process: its peak is the process's, and the growth of that
    # peak during the run bounds the run's own need from below (0 if an earlier, larger
    # run set the peak; concurrent runs share it)
    r.peak_rss_mb = _mem.process_peak_mb()
    r.rss_growth_mb = max(0.0, (r.peak_rss_mb or 0.0) - rss0) if r.peak_rss_mb else None
    r.plot_format = out.get("plot_format")
    if r.plot_format in ("vtk", "vtk.gz"):
        # <stem>.N.vtk per state; xplt_path names the series file
        r.xplt_path = os.path.splitext(pp)[0] + ".vtk.series"
    if check and not r.ok:
        raise RuntimeError(f"the Rust core did not converge on {feb}: {r.error}")
    return r
