# febio_rs: Python driver

Runs the `febio4` executable of this repository, or the Rust FE core in-process (`febio_rs.core`), and reads the results. Standard library only (Python ≥ 3.8), except `febio_rs.core`, which needs NumPy and the built extension.

```python
import sys; sys.path.insert(0, "python")   # or: export PYTHONPATH=python
import febio_rs as fr

r = fr.run("model.feb", threads=4, check=True)   # Rust core (default) or febio4, see Engines
r.summary()        # ok, equations, iterations, reformations, timings (s)
r.data()           # data blocks written to the log: [{time, data, rows}]
p = r.plot()       # plot file, last state: p.vars, p.domains, p.surfaces, p.states
r.qoi()            # spine QoIs: range of motion (deg), IDP per nucleus, facet force per surface

# parameter study: edit a copy of the input
for c1 in (0.05, 0.1, 0.2):
    f = fr.set_values("model.feb", f"c1_{c1}.feb", {"Material/material[@name='nucleus']/c1": c1})
    print(c1, fr.run(f, solver="rust").qoi()["rom_deg"])
```

Parameter sweeps and load cases run side by side, e.g. 8 runs × 4 threads on 32 cores:

```python
cases = fr.grid({"Material/material[@name='nucleus']/c1": [0.05, 0.1, 0.2],
                 "Control/time_steps": [50, 100]})
results = fr.sweep("model.feb", cases, "runs", threads=4, jobs=8)   # Results in case order
results = fr.sweep("model.feb", cases, "runs", threads=4)           # jobs from cores and memory
```

- **Memory planning:** with `jobs=None` (default) case 0 runs alone, then the rest run `min(cores // threads, mem_fraction × available memory / case 0's peak)` at a time (`mem_fraction=0.8`; `fr.sweep.jobs_used` gives the choice). `summary()` reports `peak_rss_mb` (febio4: its process; core: this process's peak), and for the core `solver_mb` (solver buffers, `r.memory` by part) and `rss_growth_mb` (growth of the process peak during the run). On Finley 59F L4–L5 the core's estimate is 450 MB against 454 MB measured for a standalone `febio-rs` run.

- **Finding `febio4`:** `febio=` argument, then `$FEBIO4`, then `febio4` on `PATH`, then `build/bin` or `cmbuild/bin` in the repository.
- **`run` options:**
  - `solver` writes a config file with that default linear solver; without it the model's own setting is used.
  - `threads` sets `OMP_NUM_THREADS` and `MKL_NUM_THREADS`.
  - `deterministic=False` passes `-nondeterministic`.
  - `workdir` runs on a copy of the model in that directory.
- **QoIs:**
  - need `stress` and `contact force` in the model's plot file, and rigid-body rotations (`qx;qy;qz;qw`) in the log;
  - see `febio_rs/qoi.py`.
- **Command line:** `python -m febio_rs run model.feb --solver rust --threads 4 --qoi` prints the summary as JSON.
## Engines

`run` and `sweep` take `engine=`:
- **`"auto"` (default):** the in-process Rust core when it is built and supports the model; `febio4` otherwise.
  - Options that only `febio4` has also select it: `solver` other than `"rust"`, `config`, `deterministic=False`, `timeout`.
- **`"core"`:** the Rust core only. A model it does not support raises `ValueError`.
- **`"febio"`:** the `febio4` executable (the C++ reference).

Both engines return objects with `ok`, `summary()`, `data()`, `plot()` and `qoi()`. The core's `CoreResult` also carries NumPy arrays. Its log has FEBio's step, iteration and termination lines, so `summary()` reports the same counts.

## Rust core in-process (`febio_rs.core`)

The PyO3 extension `febio_rs._core` (crate `rust/febio_py`) runs the Rust static solver inside Python. No `febio4` and no subprocess are involved.

```python
from febio_rs import core
core.build()                     # once (or: python -m febio_rs build-core); needs cargo
r = core.solve("model.feb", threads=4, check=True)
r.u, r.x0, r.node_ids            # NumPy: final displacements (n x 3), coordinates, node ids
r.steps                          # per step: time, iterations, reformations, rhs_evaluations, ...
r.rigid                          # per rigid body: id, position, quaternion
r.qoi()                          # ROM, IDP, facet force in double precision
r.plot(), r.data()               # FEBio plot file and log data records (<stem>.xplt / .log)
core.solve("model.feb", plot_format="vtk")   # ASCII <stem>.N.vtk + <stem>.vtk.series instead
core.solve("model.feb", plot=False)          # no plot file; qoi(), u, steps still available
info = core.read("model.feb")    # nodes, materials, surfaces, node sets

# sweeps in threads of one process (the solver releases the GIL); by default no plot
# file per case (plot=True to keep them), only the text log
rs = fr.sweep("model.feb", cases, "runs", threads=2, jobs=4, engine="core")
```

- **Determinism:** results are bitwise identical for any `threads` and any scheduling, and identical to `rust/febio_core/examples/solve`.
- **Options:**
  - `plot=False` / `log=False` skip the files; a path writes them there.
  - `plot_format="xplt"` (binary, FEBio Studio) or `"vtk"` (ASCII, ParaView; `plot()` reads only `.xplt`) or `"vtk.gz"` (the same gzipped, ~2.6× smaller; `gunzip` before opening the `.vtk.series` in ParaView); default: the model's `<plotfile type>`. Contact variables go to `<stem>.surface.N.vtk` (contact facets only). `<plot_stride>` and `<output_stride>` thin the plot and log states.
  - `fr.run(..., plot=False, plot_format=...)` and `fr.sweep(..., plot=False)` pass these to the core; `febio4` always writes the model's plot file (its `qoi()` reads it).
  - `record=True` (default in `core.solve`, `fr.run`, `fr.sweep`) writes `<stem>.qoi.csv`: ROM, IDP and facet force per converged step plus metadata (release, input SHA-256, equations, threads, status, wall time); `r.record_path` names it, `record=False` turns it off. With `febio4` the same file is built from the log and plot file (one row per plot state; `fr.write_qoi_record(feb, xplt, log_text, path)`).
  - `run --engine core` on the command line.
- **Coverage:** the Rust core's feature set (ROADMAP Phase 4). Models outside it raise `ValueError` with the reason; use `febio_rs.run` for those.

- **Tests:** `python3 -m unittest discover -s python/tests`. The run tests need `febio4`; the core tests need the built extension.
