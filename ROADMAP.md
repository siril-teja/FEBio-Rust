# FEBio-Rust Roadmap

## Objective

Build an open-source nonlinear FE solver for spine biomechanics that is as fast as possible on bare-metal multicore machines. It must not give up accuracy or reproducibility to get there.

## Targets

| | Target | Measured on |
|---|---|---|
| Speed | ≥ 5× faster end to end than upstream FEBio 4.13 + PARDISO | Finley et al. 2018 L4–L5 and L1–L5 models, up to 32 cores + one NVIDIA L40 GPU |
| Accuracy | Same iteration counts; displacements and range of motion within 1e-9, intradiscal pressure and facet contact forces within 1e-6 (relative) of upstream FEBio | same models |
| Determinism | Byte-identical output for every run and every thread count | CI gate |
| Build | One `cargo build`, no vendor libraries | Linux, macOS, Windows |
| Use | Python API for scripting, parameter studies and calibration | — |

Completing every item below should reach these targets.

## How we work

- **One item = one pull request** into `main`, gated by CI: the regression check, the determinism check and the version and changelog policy.
- **Every speed item comes with benchmark numbers** and leaves the output unchanged.
- **Until the Rust core is complete, C++ FEBio is the reference:** every Rust-core item must match it.

Status: ✅ done · 🟡 partly done · 🔄 in progress · ⬜ planned · ➖ closed (measured, not worth doing)

## Phase 1 — Fast linear solver and reproducible runs (done)

| # | Item | Status |
|---|---|---|
| 1.1 | Parallel sparse direct solver in Rust (LDLᵀ / LU) | ✅ |
| 1.2 | CI gate: PARDISO vs Rust regression | ✅ |
| 1.3 | Bitwise-reproducible runs by default | ✅ #4 |
| 1.4 | PARDISO symbolic reuse | ✅ #5 |
| 1.5 | Versioning and PR policy | ✅ #7 |
| 1.6 | Fiber-direction memoization | ✅ #6 |
| 1.7 | Deterministic parallel element loops (solid, biphasic) | ✅ #8 |
| 1.8 | OpenMP idle threads sleep during the Rust solve | ✅ #9 |

## Phase 2 — Real models and baseline

| # | Item | Status |
|---|---|---|
| 2.1 | Finley 2018 lumbar models in `models/` + benchmark driver | ✅ |
| 2.2 | Trim to the solid mechanics we need (drop fluid, FSI, RVE, optimization) | ✅ #11 |
| 2.3 | CI smoke test on a published FSU model | ✅ |
| 2.4 | Scaling study, 4–32 cores and NUMA | ⬜ |
| 2.5 | Python driver for the `febio4` executable (run, parse log and plot files) | ✅ |
| 2.6 | Rust LDLᵀ pivot threshold for stiff/soft mixed systems | ✅ |
| 2.7 | Rust LU: refine only while it helps | ✅ |
| 2.8 | Spine quantities of interest (range of motion, intradiscal pressure, facet contact force) in benchmarks and the CI gate | ✅ |

## Phase 3 — Remove remaining bottlenecks in the C++ host

| # | Item | Status |
|---|---|---|
| 3.1 | Cheaper restart snapshot per time step (measured: 2.2% of wall on Finley 49F at 4 threads; the snapshot buffer is already reused; superseded by the Rust core, which keeps no serialized snapshot) | ➖ |
| 3.2 | Reuse the stiffness sparsity pattern across time steps | ✅ #28 |
| 3.3 | Type-tag material point lookup (no `dynamic_cast`) (measured: 0.64% of CPU on Finley 49F; superseded by the Rust core) | ➖ |
| 3.4 | Deterministic parallel contact | ✅ |
| 3.5 | Deterministic parallel springs, rigid bodies and surface loads | ✅ |
| 3.6 | Faster contact search (spatial index) (measured: the octree search is 0.13% of CPU in the C++ host and 0.7% of wall in the Rust core on Finley 49F) | ➖ |
| 3.7 | Parallel triangular solve | ✅ #22 |
| 3.8 | Top-of-tree parallel factorization | ✅ #23 |
| 3.9 | Portable release builds (runtime CPU dispatch) | ✅ |
| 3.10 | Pipelined ordered assembly (compute next chunk while one thread assembles) | ✅ |
| 3.11 | Graph-colored parallel assembly (deterministic, thread-count independent) | ✅ |
| 3.12 | Faster Rust LU on large non-symmetric systems (≥ PARDISO) | ✅ |
| 3.13 | GPU mixed-precision LU: FP32 factorization and solves on the GPU (NVIDIA L40, 48 GB), FP64 refinement on the CPU, automatic FP64 fallback; opt-in, QoIs within tolerance | ⬜ |
| 3.14 | GPU FP64 direct solver (NVIDIA cuDSS) as an optional linear solver; compare with 3.13 and the 32-core CPU solver | ⬜ |
| 3.15 | Overlap CPU assembly with GPU factorization and solves | ⬜ |

## Phase 4 — Rust FE core

| # | Item | Status |
|---|---|---|
| 4.1 | Core: mesh, degrees of freedom, assembly, Newton/BFGS, time stepping | ✅ |
| 4.1a | Static solver: solids, fixed/prescribed BCs, springs, pressure loads; FEBio's BFGS, line search, convergence, auto time stepping (matches FEBio's iterations and retries) | ✅ |
| 4.1b | Rigid bodies in the solver (fixed dofs, forces and moments; rigid–deformable coupling of solids, springs and pressure) | ✅ |
| 4.1c | Contact in the solver (sliding-elastic, sliding2, node-on-facet; augmentation) | ✅ |
| 4.1d | Broyden quasi-Newton (FEBio's `FEBroydenStrategy`; `qnmethod` 1 / `qn_method type="Broyden"`, FEBio's default for biphasic analyses) and the `max_buffer_size` / `cycle_buffer` controls for both methods: on the 21 test-suite models febio-rs runs, switched to Broyden, 18 give C++ FEBio's statistics exactly (`rust/bench/testsuite/qn_check.py`); co16, co20, co21 are round-off sensitive | ✅ 3.9.0 |
| 4.1e | A `<Step>` with one `<step>` (FEBio Studio's layout): its sections merged into the model-level ones; FESolidSolver2 `logSolve` (logarithmic residual transform) | ✅ 3.21.0 |
| 4.2 | `.feb` reader (2.5 / 4.0) | ✅ |
| 4.3 | Elements: hex8, tet4, tet10 | ✅ |
| 4.3b | Elements: penta6 (FE_PENTA6G6, three-field with uncoupled materials as in FEBio) | ✅ 3.20.0 |
| 4.4 | Materials: neo-Hookean, orthotropic elastic | ✅ |
| 4.4b | Uncoupled materials (Mooney-Rivlin; FEBio's four `pressure_model` volumetric energies) and the three-field (mean dilatation) solid domain with FEBio's default domain selection | ✅ 3.12.0 |
| 4.4c | `trans iso Mooney-Rivlin`, `trans iso Veronda-Westmann` (FEFiberExpLinearUC fiber); `<MeshData><ElementData type="fiber">` per-element fiber directions | ✅ 3.16.0 |
| 4.4d | `elastic damage`, `uncoupled elastic damage` (all FEBio CDFs and criteria); `fiber-pow-linear`, `fiber-pow-linear-uncoupled` | ✅ 3.19.0 |
| 4.4e | `Veronda-Westmann` (isotropic, FEVerondaWestmann) | ✅ 3.21.0 |
| 4.4f | Ogden (`Ogden`, uncoupled, and `Ogden unconstrained`; up to six terms, FEBio's Jacobi eigen-decomposition and equal-stretch tangent): co28, co29, co38, co39, co40, ma01, ma02 match FEBio's gold standards | ✅ 3.23.0 |
| 4.4g | Reactive viscoelasticity (`reactive viscoelastic`, `uncoupled reactive viscoelastic`; bond generations per point with commit/rollback, kinetics I and II, strain triggers, generation culling, elastic-damage base; exponential, exp-distortion, Fung, Park, power, Prony, Malkin and CSexp relaxations): 12 of 14 suite models match FEBio's gold standards, the other two are round-off sensitive | ✅ 3.24.0 |
| 4.5 | Materials: Holmes–Mow + fiber-exp-pow mixtures, local axes | ✅ |
| 4.5b | Material axes: `mat_axis` `vector` / `local` on orthotropic elastic and mixtures, `<ElementData type="mat_axis">`; `local`, `spherical` fiber generators | ✅ 3.17.0 |
| 4.5c | `uncoupled solid mixture`, `uncoupled fiber-exp-linear` | ✅ 3.18.0 |
| 4.6 | Rigid bodies, nonlinear springs, pressure loads | ✅ |
| 4.6c | `<Constraints>`: `rigid_wall` and `linear constraint` (penalty and augmented Lagrangian) | ✅ 3.13.0 |
| 4.6d | Rigid connectors (`rigid joint`, `rigid spring`), rigid bodies merged through shared nodes, rigid node sets | ✅ 3.14.0 |
| 4.6e | Revolute, prismatic and cylindrical rigid joints (prescribed or applied motion along the axis); FEBio's `full Newton` strategy | ✅ 3.15.0 |
| 4.6b | Prescribed rigid motion (4.0 `rigid_displacement`, `rigid_rotation`; 2.5 `<prescribed>`): FEBio's prescribed rigid equations, right-hand-side columns and absolute rotation from the prescribed rotation vector | ✅ 3.11.0 |
| 4.7 | Sliding-elastic contact | ✅ |
| 4.8 | `sliding2` contact | ✅ |
| 4.8b | Node-on-facet contact (`sliding_with_gaps`, used by 49F L1–L5 hybrid) | ✅ |
| 4.8c | Coulomb friction, node-on-facet (`fric_coeff`, `fric_penalty`; FEBio's stick tangent, `ktmult` = 0): matches FEBio's gold standards on test-suite co17, co18, co20 | ✅ |
| 4.8d | Coulomb friction for sliding-elastic (`fric_coeff`, `slip_tol`; FEBio's stick/slip return map, stick anchors, augmented traction multipliers and full slip tangent with knmult = 1): co45–co47 match FEBio's gold standards exactly; co44 (μ = 0.99) and co48 (round-off slip direction at first contact) are round-off sensitive, data within 2e-7 | ✅ 3.10.0 |
| 4.8e | Facet-on-facet sliding contact (`sliding-facet-on-facet`; FEBio's Gauss-point projection, augmented Lagrangian, two-pass pressure projection, auto penalty and higher-order stiffness): co01, co13, co35 match FEBio's gold standards | ✅ 3.22.0 |
| 4.9 | Log and `.xplt` output (FEBio Studio compatible; matches FEBio's files on 13 block models and 49F / 59F L4–L5) | ✅ |
| 4.10 | Python bindings (PyO3, NumPy arrays): `febio_rs.core`, in-process solves with the GIL released | ✅ |
| 4.11 | Gate: Finley models match C++ FEBio (all 16: same equations and iterations on every step, QoIs to ≤2.5e-8) | ✅ |
| 4.12 | Analytical verification, independent of FEBio (`rust/febio_core/tests/verification.rs`): patch tests (hex8, tet4, curved tet10; general finite F; nodes exact to 1e-10, reaction virial = P V₀ to 1e-9), neo-Hookean uniaxial tension under a follower pressure, Lamé thick cylinder (second-order mesh convergence), Hertz line contact (half-width within 1 %, peak pressure within 2.5 %), Coulomb sliding block (F_t/F_n = μ to 1e-5) | ✅ 3.10.1 |

## Phase 5 — Beyond the C++ baseline

| # | Item | Status |
|---|---|---|
| 5.1 | SIMD and batched element kernels (deterministic parallel element loops, fused stress–tangent, cached reference gradients, flat kernels ✅. Explicit SIMD across elements closed: on Finley 59F at 4 threads, element stress/tangent/residual kernels are about 8% of CPU, `exp`/`log` 0.3%, and the linear solver about 70%, so the gain is a few % at most while bit-identical libm results would need scalar fallbacks. Re-check on the 32-core profile in 5.5.) | ➖ |
| 5.2 | NUMA-aware memory and thread placement | ⬜ |
| 5.3 | Parallel load cases and parameter sweeps from Python | ✅ |
| 5.4 | Rust core becomes the default; C++ kept as reference only (`febio-rs` executable; `febio_rs.run` uses the core, falls back to `febio4`) | ✅ |
| 5.5 | Target check: ≥ 5× on up to 32 cores + L40, accuracy and determinism held | ⬜ |

## Phase 6 — Batch runs: readable files, disk and memory

Batch runs (parameter sweeps, load cases, many subjects) multiply every per-run cost. Measured on Finley 59F L4–L5 (24,415 nodes, 70,442 elements, 100 steps, Rust core, 4 threads):

| plot output | disk per run | peak RSS | wall |
|---|---:|---:|---:|
| none (text log only) | 0.23 MB | 560 MB | 66.8 s |
| `.xplt` (binary), every step | 233 MB | 567 MB | 64.9 s |
| ASCII VTK, every step | 1,204 MB (101 states) | 567 MB | 75.2 s |
| ASCII VTK, `plot_stride` 10 | 124 MB (11 states) | 564 MB | 75.5 s |

QoIs identical in all four (ROM 4.0433°, IDP −0.7536, facet force 0). Wall times on a shared 4-core machine (±10%). Memory does not depend on the output; it is the solver's.

| # | Item | Status |
|---|---|---|
| 6.1 | Inputs and reference logs as plain text in the repository (no binary archives; per-file SHA-256) | ✅ 3.0.1 |
| 6.2 | Human-readable results: ASCII VTK output from the core (`-plot-format vtk`, Python `plot_format="vtk"`; FEBio's VTK layout, checked against the C++ writer) | ✅ |
| 6.3 | Write only what is needed: `<plot_stride>` / `<output_stride>` honored by the core; `-plot-format none`; sweeps write no plot file by default (QoIs come from the solver in double precision) | ✅ |
| 6.4 | Per-run QoI record as text (CSV/JSON: ROM, IDP, facet force per converged step, solver counts, version, input SHA-256) so batch results are traceable without plot files, for both engines | ✅ 3.3.0: `<stem>.qoi.csv` from `febio-rs` (`-qoi`), `core.solve`/`run`/`sweep` (`record=`); febio4 runs via `febio_rs.write_qoi_record` (one row per plot state). 59F L45, 5 steps: core and febio4 records agree in iterations and reformations, ROM to 4e-13, IDP to 5e-10 (float32 plot) |
| 6.5 | Contact surface variables (pressure, gap, traction, force) in the VTK output (separate surface files) | ✅ 3.5.0: `<stem>.surface.N.vtk` + `.surface.vtk.series` (contact facets only, displacement, `surface_id`). 59F L1–L5 at t = 5 (16 surfaces, 3,392 facets): gap, pressure and traction equal the `.xplt` face data to float32 (≤ 3e-9); 0.37 MB per state vs 34 MB for the solid file |
| 6.6 | Smaller text plots: symmetric stress as 6 components, mesh written once per series, optional gzip (`.vtk.gz`, still text after `zcat`); target ≤ 2× `.xplt` | ✅ 3.6.0: stress as a 6-component field (xx yy zz xy yz xz; was a 9-component tensor), `-plot-format vtk.gz` / `plot_format="vtk.gz"` (gzip fast level), compression and writing on a background thread. 59F L4–L5, 100 steps, 4 threads (disk, wall): none 1 MB, 62.3 s; xplt 223 MB, 62.9 s; vtk 909 MB, 67.9 s; vtk.gz 351 MB (1.6× xplt), 67.7 s; QoIs identical in all four (ROM 4.043286182°, IDP −0.7536449994). Mesh written once is dropped: ParaView's legacy VTK series needs the mesh in every file |
| 6.7 | Peak memory breakdown (factor fill, matrix, element/material caches, contact) on 59F L4–L5 and L1–L5, then cut the largest term; target −30% RSS at equal results | ◐ 3.3.1: breakdown from `StaticSolver::memory()` (Python `r.memory`). 59F L4–L5, 2 steps, 1 thread: LDLᵀ factor 233 MB (57% of peak), element position cache 41, element data 25, solver matrix copy 20, symbolic 24.5, quasi-Newton 15, pattern 10.5, freed setup heap ~55. Cut: freed heap returned after analysis (`malloc_trim`), symmetric position cache packed (41→23 MB), u32 symbolic scatter map (24.5→14.6 MB), values moved into the solver instead of copied. Peak RSS, 100 steps, 4 threads: L4–L5 540→474 MB (−12%), L1–L5 4,048→3,846 MB (−5%); QoI records identical at every step, wall time within noise. The rest is the factor (≈15% explicit zeros from supernode amalgamation and diagonal-block upper triangles); cutting it changes round-off, so −30% at bit-identical results is not reachable this way |
| 6.8 | Batch memory planning: report peak RSS per run in `summary()`; `sweep` chooses `jobs` from free memory as well as cores | ✅ 3.4.0: `peak_rss_mb` (febio4 child via `wait4`; core: process peak, plus `solver_mb` and `rss_growth_mb`); `sweep(jobs=None)` runs case 0 alone, then `min(cores // threads, 0.8 × MemAvailable / per-run peak)`. 59F L4–L5 estimate 450 MB vs 454 MB measured standalone |
| 6.9 | Parse a model once per sweep (shared read-only model, per-case parameter edits in memory). Closed: per-case setup (XML edit in Python + Rust parse) is 0.28 s on 59F L4–L5 (0.4% of a 63 s run) and 0.91 s on L1–L5 (0.14% of 641 s); the parsed model is ~5 MB of a ~450 MB run, so sharing it saves neither time nor memory worth the API | ➖ |

## Phase 7 — Licences and provenance

Goal: the standalone Rust release (`febio-rs` and the Python module) allows commercial use and can be traced to exact dependency versions. Details are in [Licence.md](Licence.md).

Scope: the commercial-use requirement applies to the Rust engine and everything compiled into it. The C++ host (`febio4`, forked from upstream FEBio), MKL and the Finley models are a reference and a benchmark only: they are never shipped, and the end state is a release that does not depend on them. They still have to be lawful to host in a public repository.

Rule: new numerical code goes into the Rust core, never into the C++ host. This covers eigen-decompositions, special functions and materials that need them, such as Ogden or viscoelastic relaxation. The C++ host stays an independent reference: it is changed only for licence or build reasons. If it shared kernels with the Rust core, a bug in a shared kernel would show up in both, and the regression would not catch it.

| # | Item | Status |
|---|---|---|
| 7.1 | Pin every dependency exactly (Rust `=x.y.z` and `--locked`, toolchain, GitHub Actions by SHA, CI Python packages). `Licence.md` lists licence, commercial-use status and use; `ci/licenses.py --check` in CI; `THIRD_PARTY_LICENSES.txt` in release archives | ✅ 3.5.1: 98 crates, all permissive |
| 7.2 | Remove Numerical Recipes code from the C++ host (its licence forbids redistribution) | ✅ 3.5.2: clean-room LU, Jacobi eigen and SVD (`FECore/dense_la.h`), DLMF incomplete gamma, Abramowitz & Stegun Bessel; unused optimizers deleted |
| 7.3 | Only if the repository itself is ever distributed commercially: Finley models (CC BY-NC 3.0) out of the public tree: move them to a private models repository; add a fetch script that verifies SHA-256 (from SimTK or the private repository); CI checks them out with a read-only token. README, citation and checksums stay public | ⬜ deferred |
| 7.4 | Our own MIT spine models for public CI and tests (generated FSUs, e.g. an L4–L5 surrogate with disc, facets and ligaments), so the gate does not depend on non-commercial data | ⬜ |
| 7.5 | Purge the Finley files from git history and tag source archives (`git filter-repo`, force-push of `main` and the tags, GitHub cache purge). Only if a commercial distribution of this repository needs it: it breaks existing clones and PR references | ⬜ deferred |
| 7.6 | Keep the licence table current: every dependency change goes through `ci/licenses.py`; review the non-Rust components (C++ libraries, Intel runtime, Actions) at each toolchain or MKL bump | ✅ ongoing (CI check) |
