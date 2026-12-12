# Open items: Rust solver and FEBio performance work

Technical backlog behind [`ROADMAP.md`](ROADMAP.md). The roadmap sets the order, one item per pull request.

Status as of 2026-12-12 (`main`, 2.0.3). Background and results: `rust/README.md`, `rust/BENCHMARKS.md`.

## Validation / models

| # | Item | Why it matters | Next step |
|---|---|---|---|
| V1 | ~~Run the published FEBio lumbar spine models~~ **Done** | Finley et al. 2018 L4–L5 and L1–L5 models are benchmarked (`rust/BENCHMARKS.md`). 59F L1–L5's `qnmethod 2` is mapped to BFGS (assumption, documented). | Compare range of motion with the paper's reported values. |
| V2 | **Literature comparison at the right level** | The ROM corridor used (Niosi et al. 2006) is for L3–L4 and the surrogate is uncalibrated. Its ROM lies within about 1.3 SD (flexion within 1 SD). | Use L4–L5 in-vitro data at ±7.5 N·m (e.g. Heuer et al. 2007, from tables) once the published model is in. |
| V3 | **Saddle-point / indefinite systems** (partly done) | The symmetric LDLᵀ uses static pivot perturbation without Bunch–Kaufman pivoting. Since 2.0.3 the CI regression set includes a Lagrange-multiplier tied interface (`hex8_tied_lagmult`, zero-diagonal saddle point; Rust = PARDISO to 2e-13, same iterations) and u–p three-field elements (`hex8_newton_mr`, `hex8_prestrain_uncoupled`). Not yet covered: Lagrange-multiplier sliding contact (FEBio's sliding interfaces offer only penalty and augmented Lagrangian) and rigid joints with `laugon` = LAGMULT. | Add a rigid-joint model with Lagrange multipliers; add intra-supernode 2×2 pivoting if one fails. |
| V4 | **Solid-mechanics coverage** (partly done) | Since 1.0.0 the fork keeps solids, rigid bodies, contact, springs and biphasic; fluid, FSI, RVE and optimization are removed. Since 2.0.3 the regression set also covers follower pressure (hex8, hex20), prestrain (coupled and uncoupled) and quad4 shells. Beams (`linear-beam`) need FEBio's CG solid solver (rotational dofs) and are not covered. | Add a beam model run with the CG solid solver. |
| V5 | **FEBio's official test suite** | Upstream's `TestSuite/` is a separate repository, not in this fork. | Obtain the test suite and run it with `linear_solver type="rust"` as default. |

## Performance

| # | Item | Notes |
|---|---|---|
| P1 | **Scaling beyond 4 cores** | All benchmarks ran on a 4-core VM. The top of the elimination tree relies on parallel dense kernels, so check 8, 16 and 32 cores (and NUMA). |
| P2 | ~~Triangular-solve speed at 4 threads~~ **Done (ROADMAP 3.7, 3.12)** | Parallel, deterministic elimination-tree solves for LDLᵀ and LU. |
| P3 | ~~PARDISO wrapper re-analyzes on every Factor()~~ **Done (PR #5)** | Reordering and symbolic factorization run once per sparsity pattern: −23 to −25% on Newton runs without contact. |
| P4 | ~~Non-solver time~~ **Done** | Fiber-direction memo (0.4.1), colored parallel assembly (ROADMAP 3.10, 3.11), P6–P8 below. Remaining non-solver time is in the Rust core (ROADMAP 5.1). |
| P11 | ~~Run-to-run determinism~~ **Done** | Deterministic mode is on by default: FEBio's OpenMP loops run on one thread; the Rust solver is bitwise reproducible and independent of thread count; PARDISO runs in MKL CNR mode. Enforced by the CI determinism gate. |
| P12 | **Deterministic mode cost** (partly done) | Solid, three-field and biphasic domains run on all threads: material updates in parallel, element matrices and vectors with colored assembly (`FECoreThreads::ComputeAndAssembleColored`, bitwise identical for any thread count). Contact projection (`sliding2`, `sliding-elastic`, 1.1.6), surface-load vectors (colored, 1.1.7) and the per-node solver loops (kinematics, nodal loads, poro update, 1.1.7) also run on all threads. Still serial in deterministic mode: other domains (shells, beams), contact force and stiffness assembly, surface-load stiffness, springs and rigid-body coupling. On the Finley 59F L1–L5 run each of these costs under 0.2%. Convert them the same way. |
| P13 | ~~Ordered assembly is serial~~ **Done (1.1.4)** | Replaced by graph-colored assembly (ROADMAP 3.11): blocks of 16 consecutive elements, colored so that blocks of one color share no node or rigid body, run in parallel; a block waits only for the earlier-colored blocks it touches. On the first 20 steps of Finley 59F L1–L5, stiffness evaluation is now equal to native FEBio (8.4 s vs 7.9–8.7 s). The residual is still about 1.3× native (11.0 s vs 7.7–8.5 s), mostly the color-order loss of memory locality (+10% on one thread) and the waits between colors. Closed in 2.0.1: residual evaluation is 6.6% of wall on Finley 49F (14.6 s of 221 s), so the remaining gap is about 1.5% of the run; superseded by the Rust core. |
| P5 | **Unsymmetric fallback path** | The partial-pivoting fallback (faer LU) is slower than PARDISO. It never triggered in the tests, but it would on badly scaled systems. |
| P6 | ~~Static matrix profile rebuilt every time step~~ **Done (1.1.8)** | `FEGlobalMatrix::Create` now keeps the static (element) profile while `FEModel::StaticProfileKey()` is unchanged. The key is a hash of element connectivity and activity, nodal equation numbers, rigid-body attachment, node flags and rigid-body equations. Erosion, mesh adaptors or a changed equation numbering change the key and force a rebuild; with linear constraints it always rebuilds. Finley 59F L1–L5, 6 steps: reformation 4.1 s → 1.8 s, output identical. |
| P7 | ~~Restart snapshot each time step~~ **Closed (2.0.1)** | Re-measured on Finley 49F at 4 threads: 5.0 s of 221 s (2.2% of wall, 0.34% of CPU); the `DumpMemStream` buffer is already reused. Not worth a bulk snapshot now that the Rust core is the default engine (ROADMAP 3.1). Earlier note: With `max_retries > 0`, `FEAnalysis::Solve` serializes the whole model into a `DumpMemStream` before every time step (`fem.Serialize(dmp)`). Measured in 1.2.1 on Finley 59F L1–L5: 0.15 s and 187 MB per step, about 15 s of the 884 s run (1.7%; earlier estimates of 8–10% predate the other speed-ups). It is dominated by per-material-point virtual `Serialize` calls. Options: a bulk (POD) snapshot of material-point arrays, or snapshotting only state that the step can modify. |
| P8 | ~~`dynamic_cast` in material-point access~~ **Closed (2.0.1)** | Re-measured on Finley 49F: 0.64% of CPU (ROADMAP 3.3). Earlier note: `FEMaterialPoint::ExtractData<T>()` walks the data chain with `dynamic_cast`. It is still a few % in `ElementInternalForce` and mixtures. A per-class type tag (enum or static id) would make it a pointer compare. |
| P9 | **Line searches** | In the spine runs, line searches (`FELineSearch::UpdateModel`) re-evaluate all material points and are a large share of the model-update time. This is algorithmic: changing `lstol` changes the iteration path, so it is a modeling choice, not a free speed-up. |
| P10 | ~~Rust vs. PARDISO at 4 threads (non-contact models)~~ **Done (ROADMAP 3.8, 3.12)** | Top-of-tree parallel factorization and parallel solves. On the full Finley 59F L1–L5 run, Rust linear-solver time is below PARDISO's (644 s vs 700 s). Scaling past 4 cores: P1. |

## Engineering / CI

| # | Item | Notes |
|---|---|---|
| E1 | ~~Upstream FEBio workflows stay pending in this fork~~ **Done** | Removed in favor of the Linux-only `Rust solver CI` and `PR policy` workflows. | — |
| E2 | ~~MKL CMake integration~~ **Done (2.0.4)** | `findLib` falls back to shared libraries (`lib<name>.so`, `.dylib` and versioned `.so.N`) when no static library is found, so MKL from PyPI links directly. `ci/rust/setup-mkl.sh` no longer creates `.a` symlinks. |
| E3 | **Static linking of the Rust crate** | faer's x86 gemm crashes when its static archive is embedded in `libnumcore.so`, so the crate is a `cdylib`. Revisit with newer faer and file upstream. |
| E4 | **Portability** | The crate builds with `-C target-cpu=native`. Release binaries need a portable target (or runtime dispatch). Windows/macOS builds of the Rust path are untested. |
| E5 | **Default solver** | `rust` is opt-in (`<linear_solver type="rust"/>`). Making it the default needs V3–V5 first. |
