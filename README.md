<div align="center">

# FEBio-Rust

**Fast, reproducible nonlinear finite elements for spine biomechanics.**

[![Rust solver CI](https://github.com/siril-teja/FEBio-Rust/actions/workflows/rust-solver-ci.yml/badge.svg)](https://github.com/siril-teja/FEBio-Rust/actions/workflows/rust-solver-ci.yml)
[![PR policy](https://github.com/siril-teja/FEBio-Rust/actions/workflows/pr-policy.yml/badge.svg)](https://github.com/siril-teja/FEBio-Rust/actions/workflows/pr-policy.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

[Roadmap](ROADMAP.md) · [Benchmarks](rust/BENCHMARKS.md) · [Changelog](CHANGELOG.md) · [Open items](OPEN_ITEMS.md)

</div>

FEBio-Rust is a solid-mechanics fork of [FEBio](https://github.com/febiosoftware/FEBio). It reads the same input files and gives the same answers, with a parallel linear solver written in Rust. The goal is the fastest open-source solver for spine models on bare-metal multicore machines; see the [roadmap](ROADMAP.md).

## Highlights

| | |
|---|---|
| **Rust sparse solver** | Supernodal LDLᵀ and LU, multithreaded. It reuses its analysis whenever the sparsity pattern is unchanged. |
| **Same answers** | Same iteration counts as MKL PARDISO. Displacements agree to about 1e-12. On spine models, range of motion, intradiscal pressure and facet contact forces are identical. |
| **Reproducible** | Byte-identical output on every run (default). With the Rust solver, also for any thread count. |
| **Gated** | Every change is a pull request; CI checks accuracy, reproducibility and versioning. |

## Installation

Every merge into `main` is a numbered release (`VERSION`, [CHANGELOG](CHANGELOG.md)). From 3.2.0 on, each release is published on [GitHub Releases](https://github.com/siril-teja/FEBio-Rust/releases) as tag `vX.Y.Z`, with prebuilt `febio-rs` binaries (Linux x86-64 and arm64, macOS arm64), the source archive and SHA-256 checksums.

### Installer (recommended)

```sh
# latest release: febio-rs into ~/.local/bin
curl -fsSL https://raw.githubusercontent.com/siril-teja/FEBio-Rust/main/install.sh | bash

# a specific version, plus the Python package with the in-process core
curl -fsSL https://raw.githubusercontent.com/siril-teja/FEBio-Rust/main/install.sh | bash -s -- 3.2.0 --python

febio-rs -version
```

| option | effect |
|---|---|
| `VERSION` | a release such as `3.2.0` or later (default: latest) |
| `--prefix DIR` | install into `DIR/bin` and `DIR/share/febio-rust/VERSION` (default `~/.local`) |
| `--from-source` | build with `cargo` from the tagged source instead of downloading the binary |
| `--python` | also build the Python core extension and put `febio_rs` on the user's Python path |

Requirements: `curl`, `tar`. `--from-source` and `--python` need Rust ([rustup.rs](https://rustup.rs)); `--python` also needs Python ≥ 3.9 with NumPy. Downloads are verified against the release's `SHA256SUMS`.

### From a clone

```sh
git clone --branch v3.2.0 https://github.com/siril-teja/FEBio-Rust.git   # or omit --branch for main
cd FEBio-Rust
(cd rust/febio_core && cargo build --release --bin febio-rs)             # rust/febio_core/target/release/febio-rs
python3 -m pip install numpy && (cd python && python3 -m febio_rs build-core)   # optional: Python core
export PYTHONPATH=$PWD/python
```

Check the build: `cd rust/febio_core && cargo test --release` (unit tests and small models) and `python3 -m unittest discover -s python/tests`. The C++ FEBio reference (`febio4`) is optional; see [FEBio (C++ reference)](#febio-c-reference) below and [BUILD.md](BUILD.md).

## Quick start

### Rust FE core (default engine)

The Rust core (`rust/febio_core`) solves static solid-mechanics models in-process:
- hex8, tet4 and tet10 elements;
- neo-Hookean, orthotropic, Holmes–Mow and fiber mixtures;
- rigid bodies, springs and pressure loads;
- sliding-elastic, sliding2 and node-on-facet contact.

It reads the same `.feb` files and writes FEBio's log and plot files. It needs only Rust; no C++ build or MKL.

```sh
cd rust/febio_core && cargo build --release --bin febio-rs
./target/release/febio-rs -i model.feb -threads 8     # model.log + model.xplt (FEBio Studio)
./target/release/febio-rs -i model.feb -plot-format vtk   # ASCII model.N.vtk + model.vtk.series (ParaView);
                                                          # contact surfaces in model.surface.N.vtk
./target/release/febio-rs -i model.feb -plot-format vtk.gz  # the same, gzipped (~2.6x smaller); gunzip for ParaView
./target/release/febio-rs -i model.feb -plot-format none  # text log only (batch runs)
./target/release/febio-rs -i model.feb -qoi none          # no QoI record (default: model.qoi.csv)
```

All inputs, logs and (with `-plot-format vtk`, or `vtk.gz` after `gunzip`) results are plain text. Stress is written as 6 components (xx yy zz xy yz xz). `.xplt` is FEBio's binary plot format, kept for FEBio Studio; `<plot_stride>` / `<plot_level>` in the model limit how many states are written. Every run also writes `model.qoi.csv`: ROM, IDP and facet force after each converged step, with the iteration counts, the release, the input's SHA-256, equations and threads as `#` header lines, so batch results stay traceable without plot files. Rows do not depend on the thread count. See [ROADMAP Phase 6](ROADMAP.md) for disk and memory figures.

From Python, `febio_rs.run` uses the core by default. It falls back to `febio4` when a model needs a feature the core lacks (the core refuses such models rather than ignoring the feature):

```python
from febio_rs import core; core.build()   # once (needs cargo, NumPy)
import febio_rs as fr                     # PYTHONPATH=python
r = fr.run("model.feb", threads=4, check=True)
r.u, r.qoi()                              # NumPy displacements; range of motion, IDP, facet forces
```

### FEBio (C++ reference)

Requires CMake ≥ 3.16, a C++17 compiler and Rust (`cargo`). MKL is optional; it adds the PARDISO solver.

```sh
git clone https://github.com/siril-teja/FEBio-Rust.git && cd FEBio-Rust
cmake . -B build -DCMAKE_BUILD_TYPE=Release -DUSE_RUST_SOLVER=ON
cmake --build build -j
./build/bin/febio4 -i model.feb
```

Select the Rust solver in a model:

```xml
<solver type="solid">
  <linear_solver type="rust"/>
</solver>
```

Or use it for every model, via the config file passed with `-cnf`: `<default_linear_solver type="rust"/>`.

The build is portable (generic x86-64; the dense kernels pick AVX2/AVX-512 at run time). `-DRUST_TARGET_CPU=native` tunes the Rust solver for the build machine.

Solver options: `nthreads`, `ordering` (0 = METIS, 1 = AMD), `refine`, `pivot_eps`, `print_level`. For an MKL build, see [BUILD.md](BUILD.md) and `ci/rust/setup-mkl.sh`.

From Python, `engine="febio"` runs the C++ reference (see [python/README.md](python/README.md)):

```python
import febio_rs as fr            # PYTHONPATH=python
r = fr.run("model.feb", solver="rust", threads=4, check=True, engine="febio")
r.summary(); r.qoi()             # iterations and timings; range of motion, IDP, facet forces
```

## Reproducibility

| Mode | Switch | Output |
|---|---|---|
| deterministic (default) | — | byte-identical on every run |
| non-deterministic | `-nondeterministic` or `FEBIO_DETERMINISTIC=0` | as upstream FEBio; last-bit differences between runs |

How the deterministic mode works:
- **Element loops:** elements are colored so that elements of one color share no node or rigid body. Each color is computed and assembled in parallel, the colors in a fixed order, so every global entry is summed in the same order for any thread count.
- **Rust solver:** its arithmetic does not depend on thread scheduling.
- **PARDISO:** runs in MKL's reproducible (CNR) mode.

## Scope

**Kept:** FECore, FEBioMech (solids, rigid bodies, contact, springs), FEBioMix (biphasic only, and the `sliding2` contact used by published spine models), FEBioXML, FEBioPlot, NumCore, FEBioLib, `febio4`.

**Removed:**
- 1.0.0: fluid/FSI, multiscale (RVE), optimization, image analysis and material diagnostics.
- 3.0.0: adaptive meshing (FEAMR: mesh refinement, erosion, MMG remeshing, `<MeshAdaptor>`); solute, triphasic and multiphasic mixtures and chemical reactions (the `solute` and `multiphasic` modules); the upstream release infrastructure (Docker, AWS/Packer images).

Use upstream FEBio for those.

## Repository

| Path | Contents |
|---|---|
| `rust/febio_rs_solver/` | Rust solver crate (C ABI, tests) |
| `rust/febio_core/` | Rust FE core, the default engine: `.feb` reader, solid elements, materials, springs, pressure loads, rigid bodies, sliding-elastic, sliding2 and node-on-facet contact; static solver that solves the Finley spine models; FEBio `.xplt` plot and log output; the `febio-rs` executable |
| `rust/febio_py/` | Python bindings (PyO3) of the Rust FE core: `febio_rs.core` |
| `NumCore/RustSolver.*` | FEBio wrapper for the Rust solver |
| `python/febio_rs/` | Python driver: run `febio4` or the in-process Rust core, read log and plot files, spine QoIs ([python/README.md](python/README.md)) |
| `rust/bench/` | benchmark models, regression and benchmark scripts |
| `models/` | published spine models (Finley et al. 2018) used for benchmarks |
| everything else | FEBio (upstream) |

## Contributing

- **One change per pull request** into `main`, squash-merged.
- **Titles and commits:** [Conventional Commits](https://www.conventionalcommits.org/en/v1.0.0/).
- **Version bump:** bump `VERSION` (`feat` → minor, `!` → major, otherwise patch) and add a `CHANGELOG.md` entry.
- **Release:** merging into `main` publishes the version automatically: tag `vX.Y.Z`, a GitHub Release with the changelog section, `febio-rs` binaries and checksums (`.github/workflows/release.yml`).
- **CI must pass:**
  - the Rust crate checks;
  - the FEBio build;
  - the PARDISO-vs-Rust regression: iterations equal, displacements within 1e-9, and spine quantities of interest within tolerance (range of motion, intradiscal pressure, facet contact force);
  - the spine smoke test: the first 12 steps of the published Finley 59F L4–L5 model, PARDISO vs Rust;
  - the determinism gate;
  - the PR policy.

## Credits and license

FEBio is developed at the University of Utah and Columbia University ([febio.org](https://febio.org)). Please cite: Maas SA, Ellis BJ, Ateshian GA, Weiss JA. *FEBio: finite elements for biomechanics.* J Biomech Eng 134(1), 2012. [doi:10.1115/1.4005694](https://dx.doi.org/10.1115%2F1.4005694).

MIT license ([LICENSE](LICENSE)). Dependency licences, their commercial-use status and the version pins are tracked in [Licence.md](Licence.md). The Rust solver builds on [faer](https://codeberg.org/sarah-quinones/faer), [rayon](https://github.com/rayon-rs/rayon) and METIS.
