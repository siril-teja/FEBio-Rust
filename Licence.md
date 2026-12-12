# Licences

Licences, permissions and uses of this repository and of everything it builds on. **Scope:** commercial use is required of the standalone Rust release (`febio-rs`, the Python module) and of everything compiled into it. The C++ host (`febio4`), MKL and the Finley models are a reference and a benchmark only: never shipped, and only required to be lawful to host in this public repository. The goal: everything that ships, or that a commercial user needs, permits commercial use. Every dependency is pinned to an exact version so that builds can be traced.

The Rust crate table at the end is generated. `python3 ci/licenses.py` regenerates it, and CI (`--check`) fails in three cases:
- the table is stale;
- a direct dependency is not pinned with `=x.y.z`;
- a crate's licence is not on the commercial-use allow list.

## Summary

| part | licence | commercial use | status |
|---|---|---|---|
| This repository (C++ host, Rust engine, Python package, scripts) | MIT ([LICENSE](LICENSE)) | yes | ok |
| Rust crates compiled into `febio-rs` and the Python module | MIT / Apache-2.0 / BSD / Zlib / Unicode-3.0 (table below) | yes | ok, checked in CI |
| Finley lumbar models (`models/finley2018`) | CC BY-NC 3.0 | **no** | kept for non-commercial benchmarking only; never in releases |
| Numerical Recipes routines formerly in the C++ host (`FECore`) | — | — | removed in 3.5.2 (clean-room replacements) |
| pardiso-project solver (optional C++ build, off by default) | proprietary, paid licence for commercial use | **no, unless licensed** | **flagged** (not used) |
| Intel MKL (C++ reference build in CI only, not shipped) | Intel Simplified Software License | yes | ok |

## Flagged: not permitted for commercial use

| item | where it is used | licence terms | replacement | status |
|---|---|---|---|---|
| Finley et al. 2018 lumbar spine models (`models/finley2018`, 176 MB, from SimTK `febiolumbar`) | validation models in tests and CI: `rust/febio_core/tests/read.rs`, `rust/bench/finley/*`, `rust-solver-ci.yml`; benchmarks | CC BY-NC 3.0: attribution required; use, adaptation and redistribution allowed for non-commercial purposes only. Hosting them, with attribution, in this public non-commercial repository complies; a commercial distribution of the repository must leave them out (ROADMAP 7.3–7.5) | No equivalent openly licensed set of spine models is known. Options: (a) stop redistributing them and download them from SimTK at test time, by checksum, for non-commercial validation only; CI and the tests would use our own MIT spine models (e.g. a generated L4–L5 FSU); (b) keep them, labelled non-commercial and excluded from any commercial distribution. The engine and the generated models stay MIT in both cases. | (b): kept for benchmarking and validation only; release archives never contain them |
| pardiso-project (Panua) solver: `USE_PDL` in `FindDependencies.cmake` | optional C++ build, off by default; no CI job or release uses it | free for academic use only; commercial use needs a paid licence from Panua | MKL PARDISO (the CI reference) or the Rust solver (the default) | not built; keep off |

## Resolved

| item | was | now |
|---|---|---|
| Numerical Recipes code in the C++ host, which upstream FEBio also ships. Its licence does not allow redistribution without a licence from the publisher. Found by name and by its idioms (`ROTATE`/`tresh` Jacobi, `TINY` LU, `pythag` SVD, `ITMAX`/`FPMIN` gamma) | `FECore/colsol.cpp` and `FECore/LUSolver.cpp`: `ludcmp`/`lubksb` LU; `FECore/svd.cpp`: `svdcmp`/`svbksb`/`pythag` SVD; `FECore/mat3d.cpp` (`mat3ds::eigen`, `mat3fs::eigen`), `FECore/matrix.cpp` (`matrix::eigen_vectors`) and `FEBioMech/FEWrinkleOgdenMaterial.cpp` (`eigen2d`): `jacobi`; `FECore/gamma.cpp`: `gammln`, `gser`, `gcf`; `FECore/besselIK.cpp`: `bessi0/i1/k0/k1`; `FECore/tools.cpp`: `powell`, `linmin`, `brent`, `mnbrak`, `golden`, `zbrent`, `zbrac` (unused) | 3.5.2: new `FECore/dense_la.h` (LU with partial pivoting, cyclic Jacobi eigen-solver, one-sided Jacobi SVD, written from Golub & Van Loan); incomplete gamma from DLMF 8.7.1 and 8.9.2 (series and Lentz continued fraction), `std::lgamma`/`std::tgamma`; Bessel functions from the public-domain Abramowitz & Stegun 9.8.1–9.8.8 polynomials; the unused optimizers deleted. Against mpmath: incomplete gamma error 1e-7 → 2e-14, Bessel values unchanged (≤ 1 ulp) |

## Components

| component | version (pinned) | licence | permits commercial use | how it is used | shipped in releases |
|---|---|---|---|---|---|
| FEBio-Rust (this repository) | `VERSION` | MIT | yes | everything | yes |
| Upstream FEBio C++ sources (`FECore`, `FEBioMech`, …), University of Utah and Columbia University | fork base | MIT; the source headers refer to a `Copyright-FEBio.txt` that is not in the repository, and [LICENSE](LICENSE) holds the same notice | yes (the Numerical Recipes routines upstream ships were replaced, see below) | C++ reference host (`febio4`) | no |
| METIS 5 and GKlib, vendored by the `metis-sys` crate | metis-sys =0.3.2 | Apache-2.0 | yes | fill-reducing ordering in the Rust solver | yes (compiled in) |
| Rust toolchain (rustc, cargo, std) | 1.97.0 (`rust-toolchain.toml`) | MIT OR Apache-2.0 | yes | compiler; `std` is linked into the binaries | std only |
| NumPy | 2.5.3 in CI | BSD-3-Clause AND 0BSD AND MIT AND Zlib AND CC0-1.0 | yes | runtime dependency of the Python package | no (installed by the user) |
| Intel MKL: `mkl-devel`, `mkl`, `mkl-include` | 2024.2.2 (`ci/rust/setup-mkl.sh`) | Intel Simplified Software License | yes (redistribution allowed, with conditions) | PARDISO reference solver for the CI regression of the C++ host | no |
| Intel oneTBB (`tbb`), `tcmlib` | 2021.13.1, 1.6.0 | Intel Simplified Software License | yes | MKL runtime dependencies (CI only) | no |
| Intel OpenMP (`intel-openmp`), `intel-cmplr-lib-ur` | 2026.2.1 | Intel End User License Agreement for Developer Tools (proprietary; redistributables allowed) | yes | MKL threading runtime (CI only) | no |
| Unified Memory Framework (`umf`) | 1.2.0 | Apache-2.0 WITH LLVM-exception | yes | MKL runtime dependency (CI only) | no |
| zlib | system library | Zlib | yes | optional `.xplt` compression in the C++ host | no |
| OpenMP runtime (`libgomp`) | system compiler | GPL-3.0 with GCC Runtime Library Exception | yes (the exception allows linking into any program) | C++ host threading | no |
| HYPRE, SuperLU_MT | not built (optional C++ solvers) | HYPRE: Apache-2.0 OR MIT; SuperLU_MT: BSD-3-Clause style | yes | not used by CI or releases | no |
| GitHub Actions: `actions/checkout` v4.4.0, `cache` v4.3.0, `upload-artifact` v4.6.2, `download-artifact` v4.3.0, `setup-python` v5.6.0 | pinned to commit SHAs in `.github/workflows` | MIT | yes | CI and releases | no |
| Test model `rust/febio_core/tests/data/blocks_contact.feb` and the other generated models | — | MIT (generated by this repository's scripts) | yes | tests | no |

The Python package (`python/febio_rs`) uses only the standard library and NumPy.

## Policy

- **Allowed licences** (`ALLOWED` in `ci/licenses.py`): MIT, Apache-2.0 (also WITH LLVM-exception), BSD-2-Clause, BSD-3-Clause, Zlib, Unlicense, 0BSD, ISC, BSL-1.0, CC0-1.0, Unicode-3.0. An `OR` expression passes if any branch passes; for example, `MIT OR Apache-2.0 OR LGPL-2.1-or-later` passes, used under MIT.
- **Not allowed** without an explicit decision recorded here:
  - copyleft licences (GPL, LGPL and AGPL used without a permissive alternative);
  - non-commercial licences (CC BY-NC and similar);
  - academic-only or proprietary licences that require a paid licence.
- **Pinning**:
  - Rust: direct dependencies use `=x.y.z`; the transitive dependencies are fixed by the committed `Cargo.lock` files, and builds use `--locked` where the lock must not move.
  - Rust toolchain: `rust-toolchain.toml`.
  - GitHub Actions: commit SHAs, with the tag in a comment.
  - CI Python packages: `==`.
  - A version bump is a deliberate change: update the pin, refresh the lock, run `python3 ci/licenses.py`, and note it in CHANGELOG.
- **Release archives** include `THIRD_PARTY_LICENSES.txt`: the licence texts of every crate compiled into `febio-rs`, generated by `ci/licenses.py --notices`. MIT, Apache-2.0 and BSD require these notices to ship with the binaries.

## Rust crates

Generated by `python3 ci/licenses.py` from `cargo metadata --locked` of `rust/febio_rs_solver` (solver), `rust/febio_core` (core, the `febio-rs` binary) and `rust/febio_py` (py, the Python module), resolved for x86-64 and arm64 Linux and macOS. The "use" column:
- **compiled in**: compiled into a binary or the Python module (procedural macros are counted here too, conservatively);
- **build only**: build scripts and procedural macros;
- **tests only**: dev-dependencies.

<!-- crates:begin -->
| crate | version | licence | commercial use | used by | use |
|---|---|---|---|---|---|
| [adler2](https://github.com/oyvindln/adler2) | 2.0.1 | 0BSD OR MIT OR Apache-2.0 | yes | core, py | compiled in |
| [atomic-wait](https://github.com/m-ou-se/atomic-wait) | 1.1.0 | BSD-2-Clause | yes | solver, core, py | compiled in |
| [autocfg](https://github.com/cuviper/autocfg) | 1.5.1 | Apache-2.0 OR MIT | yes | solver, core, py | build only |
| [bitflags](https://github.com/bitflags/bitflags) | 2.13.2 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [bytemuck](https://github.com/Lokathor/bytemuck) | 1.25.2 | Zlib OR Apache-2.0 OR MIT | yes | solver, core, py | compiled in |
| [bytemuck_derive](https://github.com/Lokathor/bytemuck) | 1.12.1 | Zlib OR Apache-2.0 OR MIT | yes | solver, core, py | compiled in |
| [byteorder](https://github.com/BurntSushi/byteorder) | 1.5.0 | Unlicense OR MIT | yes | solver, core | compiled in |
| [byteorder](https://github.com/BurntSushi/byteorder) | 1.5.1 | Unlicense OR MIT | yes | py | compiled in |
| [cc](https://github.com/rust-lang/cc-rs) | 1.11.3 | MIT OR Apache-2.0 | yes | solver | build only |
| [cc](https://github.com/rust-lang/cc-rs) | 1.12.0 | MIT OR Apache-2.0 | yes | core | build only |
| [cc](https://github.com/rust-lang/cc-rs) | 1.14.0 | MIT OR Apache-2.0 | yes | py | build only |
| [cfg-if](https://github.com/rust-lang/cfg-if) | 1.0.5 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [crc32fast](https://github.com/srijs/rust-crc32fast) | 1.5.6 | MIT OR Apache-2.0 | yes | core, py | compiled in |
| [crossbeam](https://github.com/crossbeam-rs/crossbeam) | 0.8.5 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [crossbeam-channel](https://github.com/crossbeam-rs/crossbeam) | 0.5.17 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [crossbeam-deque](https://github.com/crossbeam-rs/crossbeam) | 0.8.8 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [crossbeam-epoch](https://github.com/crossbeam-rs/crossbeam) | 0.9.21 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [crossbeam-queue](https://github.com/crossbeam-rs/crossbeam) | 0.3.14 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [crossbeam-utils](https://github.com/crossbeam-rs/crossbeam) | 0.8.23 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [defer](https://github.com/andrewhickman/defer/) | 0.2.1 | MIT/Apache-2.0 | yes | solver, core, py | build only |
| [dyn-stack](https://codeberg.org/sarah-quinones/dyn-stack) | 0.13.2 | MIT | yes | solver, core, py | compiled in |
| [dyn-stack-macros](https://github.com/kitegi/dynstack/) | 0.1.3 | MIT | yes | solver, core, py | compiled in |
| [either](https://github.com/rayon-rs/either) | 1.19.0 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [enum-as-inner](https://github.com/bluejekyll/enum-as-inner) | 0.6.1 | MIT/Apache-2.0 | yes | solver, core, py | compiled in |
| [equator](https://github.com/sarah-ek/equator/) | 0.2.2 | MIT | yes | solver, core, py | compiled in |
| [equator](https://github.com/sarah-ek/equator/) | 0.4.2 | MIT | yes | solver, core, py | compiled in |
| [equator](https://github.com/sarah-ek/equator/) | 0.6.0 | MIT | yes | solver, core, py | compiled in |
| [equator-macro](https://github.com/sarah-ek/equator/) | 0.2.1 | MIT | yes | solver, core, py | compiled in |
| [equator-macro](https://github.com/sarah-ek/equator/) | 0.4.2 | MIT | yes | solver, core, py | compiled in |
| [equator-macro](https://github.com/sarah-ek/equator/) | 0.6.0 | MIT | yes | solver, core, py | compiled in |
| [faer](https://codeberg.org/sarah-quinones/faer) | 0.24.4 | MIT | yes | solver, core, py | compiled in |
| [faer-traits](https://codeberg.org/sarah-quinones/faer) | 0.24.0 | MIT | yes | solver, core, py | compiled in |
| [find-msvc-tools](https://github.com/rust-lang/cc-rs) | 0.1.15 | MIT OR Apache-2.0 | yes | solver | build only |
| [find-msvc-tools](https://github.com/rust-lang/cc-rs) | 0.1.16 | MIT OR Apache-2.0 | yes | core | build only |
| [find-msvc-tools](https://github.com/rust-lang/cc-rs) | 0.1.18 | MIT OR Apache-2.0 | yes | py | build only |
| [flate2](https://github.com/rust-lang/flate2-rs) | 1.1.11 | MIT OR Apache-2.0 | yes | core, py | compiled in |
| [gemm](https://github.com/sarah-ek/gemm/) | 0.19.0 | MIT | yes | solver, core, py | compiled in |
| [gemm-c32](https://github.com/sarah-ek/gemm/) | 0.19.0 | MIT | yes | solver, core, py | compiled in |
| [gemm-c64](https://github.com/sarah-ek/gemm/) | 0.19.0 | MIT | yes | solver, core, py | compiled in |
| [gemm-common](https://github.com/sarah-ek/gemm/) | 0.19.0 | MIT | yes | solver, core, py | compiled in |
| [gemm-f16](https://github.com/sarah-ek/gemm/) | 0.19.0 | MIT | yes | solver, core, py | compiled in |
| [gemm-f32](https://github.com/sarah-ek/gemm/) | 0.19.0 | MIT | yes | solver, core, py | compiled in |
| [gemm-f64](https://github.com/sarah-ek/gemm/) | 0.19.0 | MIT | yes | solver, core, py | compiled in |
| [generativity](https://github.com/CAD97/generativity) | 1.2.1 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [half](https://github.com/VoidStarKat/half-rs) | 2.7.1 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [heck](https://github.com/withoutboats/heck) | 0.5.0 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [interpol](https://github.com/tanakh/interpol) | 0.2.1 | MIT | yes | solver, core, py | build only |
| [jobserver](https://github.com/rust-lang/jobserver-rs) | 0.1.35 | MIT OR Apache-2.0 | yes | solver, core, py | build only |
| [libc](https://github.com/rust-lang/libc) | 0.2.191 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [libm](https://github.com/rust-lang/compiler-builtins) | 0.2.16 | MIT | yes | solver, core, py | compiled in |
| [matrixmultiply](https://github.com/bluss/matrixmultiply/) | 0.3.11 | MIT/Apache-2.0 | yes | py | compiled in |
| [metis-sys](https://github.com/LIHPC-Computational-Geometry/metis-rs) | 0.3.2 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [miniz_oxide](https://github.com/Frommi/miniz_oxide/tree/master/miniz_oxide) | 0.9.1 | MIT OR Zlib OR Apache-2.0 | yes | core, py | compiled in |
| [nano-gemm](https://github.com/sarah-ek/nano-gemm/) | 0.2.2 | MIT | yes | solver, core, py | compiled in |
| [nano-gemm-c32](https://github.com/sarah-ek/nano-gemm/) | 0.2.1 | MIT | yes | solver, core, py | compiled in |
| [nano-gemm-c64](https://github.com/sarah-ek/nano-gemm/) | 0.2.1 | MIT | yes | solver, core, py | compiled in |
| [nano-gemm-codegen](https://github.com/sarah-ek/nano-gemm/) | 0.2.1 | MIT | yes | solver, core, py | build only |
| [nano-gemm-core](https://github.com/sarah-ek/nano-gemm/) | 0.2.1 | MIT | yes | solver, core, py | compiled in |
| [nano-gemm-f32](https://github.com/sarah-ek/nano-gemm/) | 0.2.1 | MIT | yes | solver, core, py | compiled in |
| [nano-gemm-f64](https://github.com/sarah-ek/nano-gemm/) | 0.2.1 | MIT | yes | solver, core, py | compiled in |
| [ndarray](https://github.com/rust-ndarray/ndarray) | 0.17.2 | MIT OR Apache-2.0 | yes | py | compiled in |
| [num-complex](https://github.com/rust-num/num-complex) | 0.4.6 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [num-integer](https://github.com/rust-num/num-integer) | 0.1.47 | MIT OR Apache-2.0 | yes | py | compiled in |
| [num-traits](https://github.com/rust-num/num-traits) | 0.2.19 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [num_cpus](https://github.com/seanmonstar/num_cpus) | 1.17.0 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [numpy](https://github.com/PyO3/rust-numpy) | 0.30.0 | BSD-2-Clause | yes | py | compiled in |
| [once_cell](https://github.com/matklad/once_cell) | 1.21.4 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [paste](https://github.com/dtolnay/paste) | 1.0.15 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [private-gemm-x86](https://github.com/sarah-quinones/gemm-x64-v2/) | 0.1.22 | MIT | yes | solver, core, py | compiled in |
| [proc-macro2](https://github.com/dtolnay/proc-macro2) | 1.0.107 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [pulp](https://github.com/sarah-quinones/pulp/) | 0.22.3 | MIT | yes | solver, core, py | compiled in |
| [pulp-wasm-simd-flag](https://github.com/sarah-quinones/pulp/) | 0.1.1 | MIT | yes | solver, core, py | compiled in |
| [pyo3](https://github.com/pyo3/pyo3) | 0.30.1 | MIT OR Apache-2.0 | yes | py | compiled in |
| [pyo3-build-config](https://github.com/pyo3/pyo3) | 0.30.1 | MIT OR Apache-2.0 | yes | py | build only |
| [pyo3-ffi](https://github.com/pyo3/pyo3) | 0.30.1 | MIT OR Apache-2.0 | yes | py | compiled in |
| [pyo3-macros](https://github.com/pyo3/pyo3) | 0.30.1 | MIT OR Apache-2.0 | yes | py | compiled in |
| [pyo3-macros-backend](https://github.com/pyo3/pyo3) | 0.30.1 | MIT OR Apache-2.0 | yes | py | compiled in |
| [qd](https://github.com/sarah-quinones/qd/) | 0.8.0 | MIT | yes | solver, core, py | compiled in |
| [quote](https://github.com/dtolnay/quote) | 1.0.47 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [raw-cpuid](https://github.com/gz/rust-cpuid) | 11.6.0 | MIT | yes | solver, core, py | compiled in |
| [rawpointer](https://github.com/bluss/rawpointer/) | 0.2.1 | MIT/Apache-2.0 | yes | py | compiled in |
| [rayon](https://github.com/rayon-rs/rayon) | 1.12.0 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [rayon-core](https://github.com/rayon-rs/rayon) | 1.13.0 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [reborrow](https://github.com/sarah-ek/reborrow/) | 0.5.5 | MIT | yes | solver, core, py | compiled in |
| [roxmltree](https://github.com/RazrFalcon/roxmltree) | 0.20.0 | MIT OR Apache-2.0 | yes | core, py | compiled in |
| [rustc-hash](https://github.com/rust-lang/rustc-hash) | 2.1.4 | Apache-2.0 OR MIT | yes | py | compiled in |
| [same-file](https://github.com/BurntSushi/same-file) | 1.0.6 | Unlicense/MIT | yes | solver, core, py | compiled in |
| [seq-macro](https://github.com/dtolnay/seq-macro) | 0.3.6 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [shlex](https://github.com/comex/rust-shlex) | 2.0.1 | MIT OR Apache-2.0 | yes | solver, core, py | build only |
| [simd-adler32](https://github.com/mcountryman/simd-adler32) | 0.3.10 | MIT | yes | core, py | compiled in |
| [spindle](https://github.com/sarah-quinones/spindle) | 0.2.6 | MIT | yes | solver, core, py | compiled in |
| [syn](https://github.com/dtolnay/syn) | 1.0.109 | MIT OR Apache-2.0 | yes | solver, core, py | build only |
| [syn](https://github.com/dtolnay/syn) | 2.0.119 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [syn](https://github.com/dtolnay/syn) | 3.0.10 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [sysctl](https://github.com/johalun/sysctl-rs) | 0.6.0 | MIT | yes | solver, core, py | compiled in |
| [target-lexicon](https://github.com/bytecodealliance/target-lexicon) | 0.13.6 | Apache-2.0 WITH LLVM-exception | yes | py | build only |
| [thiserror](https://github.com/dtolnay/thiserror) | 1.0.69 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [thiserror-impl](https://github.com/dtolnay/thiserror) | 1.0.69 | MIT OR Apache-2.0 | yes | solver, core, py | compiled in |
| [unicode-ident](https://github.com/dtolnay/unicode-ident) | 1.0.27 | (MIT OR Apache-2.0) AND Unicode-3.0 | yes | solver, core, py | compiled in |
| [version_check](https://github.com/SergioBenitez/version_check) | 0.9.5 | MIT/Apache-2.0 | yes | solver, core, py | build only |
| [walkdir](https://github.com/BurntSushi/walkdir) | 2.5.1 | Unlicense/MIT | yes | solver, core, py | compiled in |
| [zerocopy](https://github.com/google/zerocopy) | 0.8.66 | BSD-2-Clause OR Apache-2.0 OR MIT | yes | solver, core, py | compiled in |
| [zerocopy-derive](https://github.com/google/zerocopy) | 0.8.66 | BSD-2-Clause OR Apache-2.0 OR MIT | yes | solver, core, py | compiled in |
<!-- crates:end -->
