# Building FEBio-Rust

FEBio-Rust has two engines:

| engine | what you need | how to get it |
|---|---|---|
| **Rust FE core** (`febio-rs`, default) | nothing, or Rust to build it | the installer, or `cargo` (see [README, Installation](README.md#installation)) |
| **C++ FEBio reference** (`febio4`) | CMake, a C++17 compiler, Rust; MKL optional | this guide |

The C++ build is needed only to compare against FEBio, for models outside the Rust core's feature set, or to run the CI regression (PARDISO vs Rust) locally.

## Prerequisites

| | Linux (Ubuntu/Debian) | macOS |
|---|---|---|
| compiler, CMake ≥ 3.16, zlib | `sudo apt install build-essential cmake zlib1g-dev` | `xcode-select --install && brew install cmake libomp` |
| Rust (stable) | `curl -sSf https://sh.rustup.rs \| sh` | same |
| Python 3 (tests, MKL setup) | `sudo apt install python3 python3-venv` | preinstalled / `brew install python` |

**MKL (optional).** Adds the PARDISO solver, the reference the CI compares the Rust solver against. `ci/rust/setup-mkl.sh DIR` installs MKL 2024.2 from PyPI into `DIR` (no Intel installer, no root) and prints the CMake arguments. MKL 2025+ is not supported (it removed `mkl_dcsrtrsv`).

## Build

```sh
git clone https://github.com/siril-teja/FEBio-Rust.git && cd FEBio-Rust   # or: --branch vX.Y.Z

# without MKL: the Rust solver only
cmake . -B build -DCMAKE_BUILD_TYPE=Release -DUSE_RUST_SOLVER=ON
cmake --build build -j

# with MKL (PARDISO)
MKL_ARGS=$(ci/rust/setup-mkl.sh "$HOME/mkl")
cmake . -B build -DCMAKE_BUILD_TYPE=Release -DUSE_RUST_SOLVER=ON $MKL_ARGS
cmake --build build -j
export LD_LIBRARY_PATH="$HOME/mkl/venv/lib:$LD_LIBRARY_PATH"   # MKL runtime

./build/bin/febio4 -i model.feb
```

`febio_rs` (Python) finds `build/bin/febio4` automatically; elsewhere set `FEBIO4=/path/to/febio4`.

## CMake options

| option | default | effect |
|---|---|---|
| `USE_RUST_SOLVER` | `OFF` | build the Rust sparse direct solver (`<linear_solver type="rust"/>`); needs `cargo` |
| `RUST_TARGET_CPU` | empty (portable) | e.g. `native` or `x86-64-v3` to tune the Rust solver for the build machine |
| `USE_MKL` | `ON` if found | PARDISO via MKL; set by `setup-mkl.sh` with `MKLROOT`, `MKL_INC`, `MKL_LIB_DIR`, `MKL_OMP_LIB` |
| `USE_STATIC_STDLIBS` | `ON` (Linux) | link libstdc++ statically (portable binaries); the CI uses `OFF` |
| `USE_ZLIB` | `ON` if found | compressed `.xplt` plot files |
| `USE_HYPRE`, `USE_SUPERLU_MT` | `ON` if found | optional iterative / SuperLU solvers (not used by the spine models) |
| `CMAKE_C_COMPILER_LAUNCHER`, `CMAKE_CXX_COMPILER_LAUNCHER` | | e.g. `ccache` for faster rebuilds |

Libraries that CMake does not find: pass their paths (`MKL_LIB_DIR=...`, `EXTRA_INC`, `EXTRA_LIB`) or edit them in `ccmake build`.

## Check the build

```sh
FEBIO4=build/bin/febio4 python3 -m unittest discover -s python/tests            # Python driver
python3 rust/bench/ci_regression.py --febio build/bin/febio4 --workdir /tmp/reg     # PARDISO vs Rust (MKL build)
python3 rust/bench/finley/ci_smoke.py --febio build/bin/febio4 --workdir /tmp/smoke   # spine smoke test (MKL build)
```

These are the checks the CI runs on every pull request (`.github/workflows/rust-solver-ci.yml`).

## Troubleshooting

- **`cargo` not found:** install Rust (above) and open a new shell, or configure with `-DUSE_RUST_SOLVER=OFF`.
- **MKL found but `febio4` fails to start with `libmkl_*.so: cannot open shared object file`:** add the MKL runtime directory (`$HOME/mkl/venv/lib` with `setup-mkl.sh`) to `LD_LIBRARY_PATH`.
- **macOS: OpenMP not found:** `brew install libomp` and pass `-DOMP_INC=$(brew --prefix libomp)/include`. The CI builds and tests on Linux only; macOS builds of `febio4` are not tested (the `febio-rs` release binary is built for macOS arm64).
- **A clean reconfigure:** delete the build directory (`rm -rf build`).
