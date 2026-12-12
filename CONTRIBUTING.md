# Contributing

## Issues

Search the existing issues first. For a bug, include the version (`febio-rs -version` or `VERSION`), the engine (Rust core or `febio4`, linear solver, thread count), the operating system, and a model that reproduces it (a small `.feb`, or the steps to build one), with the log.

## Setup

Install from a clone ([README, Installation](README.md#installation)); for the C++ reference see [BUILD.md](BUILD.md). Tests:

```sh
(cd rust/febio_rs_solver && cargo test --release)
(cd rust/febio_core && FINLEY_FEB_DIR=$PWD/../../models/finley2018 cargo test --release)
python3 -m unittest discover -s python/tests      # FEBIO4=... for the febio4 tests
```

## Pull requests

- **One change per pull request** into `main`, squash-merged, small enough to review.
- **Title and commits:** [Conventional Commits](https://www.conventionalcommits.org/en/v1.0.0/) (`feat:`, `fix:`, `perf:`, `docs:`, ...; `!` for breaking changes).
- **Version:** bump `VERSION` (`feat` → minor, `!` → major, otherwise patch), the version in `rust/febio_rs_solver/Cargo.toml` and the `Cargo.lock` files, and add a `CHANGELOG.md` entry. The PR policy check enforces this.
- **Release:** merging publishes the version (tag, GitHub Release, binaries); nothing to do by hand.
- **Results:** a change that can affect results must keep the CI gates green (PARDISO vs Rust regression, spine smoke test, determinism). Report the spine quantities of interest (range of motion, intradiscal pressure, facet force) next to any speed or memory figures.
- **Determinism:** results must not depend on the thread count or on scheduling.
- **Files:** inputs, logs and results committed to the repository are text (no binary archives or plot files).

## Code style

- Rust: `cargo fmt`; `cargo clippy` with no correctness or suspicious lints.
- C++: follow the surrounding code. Descriptive names; short mathematical names (`F`, `J`, `X`) where they are the standard symbol.
