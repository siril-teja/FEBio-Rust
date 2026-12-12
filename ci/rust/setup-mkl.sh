#!/usr/bin/env bash
# Install MKL 2024.2 from PyPI into $1 and lay it out for FEBio's CMake (which finds the
# shared libraries, including versioned ones such as libmkl_core.so.2, in MKL_LIB_DIR).
# MKL 2025+ removed mkl_dcsrtrsv (used by NumCore/ILU0), hence the pin.
# Prints the cmake arguments to stdout.
set -euo pipefail
DEST=$(realpath -m "${1:-mkl}")
mkdir -p "$DEST"
python3 -m venv "$DEST/venv"
# exact pins (traceable builds); update together, see Licence.md
"$DEST/venv/bin/pip" install -q mkl-devel==2024.2.2 mkl==2024.2.2 mkl-include==2024.2.2 \
  tbb==2021.13.1 tcmlib==1.6.0 intel-openmp==2026.2.1 intel-cmplr-lib-ur==2026.2.1 umf==1.2.0 >&2
LIB="$DEST/venv/lib"
mkdir -p "$DEST/lib"
for f in "$LIB"/libmkl_*.so.2 "$LIB"/libiomp5.so; do
  ln -sf "$f" "$DEST/lib/$(basename "$f" .2)"
done
ln -sfn "$DEST/venv/include" "$DEST/include"
echo "-DUSE_MKL=ON -DMKLROOT=$DEST -DMKL_INC=$DEST/include -DMKL_LIB_DIR=$DEST/lib -DMKL_OMP_LIB=$DEST/lib/libiomp5.so"
echo "MKL_RUNTIME_DIR=$LIB" >&2
