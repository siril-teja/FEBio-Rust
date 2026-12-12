#!/usr/bin/env bash
# Package a febio-rs binary for a release: febio-rs-<VERSION>-<TARGET>.tar.gz holding
# bin/febio-rs, LICENSE, Licence.md, THIRD_PARTY_LICENSES.txt (licence texts of the crates
# compiled in, from ci/licenses.py), README.md, CHANGELOG.md and VERSION.
# usage: ci/dist/package.sh TARGET BINARY OUTDIR
set -euo pipefail
target=$1 bin=$2 out=$3
root=$(cd "$(dirname "$0")/../.." && pwd)
v=$(tr -d ' \n' < "$root/VERSION")
name="febio-rs-$v-$target"
stage=$(mktemp -d)
mkdir -p "$stage/$name/bin" "$out"
cp "$bin" "$stage/$name/bin/febio-rs"
cp "$root/LICENSE" "$root/Licence.md" "$root/README.md" "$root/CHANGELOG.md" "$root/VERSION" "$stage/$name/"
python3 "$root/ci/licenses.py" --notices "$stage/$name/THIRD_PARTY_LICENSES.txt"
tar -C "$stage" -czf "$out/$name.tar.gz" "$name"
rm -rf "$stage"
echo "$out/$name.tar.gz"
