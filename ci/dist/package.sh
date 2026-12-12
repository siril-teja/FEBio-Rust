#!/usr/bin/env bash
# Package a febio-rs binary for a release: febio-rs-<VERSION>-<TARGET>.tar.gz holding
# bin/febio-rs, LICENSE, README.md, CHANGELOG.md and VERSION.
# usage: ci/dist/package.sh TARGET BINARY OUTDIR
set -euo pipefail
target=$1 bin=$2 out=$3
root=$(cd "$(dirname "$0")/../.." && pwd)
v=$(tr -d ' \n' < "$root/VERSION")
name="febio-rs-$v-$target"
stage=$(mktemp -d)
mkdir -p "$stage/$name/bin" "$out"
cp "$bin" "$stage/$name/bin/febio-rs"
cp "$root/LICENSE" "$root/README.md" "$root/CHANGELOG.md" "$root/VERSION" "$stage/$name/"
tar -C "$stage" -czf "$out/$name.tar.gz" "$name"
rm -rf "$stage"
echo "$out/$name.tar.gz"
