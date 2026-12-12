#!/usr/bin/env bash
# Install FEBio-Rust: the febio-rs executable (Rust FE core) and, optionally, the Python
# package febio_rs with the in-process core.
#
#   curl -fsSL https://raw.githubusercontent.com/siril-teja/FEBio-Rust/main/install.sh | bash
#   curl -fsSL https://raw.githubusercontent.com/siril-teja/FEBio-Rust/main/install.sh | bash -s -- 3.2.0 --python
#   ./install.sh [VERSION] [--prefix DIR] [--from-source] [--python]
#
# VERSION       a release such as 3.2.0 (or v3.2.0); default: the latest release
# --prefix DIR  install into DIR/bin and DIR/share/febio-rust (default: ~/.local)
# --from-source build febio-rs with cargo from the tagged source instead of downloading
#               the prebuilt binary (automatic where no binary exists for this platform)
# --python      also install the Python package (source tree in DIR/share/febio-rust/VERSION,
#               core extension built with cargo, a .pth file in the user site-packages)
#
# Needs curl and tar; --from-source and --python need Rust (https://rustup.rs), --python
# also Python >= 3.9 with NumPy. Downloads are checked against the release's SHA256SUMS.
set -euo pipefail

REPO=siril-teja/FEBio-Rust
version="" prefix="$HOME/.local" from_source=0 python=0
while [ $# -gt 0 ]; do
  case "$1" in
    --prefix) prefix=$2; shift 2 ;;
    --prefix=*) prefix=${1#*=}; shift ;;
    --from-source) from_source=1; shift ;;
    --python) python=1; shift ;;
    -h|--help) sed -n '2,18p' "$0" 2>/dev/null | sed 's/^# \{0,1\}//'; exit 0 ;;
    -*) echo "unknown option $1" >&2; exit 2 ;;
    *) version=${1#v}; shift ;;
  esac
done

say() { printf '==> %s\n' "$*"; }
die() { printf 'error: %s\n' "$*" >&2; exit 1; }
need() { command -v "$1" >/dev/null 2>&1 || die "$1 is required${2:+ ($2)}"; }
need curl; need tar

# resolve the version: the latest release unless one is given
if [ -z "$version" ]; then
  tag=$(curl -fsSLI -o /dev/null -w '%{url_effective}' "https://github.com/$REPO/releases/latest") \
    || die "cannot reach github.com"
  tag=${tag##*/}
  case "$tag" in v[0-9]*) version=${tag#v} ;; *) die "no release found; pass a version" ;; esac
fi
tag="v$version"
say "FEBio-Rust $version -> $prefix"
curl -fsSLI -o /dev/null "https://github.com/$REPO/archive/refs/tags/$tag.tar.gz" \
  || die "version $version not found (see https://github.com/$REPO/releases)"

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
rel="https://github.com/$REPO/releases/download/$tag"

sha256() { if command -v sha256sum >/dev/null; then sha256sum "$1"; else shasum -a 256 "$1"; fi | cut -d' ' -f1; }
verify() { # verify FILE against the release's SHA256SUMS, when the release has one
  [ -f "$tmp/SHA256SUMS" ] || curl -fsSL -o "$tmp/SHA256SUMS" "$rel/SHA256SUMS" 2>/dev/null || return 0
  want=$(grep " $(basename "$1")\$" "$tmp/SHA256SUMS" | cut -d' ' -f1 || true)
  [ -z "$want" ] && return 0
  [ "$(sha256 "$1")" = "$want" ] || die "checksum mismatch for $(basename "$1")"
  say "checksum ok: $(basename "$1")"
}

case "$(uname -s)-$(uname -m)" in
  Linux-x86_64) target=x86_64-unknown-linux-gnu ;;
  Linux-aarch64|Linux-arm64) target=aarch64-unknown-linux-gnu ;;
  Darwin-arm64) target=aarch64-apple-darwin ;;
  *) target="" ;;
esac

src="$prefix/share/febio-rust/$version"
fetch_source() { # the tagged source tree in $src
  [ -f "$src/VERSION" ] && return 0
  say "downloading the $tag source"
  f="$tmp/src.tar.gz"
  if curl -fsSL -o "$f" "$rel/FEBio-Rust-$version-source.tar.gz" 2>/dev/null; then
    verify "$f"
  else
    curl -fsSL -o "$f" "https://github.com/$REPO/archive/refs/tags/$tag.tar.gz" || die "cannot download the source"
  fi
  mkdir -p "$src"
  tar -xzf "$f" -C "$src" --strip-components=1
}

mkdir -p "$prefix/bin"
installed=0
if [ "$from_source" = 0 ] && [ -n "$target" ]; then
  f="$tmp/febio-rs-$version-$target.tar.gz"
  if curl -fsSL -o "$f" "$rel/febio-rs-$version-$target.tar.gz" 2>/dev/null; then
    verify "$f"
    tar -xzf "$f" -C "$tmp"
    install -m 755 "$tmp/febio-rs-$version-$target/bin/febio-rs" "$prefix/bin/febio-rs"
    installed=1
    say "installed the prebuilt febio-rs ($target)"
  else
    say "no prebuilt febio-rs for $target in $tag: building from source"
  fi
fi
if [ "$installed" = 0 ]; then
  need cargo "install Rust from https://rustup.rs"
  fetch_source
  say "building febio-rs (cargo build --release --locked)"
  (cd "$src/rust/febio_core" && cargo build --release --locked --bin febio-rs)
  install -m 755 "$src/rust/febio_core/target/release/febio-rs" "$prefix/bin/febio-rs"
fi

if [ "$python" = 1 ]; then
  need python3; need cargo "install Rust from https://rustup.rs"
  python3 -c 'import numpy' 2>/dev/null || die "the Python package needs NumPy (python3 -m pip install numpy)"
  fetch_source
  say "building the Python core extension"
  (cd "$src/python" && python3 -m febio_rs build-core)
  site=$(python3 -m site --user-site)
  mkdir -p "$site"
  echo "$src/python" > "$site/febio_rust.pth"
  say "febio_rs on the Python path ($site/febio_rust.pth -> $src/python)"
fi

"$prefix/bin/febio-rs" -version 2>/dev/null || true
case ":$PATH:" in *":$prefix/bin:"*) ;; *) say "add $prefix/bin to PATH: export PATH=\"$prefix/bin:\$PATH\"" ;; esac
say "done"
