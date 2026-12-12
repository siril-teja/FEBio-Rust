#!/usr/bin/env bash
# Tag every past version on main that has no tag yet: vX.Y.Z on the newest commit whose
# VERSION file reads X.Y.Z (the squash-merged PR that introduced it). Idempotent.
# usage: ci/dist/backfill_tags.sh [REF]   (default HEAD; prints the tags it creates)
set -euo pipefail
ref=${1:-HEAD}
git fetch -q --tags origin
seen=" "
for h in $(git log --first-parent --format=%H "$ref"); do
  v=$(git show "$h:VERSION" 2>/dev/null | tr -d ' \r\n') || continue
  case "$v" in [0-9]*.[0-9]*.[0-9]*) ;; *) continue ;; esac
  case "$seen" in *" $v "*) continue ;; esac
  seen="$seen$v "
  if ! git rev-parse -q --verify "refs/tags/v$v" >/dev/null; then
    git tag "v$v" "$h"
    echo "v$v $h"
  fi
done
