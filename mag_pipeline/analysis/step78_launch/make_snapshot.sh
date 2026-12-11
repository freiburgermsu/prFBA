#!/usr/bin/env bash
# Freeze the code a lane runs: runs/code_snapshots/<tag>/prFBA/ holds a copy of mag_pipeline (code, tests, analysis)
# and symlinks to everything else in prFBA (shared caches, panel files, build_synthetic_genomes.py). runs/, cache/ and
# each validation/*/work are symlinks to the live directories (data, not code). SHA256SUMS lists every copied .py file.
# Usage: make_snapshot.sh <tag>      (refuses an existing tag)
set -euo pipefail
TAG=${1:?tag}
PRFBA=/home/freiburger/Documents/prFBA
PKG=$PRFBA/mag_pipeline
SNAP=$PKG/runs/code_snapshots/$TAG
[ -e "$SNAP" ] && { echo "$SNAP exists" >&2; exit 2; }
mkdir -p "$SNAP/prFBA"
for e in "$PRFBA"/* "$PRFBA"/.[!.]*; do
  b=$(basename "$e"); [ "$b" = mag_pipeline ] && continue; ln -s "$e" "$SNAP/prFBA/$b"
done
rsync -a --exclude /runs --exclude /cache --exclude __pycache__ --exclude .pytest_cache --exclude '/validation/*/work' \
  "$PKG/" "$SNAP/prFBA/mag_pipeline/"
ln -s "$PKG/runs" "$SNAP/prFBA/mag_pipeline/runs"
ln -s "$PKG/cache" "$SNAP/prFBA/mag_pipeline/cache"
for w in "$PKG"/validation/*/work; do
  [ -e "$w" ] && ln -s "$w" "$SNAP/prFBA/mag_pipeline/validation/$(basename "$(dirname "$w")")/work"
done
(cd "$SNAP/prFBA/mag_pipeline" && find . -name '*.py' -type f | sort | xargs sha256sum) > "$SNAP/SHA256SUMS"
git -C "$PRFBA" rev-parse HEAD > "$SNAP/GIT_HEAD"
git -C "$PRFBA" status --short -- mag_pipeline > "$SNAP/GIT_STATUS"
echo "$SNAP: $(wc -l < "$SNAP/SHA256SUMS") .py files, HEAD $(cat "$SNAP/GIT_HEAD")"
