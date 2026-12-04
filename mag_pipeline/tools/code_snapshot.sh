#!/usr/bin/env bash
# Freeze the mag_pipeline code for a long run, so that later edits to the live tree cannot reach
# a stage that starts hours later (each stage is a new process and imports the code afresh).
#
# Usage:  mag_pipeline/tools/code_snapshot.sh <tag>
# Makes   mag_pipeline/runs/code_snapshots/<tag>/prFBA/ with
#   mag_pipeline/   a copy of the package code (no data). Its runs/, cache/ and validation/*/work
#                   are links to the live ones, and so are the data files the code reads by a
#                   package-relative path (cluster_sim/CALIBRATION.json), so results land in the
#                   live run directories and the snapshot sees calibrations made after it.
#   everything else at the top of prFBA (the prFBA modules, references, shared caches) as links to
#                   the live entries.
#   SHA256SUMS      sha256 of every copied code file.
# Run from it:
#   cd mag_pipeline/runs/code_snapshots/<tag>/prFBA && ~/Documents/py_venv/bin/python -m mag_pipeline \
#      pipeline run --run-dir /abs/path/to/mag_pipeline/runs/<run> ...
# Stage code provenance (common.code_provenance) then hashes the snapshot's modules.
set -euo pipefail
tag=${1:?usage: code_snapshot.sh <tag>}
REAL=$(cd "$(dirname "$0")/../.." && pwd)                     # .../prFBA
PKG=$REAL/mag_pipeline
DEST=$PKG/runs/code_snapshots/$tag/prFBA
[ -e "$DEST" ] && { echo "exists: $DEST" >&2; exit 1; }
mkdir -p "$DEST"
for e in "$REAL"/* "$REAL"/.[!.]*; do
  n=$(basename "$e")
  case "$n" in mag_pipeline|.git) continue ;; esac
  ln -s "$e" "$DEST/$n"
done
rsync -a --exclude '__pycache__' --exclude '.pytest_cache' --exclude '/runs' --exclude '/cache' \
      --exclude 'work/' "$PKG/" "$DEST/mag_pipeline/"
ln -s "$PKG/runs" "$DEST/mag_pipeline/runs"
ln -s "$PKG/cache" "$DEST/mag_pipeline/cache"
for w in "$PKG"/validation/*/; do
  w=${w%/}
  [ -d "$w/work" ] && ln -s "$w/work" "$DEST/mag_pipeline/validation/$(basename "$w")/work"
done
cal=validation/cluster_sim/CALIBRATION.json
rm -f "$DEST/mag_pipeline/$cal"
ln -s "$PKG/$cal" "$DEST/mag_pipeline/$cal"
(cd "$DEST/mag_pipeline" && find . -type f -name '*.py' -print0 | sort -z | xargs -0 sha256sum) \
  > "$DEST/../SHA256SUMS"
echo "$DEST"
