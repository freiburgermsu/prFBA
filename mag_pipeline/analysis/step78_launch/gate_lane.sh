#!/usr/bin/env bash
# One run first, then the rest (Andrew, 2026-12-10 ~11:10 PM CST: "One run first"; the rest follow only if its checks
# pass). Run as a systemd-run --user unit.
#
# Usage:  gate_lane.sh <snapshot tag> <first sample> <rest list> [step-8 threads]
#   1. lane.sh on the first sample alone;
#   2. verify_run.py on it, against the snapshot's flags (placement, gene DNA, flags, top hits; memory is sizing);
#   3. only if it exits 0: lane.sh on the rest, with NEED_GB = max(67, ceil(the first run's peak) + 20).
# A failed check stops here (exit 6) and is recorded in lane.status; nothing of the rest starts.
set -uo pipefail
TAG=${1:?snapshot tag}; FIRST=${2:?first sample}; REST=${3:?rest list}; T8=${4:-16}
PKG=/home/freiburger/Documents/prFBA/mag_pipeline
PY=/home/freiburger/Documents/py_venv/bin/python
OUTD=/mnt/hot/magp_s78
stamp() { TZ=America/Chicago date '+%Y-%m-%d %H:%M:%S %Z'; }
mkdir -p "$OUTD"
echo "$FIRST" > "$OUTD/first_run.txt"
echo "[$(stamp)] gate: first run $FIRST (snapshot $TAG)" | tee -a "$OUTD/lane.status"
bash "$PKG/analysis/step78_launch/lane.sh" "$TAG" "$OUTD/first_run.txt" "$T8"
"$PY" "$PKG/analysis/step78_launch/verify_run.py" "$FIRST" --snapshot "$TAG" --need-gb "${NEED_GB:-67}" \
    > "$OUTD/$FIRST.verify.out" 2>&1
rc=$?
if [ $rc -ne 0 ]; then
  echo "[$(stamp)] gate: $FIRST FAILED its checks (verify rc=$rc, $OUTD/$FIRST.verify.json); the rest not started" \
    | tee -a "$OUTD/lane.status"
  exit 6
fi
NEED=$("$PY" -c "import json,sys; print(json.load(open(sys.argv[1]))['memory']['next_need_gb'] or 67)" \
       "$OUTD/$FIRST.verify.json")
echo "[$(stamp)] gate: $FIRST passed; the rest with NEED_GB=$NEED" | tee -a "$OUTD/lane.status"
NEED_GB=$NEED bash "$PKG/analysis/step78_launch/lane.sh" "$TAG" "$REST" "$T8"
