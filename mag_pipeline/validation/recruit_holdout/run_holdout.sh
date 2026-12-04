#!/usr/bin/env bash
# Held-out contig test (+ optional leave-MAG-out control) of step 6 for every finished refine run,
# as a transient systemd user unit on FM. NOT launched by its author: the orchestrator runs it.
#
#   bash mag_pipeline/validation/recruit_holdout/run_holdout.sh
#   RUNS="mag_pipeline/runs/R2A_B_H2O" ABSENT=all bash .../run_holdout.sh
#   journalctl --user -u magp-recruit-holdout -f ; cat <W>/<sample>/holdout.json
#
# Per run: holdout.py --run-dir RUN --work W/<run name> [--absent ABSENT] (outputs under the
# gitignored work dir; the run dir itself is only read). Pilot R2A_B_H2O (2026-12-03, 4 threads,
# final code, cold): held-out arm 29 s wall, 2.4 GB peak (110 contigs of 12 HQ/MQ MAGs, one DB);
# leave-MAG-out for the 12 MAGs 4 min 44 s, 2.9 GB peak (12 DBs, each deleted after use). Both
# write code provenance (holdout.json / absent.json). Reruns after the review fixes (4:39 PM CST,
# classify outputs reused, FM load ~100): 23 s and 4 min. Expect per sample ~1 min
# (held-out) + ~25 s per eligible MAG (absent arm), < 6 GB; ~15 samples: ~20 min held-out,
# ~1.5-2.5 h with ABSENT=all. Disk ~0.1 GB per sample (classify outputs, bins, per-MAG absent
# tables); the DBs (db.fna + asm20 index, ~0.9 GB each) are deleted after use: KEEP_DB=1 keeps the
# held-out DB of each sample, leave-MAG-out DBs are never kept (holdout.py --keep-absent-db).
set -euo pipefail
PRFBA=/home/freiburger/Documents/prFBA
PY=/home/freiburger/Documents/py_venv/bin/python
HERE=$PRFBA/mag_pipeline/validation/recruit_holdout
W=${W:-$HERE/work/full}
THREADS=${THREADS:-4}
ABSENT=${ABSENT:-}
SEED=${SEED:-0}
FRAC=${FRAC:-0.10}
KEEP_DB=${KEEP_DB:-0}
KEEP_FREE_GB=${KEEP_FREE_GB:-40}
UNIT=${UNIT:-magp-recruit-holdout}
if [ -z "${RUNS:-}" ]; then
    RUNS=""
    for d in "$PRFBA"/mag_pipeline/runs/*/; do
        [ -f "$d/final/selection.json" ] && RUNS="$RUNS ${d%/}"
    done
fi

if [ "${1:-}" = "--inner" ]; then
    cd "$PRFBA"
    for r in $RUNS; do
        name=$(basename "$r")
        mkdir -p "$W/$name"
        avail=$(awk '/MemAvailable/ {printf "%d", $2/1048576}' /proc/meminfo)
        if [ "$avail" -lt $((KEEP_FREE_GB + 6)) ]; then echo "skip $r: ${avail} GB available"; continue; fi
        args=(--run-dir "$r" --work "$W/$name" --threads "$THREADS" --seed "$SEED" --frac "$FRAC")
        [ -n "$ABSENT" ] && args+=(--absent "$ABSENT")
        [ "$KEEP_DB" = 1 ] && args+=(--keep-db)
        echo "[$(date '+%F %T %Z')] holdout $r"
        /usr/bin/time -v "$PY" -m mag_pipeline.validation.recruit_holdout.holdout "${args[@]}" \
            >> "$W/$name/holdout.log" 2>&1 || echo "FAILED $r"
    done
    echo "[$(date '+%F %T %Z')] done"
    exit 0
fi

if [ "$THREADS" -gt 8 ]; then echo "THREADS <= 8 on FM" >&2; exit 2; fi
[ -n "${RUNS// }" ] || { echo "no finished refine run (final/selection.json) found" >&2; exit 1; }
echo "FM now: $(uptime)"; free -g | sed -n 1,2p
mkdir -p "$W"
systemd-run --user --unit "$UNIT" --collect \
    -p LimitNOFILE=1048576 -p Nice=10 -p MemoryMax=16G -p MemorySwapMax=0 \
    --working-directory "$PRFBA" \
    -E RUNS="$RUNS" -E W="$W" -E THREADS="$THREADS" -E ABSENT="$ABSENT" -E SEED="$SEED" \
    -E FRAC="$FRAC" -E KEEP_DB="$KEEP_DB" -E KEEP_FREE_GB="$KEEP_FREE_GB" \
    nice -n 10 bash "$HERE/run_holdout.sh" --inner
echo "launched unit $UNIT; outputs under $W/<run name>/"
