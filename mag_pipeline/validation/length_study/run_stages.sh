#!/usr/bin/env bash
# Stages of the full step-7 length study on FM, in order; a stage whose output exists is skipped,
# so re-running after a failure resumes. Started by run_full_fm.sh inside a systemd user unit;
# do not run it in an interactive shell (it takes hours and must survive SSH drops).
#
#   W        study directory (default work/full under this directory)
#   THREADS  minimap2 / skani threads (default 16; FM is shared, never more than 16)
#   SPLIT    minimap2 -I part size (default 4G = production's partition, DESIGN 11; E1 hits
#            depend weakly on the partition, so keep the production value). Refused above 4G
#            (K/M/G suffixes, any case, as minimap2 parses them): never a whole panel index on FM.
#   ENGINES  engines to score (default e1,e2)
#   MEM_CAP_GB, KEEP_FREE_GB  MEM_CAP_GB (default 60) is BOTH the systemd unit's MemoryMax
#            (run_full_fm.sh sets it) and the memory map-e1 reserves: map-e1 refuses to start
#            unless MemAvailable >= MEM_CAP_GB + KEEP_FREE_GB (60 + 40), so even at its cap the
#            unit leaves FM its 40 GB. The pilot's model, minimap2 peak RSS = 0.4 GB + 7.2 GB per
#            Gbp of index part (~30 GB at -I 4G), was fitted on 0.1 / 0.25 Gbp parts only, hence
#            the 2x cap.
set -euo pipefail
PRFBA=/home/freiburger/Documents/prFBA
PY=/home/freiburger/Documents/py_venv/bin/python
HERE=$PRFBA/mag_pipeline/validation/length_study
W=${W:-$HERE/work/full}
THREADS=${THREADS:-16}
SPLIT=${SPLIT:-4G}
ENGINES=${ENGINES:-e1,e2}
KEEP_FREE_GB=${KEEP_FREE_GB:-40}
MEM_CAP_GB=${MEM_CAP_GB:-60}
MAX_SPLIT_BP=4000000000
if [ "$THREADS" -gt 16 ]; then echo "THREADS=$THREADS > 16 (FM cap)" >&2; exit 2; fi
split_bp() {   # minimap2 -I size -> bases (mm_parse_num: K/M/G = 1e3/1e6/1e9, any case)
    awk -v s="$1" 'BEGIN { u = toupper(s); m = 1
        if (u ~ /^[0-9]+(\.[0-9]+)?[KMG]?$/) {
            if (u ~ /K$/) m = 1e3; else if (u ~ /M$/) m = 1e6; else if (u ~ /G$/) m = 1e9
            sub(/[KMG]$/, "", u); printf "%.0f\n", u * m } else print "bad" }'
}
sb=$(split_bp "$SPLIT")
if [ "$sb" = bad ] || [ "$sb" -gt "$MAX_SPLIT_BP" ]; then
    echo "SPLIT=$SPLIT is not a minimap2 -I size <= 4G (DESIGN 11: no whole panel index on FM)" >&2
    exit 2
fi
cd "$PRFBA"
mkdir -p "$W"
exec >> "$W/run.log" 2>&1
stage() { echo "[$(date '+%F %T %Z')] $*"; }
run() { stage "start: $*"; /usr/bin/time -v "$@"; stage "end: $1 ($?)"; }
M=(-m mag_pipeline.validation.length_study.study)

stage "length study W=$W THREADS=$THREADS SPLIT=$SPLIT ENGINES=$ENGINES MEM_CAP_GB=$MEM_CAP_GB"
uptime; free -g
[ -s "$W/config.json" ] || run "$PY" "${M[@]}" prepare --work "$W"
[ -s "$W/e1/hits.paf.gz" ] || run "$PY" "${M[@]}" map-e1 --work "$W" --threads "$THREADS" \
    --split-index "$SPLIT" --min-free-gb "$KEEP_FREE_GB" --expect-gb "$MEM_CAP_GB"
[ -s "$W/e2/hits.tsv.gz" ] || run "$PY" "${M[@]}" search-e2 --work "$W" --threads "$THREADS"
[ -s "$W/cells.tsv.gz" ] || run "$PY" "${M[@]}" score --work "$W" --engines "$ENGINES"
run "$PY" "${M[@]}" report --work "$W"
stage "done: $W/REPORT.md"
