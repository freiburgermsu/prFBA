#!/usr/bin/env bash
# Read arm of the step-7 length study (read_arm.py) on FM (frankensteinsmonster) as a transient
# systemd user unit, so it survives SSH drops and container replacement. NOT launched by its
# author: the orchestrator runs it, after the full study (work/full) has its report.json.
#
#   bash mag_pipeline/validation/length_study/run_read_arm_fm.sh        # check, then start the unit
#   DRY_RUN=1 bash mag_pipeline/validation/length_study/run_read_arm_fm.sh   # print the command only
#   journalctl --user -u lenstudy-readarm -f ; tail -f <W>/run.log      # follow it
#   systemctl --user stop lenstudy-readarm                              # stop it (resumable)
# Inside the unit the same script runs with --stages: prepare, map, score, report, in order; a
# stage whose output exists is skipped (config.json, hits.paf.gz, cells.tsv.gz), so a re-launch
# resumes. run.log gets one 'start: <stage>' line and then 'end: <stage> (exit 0)' or
# 'failed: <stage> (exit N)' per stage (a failure stops the unit). Do not run --stages in an
# interactive shell: it would run without the unit's MemoryMax and niceness (its map stage still
# checks MemAvailable).
#
# Expected cost (from the full study's E1 run, 2026-12-03 4:29-5:45 PM CST: 9 index parts of
# -I 4G over the 33.6 Gbp panel at 12 threads, 4,592 s in all = ~1,500 s building the 9 parts
# (41-267 s each) + ~3,050 s mapping 29,688 windows = 276 Mbp; peak RSS 35.0 GB by minimap2's
# own count, 36.7 GB max RSS by /usr/bin/time):
#   prepare  920 common-set genomes x 10 pairs = 9,200 pairs (18,400 mates, 2.76 Mbp): reads the
#            920 source FASTAs and stamps the study's files; ~1-3 min, < 2 GB
#   map      the same 9 index parts (-x sr: k 21, w 11, slightly fewer minimizers than map-ont's
#            w 10) ~25 min of index building, plus mapping 1% of E1's query bases with up to
#            1,001 alignments per mate (-N 1000 -p 0.01): minutes per part; ~0.5-1 h in all,
#            peak RSS ~30-37 GB (the part model below says 29.2 GB at 4G; E1 measured 35-37 GB);
#            split-prefix temp files and the PAF well under 1 GB
#   score    4 exclusion variants x 9,200 pairs (two mates each: exclusion, emulation, merge,
#            selection, PGFam scoring): ~3-10 min, < 3 GB
#   report   streams the study's cells.tsv.gz for E1's 150 / 300 bp rows: ~1-2 min, < 2 GB
#   total    ~0.6-1.3 h wall
# Memory: MEM_CAP_GB is BOTH the unit's MemoryMax (swap off for the unit, so it fails instead of
# crawling) and the reservation. Default: ceil(1.5 x refdb.part_rss_gb(SPLIT)), the -I part
# model (0.4 GB + 7.2 GB per Gbp of part: 29.2 GB at 4G) with 1.5x headroom = 44 GB, above E1's
# measured 36.7 GB. The launch and the map stage refuse to start unless MemAvailable >=
# MEM_CAP_GB + KEEP_FREE_GB (44 + 40 = 84 GB), so even at its cap the unit leaves FM the 40 GB it
# must keep free. Also THREADS 1-16 (default 12), SPLIT <= 4G (DESIGN 11: never a whole-panel
# index on FM); THREADS, KEEP_FREE_GB and MEM_CAP_GB must be whole numbers. Niceness 19: the
# unit's -p Nice=10 plus the nice -n 10 it runs under, as run_full_fm.sh's units (nice caps
# at 19).
# Test hooks (mag_pipeline/tests/test_read_arm.py): MEMINFO, SYSTEMD_RUN, SYSTEMCTL, PY, W.
set -euo pipefail
PRFBA=${PRFBA:-/home/freiburger/Documents/prFBA}
PY=${PY:-/home/freiburger/Documents/py_venv/bin/python}
HERE=$PRFBA/mag_pipeline/validation/length_study
SELF=$HERE/run_read_arm_fm.sh
W=${W:-$HERE/work/read_arm}
STUDY=${STUDY:-$HERE/work/full}
THREADS=${THREADS:-12}
SPLIT=${SPLIT:-4G}
UNIT=${UNIT:-lenstudy-readarm}
KEEP_FREE_GB=${KEEP_FREE_GB:-40}
MEMINFO=${MEMINFO:-/proc/meminfo}
SYSTEMD_RUN=${SYSTEMD_RUN:-systemd-run}
SYSTEMCTL=${SYSTEMCTL:-systemctl}
MAX_SPLIT_BP=4000000000
M=(-m mag_pipeline.validation.length_study.read_arm)

whole() { [[ $2 =~ ^[0-9]+$ ]] || { echo "$1=$2 is not a whole number" >&2; exit 2; }; }
whole THREADS "$THREADS"
whole KEEP_FREE_GB "$KEEP_FREE_GB"
[ -z "${MEM_CAP_GB:-}" ] || whole MEM_CAP_GB "$MEM_CAP_GB"
if [ "$THREADS" -gt 16 ] || [ "$THREADS" -lt 1 ]; then
    echo "THREADS=$THREADS: 1-16 on FM" >&2; exit 2
fi
if [ "$KEEP_FREE_GB" -lt 40 ]; then
    echo "KEEP_FREE_GB=$KEEP_FREE_GB < 40: FM must keep 40 GB free" >&2; exit 2
fi
sb=$(awk -v s="$SPLIT" 'BEGIN { u = toupper(s); m = 1      # minimap2 -I size -> bases
    if (u ~ /^[0-9]+(\.[0-9]+)?[KMG]?$/) {
        if (u ~ /K$/) m = 1e3; else if (u ~ /M$/) m = 1e6; else if (u ~ /G$/) m = 1e9
        sub(/[KMG]$/, "", u); printf "%.0f\n", u * m } else print "bad" }')
if [ "$sb" = bad ] || [ "$sb" -gt "$MAX_SPLIT_BP" ]; then
    echo "SPLIT=$SPLIT is not a minimap2 -I size <= 4G (DESIGN 11: no whole panel index on FM)" >&2
    exit 2
fi
if [ -z "${MEM_CAP_GB:-}" ]; then     # the -I part model x 1.5 (refdb.part_rss_gb)
    MEM_CAP_GB=$(cd "$PRFBA" && "$PY" -c "import math
from mag_pipeline import fragsearch as F, refdb as RD
print(math.ceil(1.5 * RD.part_rss_gb(F.size_bp('$SPLIT'), '$SPLIT')))")
fi

if [ "${1:-}" = "--stages" ]; then
    cd "$PRFBA"
    mkdir -p "$W"
    exec >> "$W/run.log" 2>&1
    stage() { echo "[$(date '+%F %T %Z')] $*"; }
    run() {     # run <stage> <command...>: logs the stage's start, then its end or failure
        local s=$1 rc=0
        shift
        stage "start: $s: $*"
        /usr/bin/time -v "$@" || rc=$?
        if [ "$rc" -ne 0 ]; then stage "failed: $s (exit $rc)"; exit "$rc"; fi
        stage "end: $s (exit 0)"
    }
    stage "read arm W=$W STUDY=$STUDY THREADS=$THREADS SPLIT=$SPLIT MEM_CAP_GB=$MEM_CAP_GB"
    uptime; free -g
    [ -s "$W/config.json" ] || run prepare "$PY" "${M[@]}" prepare --work "$W" --study "$STUDY"
    [ -s "$W/hits.paf.gz" ] || run map "$PY" "${M[@]}" map --work "$W" --threads "$THREADS" \
        --split-index "$SPLIT" --min-free-gb "$KEEP_FREE_GB" --expect-gb "$MEM_CAP_GB"
    [ -s "$W/cells.tsv.gz" ] || run score "$PY" "${M[@]}" score --work "$W"
    run report "$PY" "${M[@]}" report --work "$W"
    stage "done: $W/REPORT.md"
    exit 0
fi

if [ ! -s "$STUDY/report.json" ]; then
    echo "no $STUDY/report.json: the read arm mirrors the full study's common set" >&2; exit 1
fi
if "$SYSTEMCTL" --user is-active --quiet "$UNIT" 2>/dev/null; then
    echo "unit $UNIT is already active; not launching" >&2; exit 1
fi
echo "FM now: $(uptime)"
avail=$(awk '/^MemAvailable:/ {printf "%d", $2/1048576}' "$MEMINFO")
if [ -z "$avail" ] || [ "$avail" -lt $((KEEP_FREE_GB + MEM_CAP_GB)) ]; then
    echo "only ${avail:-?} GB available: the unit may use up to ${MEM_CAP_GB} GB and FM keeps ${KEEP_FREE_GB} GB free (needs $((KEEP_FREE_GB + MEM_CAP_GB)) GB); not launching" >&2
    exit 1
fi
cmd=("$SYSTEMD_RUN" --user --unit "$UNIT" --collect
     -p LimitNOFILE=1048576 -p Nice=10 -p MemoryMax="${MEM_CAP_GB}G" -p MemorySwapMax=0
     --working-directory "$PRFBA"
     -E PRFBA="$PRFBA" -E PY="$PY" -E W="$W" -E STUDY="$STUDY" -E THREADS="$THREADS"
     -E SPLIT="$SPLIT" -E KEEP_FREE_GB="$KEEP_FREE_GB" -E MEM_CAP_GB="$MEM_CAP_GB"
     nice -n 10 bash "$SELF" --stages)
if [ -n "${DRY_RUN:-}" ]; then
    printf '%q ' "${cmd[@]}"; echo
    exit 0
fi
mkdir -p "$W"
"${cmd[@]}"
echo "launched unit $UNIT (MemoryMax ${MEM_CAP_GB}G, ${avail} GB available at launch); log: $W/run.log; report: $W/REPORT.md"
