#!/usr/bin/env bash
# Launch the full step-7 length study on FM (frankensteinsmonster) as a transient systemd user
# unit, so it survives SSH drops and container replacement. NOT launched by its author: the
# orchestrator runs it. Stages: run_stages.sh (prepare, map-e1, search-e2, score, report).
#
#   bash mag_pipeline/validation/length_study/run_full_fm.sh          # from anywhere
#   journalctl --user -u lenstudy-full -f ; tail -f <W>/run.log       # follow it
#   systemctl --user stop lenstudy-full                               # stop it (resumable)
#
# Expected cost (scaled from the 2026-12-03 pilot: 30 genomes x 10 lengths, 87 targets, 4 threads):
#   prepare     ~2-3 min, < 4 GB (loads taxopy once for the ~254 panel genomes without a
#               benchmark_truth lineage; one mmap pass over the 4 GB V4 d100 hit records for
#               the excl_v4 variant, ~0.5-1 min)
#   map-e1      the long stage: 30,000 windows (276 Mbp) vs the 33 Gbp panel in ~9 parts of 4 Gbp;
#               ~1.5-4 h at 16 threads on a loaded FM; peak RSS ~30 GB by the pilot's model (0.4 +
#               7.2 GB per Gbp of part, fitted on 0.1 / 0.25 Gbp parts only); split-prefix temp
#               files a few GB under <W>/e1/; PAF ~0.1-0.5 GB gzipped
#   search-e2   21,000 windows >= 1 kb vs the panel sketch: ~5-15 min, ~2.5 GB
#   score       8 variants (E1; 7 for E2) x 30,000 windows of selection + PGFam scoring:
#               ~1-2.5 h, < 4 GB
#   report      < 2 min
#   total       ~3.5-7 h wall, peak ~30 GB expected, < 10 GB disk under <W>
# Memory: one number, MEM_CAP_GB (default 60), is both the unit's MemoryMax (swap off for the
# unit, so it fails instead of crawling) and the reservation: launch and map-e1 refuse to start
# unless MemAvailable >= MEM_CAP_GB + KEEP_FREE_GB (60 + 40 = 100 GB), so even at its cap the
# unit leaves FM the 40 GB it must keep free. On 2026-12-03 FM had 56-60 GB available at
# 2:20 PM CST and 102-111 GB at 3:00 PM CST. Also THREADS <= 16, SPLIT <= 4G, niceness 19 (the
# unit's -p Nice=10 plus the nice -n 10 below; nice caps at 19).
set -euo pipefail
PRFBA=/home/freiburger/Documents/prFBA
HERE=$PRFBA/mag_pipeline/validation/length_study
W=${W:-$HERE/work/full}
THREADS=${THREADS:-16}
SPLIT=${SPLIT:-4G}
UNIT=${UNIT:-lenstudy-full}
KEEP_FREE_GB=${KEEP_FREE_GB:-40}
MEM_CAP_GB=${MEM_CAP_GB:-60}
if [ "$THREADS" -gt 16 ]; then echo "THREADS=$THREADS > 16 (FM cap)" >&2; exit 2; fi
sb=$(awk -v s="$SPLIT" 'BEGIN { u = toupper(s); m = 1      # minimap2 -I size -> bases
    if (u ~ /^[0-9]+(\.[0-9]+)?[KMG]?$/) {
        if (u ~ /K$/) m = 1e3; else if (u ~ /M$/) m = 1e6; else if (u ~ /G$/) m = 1e9
        sub(/[KMG]$/, "", u); printf "%.0f\n", u * m } else print "bad" }')
if [ "$sb" = bad ] || [ "$sb" -gt 4000000000 ]; then
    echo "SPLIT=$SPLIT is not a minimap2 -I size <= 4G (DESIGN 11: no whole panel index on FM)" >&2
    exit 2
fi
echo "FM now: $(uptime)"; free -g | sed -n 1,2p
avail=$(awk '/MemAvailable/ {printf "%d", $2/1048576}' /proc/meminfo)
if [ "$avail" -lt $((KEEP_FREE_GB + MEM_CAP_GB)) ]; then
    echo "only ${avail} GB available: the unit may use up to ${MEM_CAP_GB} GB and FM keeps ${KEEP_FREE_GB} GB free; not launching" >&2
    exit 1
fi
mkdir -p "$W"
systemd-run --user --unit "$UNIT" --collect \
    -p LimitNOFILE=1048576 -p Nice=10 -p MemoryMax="${MEM_CAP_GB}G" -p MemorySwapMax=0 \
    --working-directory "$PRFBA" \
    -E W="$W" -E THREADS="$THREADS" -E SPLIT="$SPLIT" \
    -E KEEP_FREE_GB="$KEEP_FREE_GB" -E MEM_CAP_GB="$MEM_CAP_GB" \
    nice -n 10 bash "$HERE/run_stages.sh"
echo "launched unit $UNIT; log: $W/run.log; report: $W/REPORT.md"
