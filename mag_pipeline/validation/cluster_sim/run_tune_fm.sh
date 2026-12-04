#!/bin/bash
# cluster_sim TUNING designs tune1-3 on FM (TUNING.md; README section 2, A7 (ii)), as ONE
# `systemd-run --user` unit under nice 10. For I = 1, 2, 3, in order:
#   sim prepare --work work/tuneI --tune I                    (skipped when config.json exists)
#   sim cluster --work work/tuneI --stop-after ani --threads 8 --split-index 4G
#               (cluster.run: pool, map (minimap2 -I 4G parts), tophits, ani (skani triangle))
#   sim tune    --work work/tuneI --threads 8   (6 k-means rules x seeds 1729-1733 + refset = 31
#               runs, no remapping; W/tune/<rule>/<seed>/, W/tune/results.json)
# Each step runs under /usr/bin/time -v and appends to work/tuneI/run.log; the unit's own
# progress goes to work/tune_fm.log. Every stage resumes: rerunning the launcher after a failure
# reuses the prepared designs, the stored stages (fingerprints) and the finished tune runs.
# No tune-select here: when all three designs are done, run (from ~/Documents/prFBA)
#   ~/Documents/py_venv/bin/python -m mag_pipeline.validation.cluster_sim.sim tune-select \
#     --works mag_pipeline/validation/cluster_sim/work/tune1 \
#             mag_pipeline/validation/cluster_sim/work/tune2 \
#             mag_pipeline/validation/cluster_sim/work/tune3 \
#     --out mag_pipeline/validation/cluster_sim/TUNE_DECISION.json
# Written 2026-12-03 8:04 PM CST (W6c-A2); not launched by its author: the orchestrator launches.
# Code freeze (enforced since the W6c-A review, 2026-12-03 ~10:15 PM CST; README section 3):
# prepare stamps TUNING.md and tune.py into config.json, and `sim tune` refuses a design whose
# stamps are not the current files (a design prepared before that review has no tune.py stamp:
# prepare it again in a new work dir). `sim tune` records cluster.py (up to its DEFAULT_RULE
# line), sim.py, score.py and the length study's scorer.py in results.json; tune-select refuses
# unless all three designs record the same code and it is the current code, and `sim
# preregister` refuses unless it still is. So do not edit those files, tune.py or TUNING.md
# from the first prepare to the sign-off (only cluster.DEFAULT_RULE, after the decision).
#
#   bash mag_pipeline/validation/cluster_sim/run_tune_fm.sh             # checks, starts the unit
#   DRY_RUN=1 bash mag_pipeline/validation/cluster_sim/run_tune_fm.sh   # writes the inner script
#                                                                       # and prints; starts nothing
#   journalctl --user -u magp-clustersim-tune -f ; tail -f <WORKROOT>/tune_fm.log
#
# Plans (sim prepare --tune I --plan-only, 2026-12-03 7:54-7:56 PM CST, scratch copies; seed key
# 'clustersim-v1|tune|I'; every design: 40 sources = 20 base + 8 confusable in 3 valid groups +
# 12 related; 300,000 read pairs + 3,000 fragments; 2 index parts of <= 4 Gbp per preset):
#   tune1: 16 phyla; related stratum 27 sources (22 V4 ok, 120,399 pairs); 1,813 targets,
#          5.988 Gbp; 58 excluded
#   tune2: 15 phyla; related 23 (20 V4 ok, 223,552 pairs); 1,800 targets, 5.999 Gbp; 65 excluded
#   tune3: 15 phyla; related 25 (17 V4 ok, 99,792 pairs); 1,816 targets, 5.997 Gbp; 149 excluded
#   Sources are disjoint from the full plan (its 120 sources, 364-genome exclusion union and
#   324 protected relatives: 688 genomes) and from each other.
# Estimates per design (extrapolated, not measured at this scale; README section 3):
#   prepare   ~1-4 min, ~3 GB RSS (plan-only 47-54 s and 2.74 GB; + simulating 300,000 pairs).
#   map       4 minimap2 index builds (2 sr + 2 map-ont parts) + 89 Mbp of reads and ~2.6 Mbp of
#             fragments: 0.23-0.69 h at 8 threads (cluster.MAP_RATES: index 52 s/Gbp, reads
#             0.72 s and contigs 1.6 s per Mbp per Gbp at 4 threads; lower bound x 1-3).
#             Peak RSS ~31.0 GB: cluster.map_need_gb('read_pair', 6e9, '4G', 90e6) = one 4-Gbp
#             part 0.4 + 7.2 x 4 = 29.2 GB (refdb.MAP_RESOURCES) + 1.8 GB read batch.
#   ani       skani triangle over the top-hit genomes (<= ~1,800, <= 6 Gbp): ~2-10 min; guard
#             cluster.ani_need_gb(6e9) = 3.5 GB (measured only up to 0.67 Gbp: extrapolated).
#   tune      31 runs: k selection on a <= 20,000-row subsample (<= 24 k values), the final fit,
#             consensus, the fragment table and score.py per run. Harness pilot (4,651
#             informative fragments, 4 threads): 0.9-9.5 s per run; pilot2's genome clustering
#             (24,000 informative, k grid 16-62) took 130 s. Here ~100,000-150,000 informative
#             fragments and k0 perhaps 50-150 (k-means cost grows with k): ~2-8 min per k-means
#             run, seconds for refset, so ~1-4 h per design; ~2-4 GB RSS (the PGFam sets of
#             every top-hit genome are loaded once).
#   disk      ~1-3 GB per design (FASTQ.gz, PAFs, 31 x ~5 MB of tune outputs) + 2-5 GB of
#             --split-prefix temp files while a read run is mapping (removed after the merge).
#   total     ~4-14 h for the three designs on a loaded FM (load ~60 on 64 threads today).
# Memory: MemoryMax = ceil(31.0 + 6) = 37G (cluster.launcher's margin), MemorySwapMax=0. The
# launcher refuses unless MemAvailable >= MemoryMax + 40 GB (the 40 GB FM keeps free) = 77 GB,
# and the unit checks the same before each design's mapping (cluster.run's own guard also
# runs). On 2026-12-03 FM showed 158-161 GB available (7:57-8:00 PM CST, load ~60 on 64).
# Orchestrator changes (2026-12-03, about 10:55 PM CST, before any tune design was prepared):
#   * PRFBA may be set, so the unit runs from a frozen code snapshot (tools/code_snapshot.sh;
#     its validation/cluster_sim/work links to the live work dir, so designs land there);
#     `sim tune` re-reads sim.py, score.py and scorer.py for each run's fingerprint, and a
#     snapshot keeps any live edit out of a running design.
#   * The maps run one at a time; each design's `sim tune` (CPU-bound, ~2-4 GB, 1-4 h) runs in
#     the background while the next design prepares and maps. Before each map the unit waits
#     (polling every 60 s, up to WAIT_MIN minutes) until MemAvailable >= the map's MemoryMax
#     share + 40 GB; on a timeout or a failed stage it starts no new design, waits for the tunes
#     already running and exits 1. MemoryMax = ceil(map peak + 6 + TUNE_GB x (designs - 1)).
#     Stopping the unit kills every running tune (one cgroup); a relaunch resumes each stage.
#   * The inner script is named after the unit, so a relaunch never rewrites a script that
#     another unit's bash is still reading.
set -euo pipefail
PRFBA=${PRFBA:-/home/freiburger/Documents/prFBA}
PY=/home/freiburger/Documents/py_venv/bin/python
HERE=$PRFBA/mag_pipeline/validation/cluster_sim
WORKROOT=${WORKROOT:-$HERE/work}
THREADS=${THREADS:-8}
SPLIT=${SPLIT:-4G}
DESIGNS=${DESIGNS:-"1 2 3"}
UNIT=${UNIT:-magp-clustersim-tune}
KEEP_FREE_GB=40
DRY_RUN=${DRY_RUN:-0}
TUNE_GB=${TUNE_GB:-4}
WAIT_MIN=${WAIT_MIN:-180}
cd "$PRFBA"

if [ ! -f "$HERE/TUNING.md" ]; then
  echo "no $HERE/TUNING.md: the tuning rule must exist before any tune design"; exit 2
fi
if [ "$SPLIT" != "4G" ]; then
  echo "note: --split-index $SPLIT; the memory model below assumes the part size given"
fi
# MemoryMax from cluster.map_need_gb for the read run (6 Gbp of targets in -I parts: one part
# resident; 300,000 pairs x 300 bp), plus 6 GB as in cluster.launcher
PEAK_GB=$(OMP_NUM_THREADS=1 "$PY" -c "
from mag_pipeline import cluster as CL
print(CL.map_need_gb('read_pair', 6.0e9, '$SPLIT', 300000 * 300))")
NDES=$(wc -w <<< "$DESIGNS")
MAP_GB=$(awk -v p="$PEAK_GB" 'BEGIN { m = int(p + 6); if (m < p + 6) m++; print m }')
MEMMAX_GB=$(awk -v p="$PEAK_GB" -v t="$TUNE_GB" -v n="$NDES" \
  'BEGIN { x = p + 6 + t * (n - 1); m = int(x); if (m < x) m++; print m }')
NEED_GB=$((MEMMAX_GB + KEEP_FREE_GB))
MAP_NEED_GB=$((MAP_GB + KEEP_FREE_GB))
AVAIL=$(awk '/^MemAvailable:/ {print int($2/1048576)}' /proc/meminfo)
echo "FM now: $(uptime)"
echo "MemAvailable $AVAIL GB; mapping peak ~$PEAK_GB GB + $((NDES - 1)) background tunes x $TUNE_GB GB -> MemoryMax ${MEMMAX_GB}G; needs $NEED_GB GB (each map: $MAP_NEED_GB GB available)"
if [ "$AVAIL" -lt "$NEED_GB" ]; then
  echo "only $AVAIL GB available (< $NEED_GB = MemoryMax $MEMMAX_GB + $KEEP_FREE_GB kept free):"
  echo "not launching; wait for FM to free memory"
  exit 1
fi
if systemctl --user is-active --quiet "$UNIT"; then
  echo "unit $UNIT is already running"; exit 1
fi
mkdir -p "$WORKROOT"
INNER="$WORKROOT/run_tune_fm.$UNIT.inner.sh"
cat > "$INNER" <<EOF
#!/bin/bash
# generated by run_tune_fm.sh on $(date '+%Y-%m-%d %-I:%M %p %Z'); runs inside unit $UNIT
set -uo pipefail
cd $PRFBA
export OMP_NUM_THREADS=$THREADS OPENBLAS_NUM_THREADS=$THREADS MKL_NUM_THREADS=$THREADS
SIM="/usr/bin/time -v $PY -m mag_pipeline.validation.cluster_sim.sim"
say() { echo "[\$(date '+%F %T %Z')] \$*"; }
step() {            # step <design log> <label> <command...>: /usr/bin/time -v, appended to run.log
  local log=\$1 label=\$2; shift 2
  say "\$label" | tee -a "\$log"
  "\$@" >> "\$log" 2>&1
  local rc=\$?
  say "\$label: exit \$rc" | tee -a "\$log"
  return \$rc
}
say "start: designs $DESIGNS, threads $THREADS, -I $SPLIT, MemoryMax ${MEMMAX_GB}G (map $MAP_GB GB + background tunes), code from $PRFBA"
FAIL=0
PIDS=""
for I in $DESIGNS; do
  W=$WORKROOT/tune\$I
  mkdir -p "\$W"
  L=\$W/run.log
  if [ ! -f "\$W/config.json" ]; then
    step "\$L" "tune\$I: prepare --tune \$I" \$SIM prepare --work "\$W" --tune "\$I" || { FAIL=1; break; }
  else
    say "tune\$I: config.json exists, prepare skipped" | tee -a "\$L"
  fi
  waited=0
  while :; do
    a=\$(awk '/^MemAvailable:/ {print int(\$2/1048576)}' /proc/meminfo)
    [ "\$a" -ge $MAP_NEED_GB ] && break
    if [ "\$waited" -ge $WAIT_MIN ]; then
      say "tune\$I: only \$a GB available after $WAIT_MIN min (< $MAP_NEED_GB): no new design started" | tee -a "\$L"
      FAIL=1; break 2
    fi
    [ "\$waited" -eq 0 ] && say "tune\$I: \$a GB available (< $MAP_NEED_GB): waiting" | tee -a "\$L"
    sleep 60; waited=\$((waited + 1))
  done
  say "tune\$I: \$a GB available before mapping (waited \$waited min)" | tee -a "\$L"
  step "\$L" "tune\$I: cluster --stop-after ani" \$SIM cluster --work "\$W" --stop-after ani \\
      --threads $THREADS --split-index $SPLIT || { FAIL=1; break; }
  step "\$L" "tune\$I: tune" \$SIM tune --work "\$W" --threads $THREADS &
  PIDS="\$PIDS \$!"
  say "tune\$I: tune started in the background (pid \$!)"
done
for p in \$PIDS; do
  wait "\$p" || FAIL=1
done
if [ "\$FAIL" != 0 ]; then
  say "stopped with a failure or a memory timeout (see each design's run.log)"
  exit 1
fi
say "done: designs $DESIGNS; next (not run here): sim tune-select --works $WORKROOT/tune1 $WORKROOT/tune2 $WORKROOT/tune3 --out $HERE/TUNE_DECISION.json"
EOF
chmod +x "$INNER"
bash -n "$INNER"
CMD=(systemd-run --user --unit="$UNIT" --collect --nice=10 -p LimitNOFILE=1048576
     -p MemoryMax="${MEMMAX_GB}G" -p MemorySwapMax=0 --working-directory="$PRFBA"
     bash -c "bash $INNER >> $WORKROOT/tune_fm.log 2>&1")
if [ "$DRY_RUN" != "0" ]; then
  echo "DRY_RUN: wrote $INNER; would run:"
  printf ' %q' "${CMD[@]}"; echo
  exit 0
fi
"${CMD[@]}"
echo "started $UNIT; follow: journalctl --user -u $UNIT -f ; tail -f $WORKROOT/tune_fm.log"
echo "results: $WORKROOT/tune{1,2,3}/tune/results.json; then sim tune-select (see the header)"
