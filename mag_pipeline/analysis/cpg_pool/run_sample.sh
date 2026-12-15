#!/bin/bash
# Pool QC and clearinghouse for one production run's greedy build (README.md). Run as a systemd-run --user unit.
#   run_sample.sh <run dir> <cpg_algos --half all build dir> <shadow dir> [threads]
# Reads the run (step 8's clusters/work/tophits.npz) and the build; writes only under <shadow>.
# CPU only (CheckM2, GUNC, sylph have no GPU path). Memory at production scale is NOT measured yet: the pilot (2 M
# fragments) peaked at 9.1 GB in cluster-pool, but shadow, cluster-pool and clearinghouse each hold Python lists over
# every fragment (SF2_A_H2O: about 28 M). Measure on the first attended run (R2_C_D2) before the others.
# Start only after the lane is done with the run: /mnt/hot/magp_s78/lane.status shows '<S>: rc=0' (owner, 12-11).
# Launch: CAP_GB=<n> systemd-run --user -p MemoryMax=<n>G -E CAP_GB=<n> ... run_sample.sh ...; set n from R2_C_D2's peak.
set -euo pipefail
R=$(realpath -s "$1"); B=$(realpath "$2"); S=$(realpath -m "$3"); T=${4:-12}
SAMPLE=$(basename "$R"); SAMPLE=${SAMPLE%%.*}
PYQ=/home/freiburger/Documents/py_venv/bin/python
LS=/mnt/hot/magp_s78/lane.status
# lines look like "[2026-12-11 10:28:17 CST] R2_C_D2: start (...)"; the last line for the sample must be its rc=0
if [ -f "$LS" ] && grep -qE "(^|\] )$SAMPLE: " "$LS"; then
  LAST=$(grep -E "(^|\] )$SAMPLE: " "$LS" | tail -1)
  case "$LAST" in *"$SAMPLE: rc=0"*) ;; *) echo "refused: the lane is not done with $SAMPLE ($LAST)"; exit 3;; esac
fi
if grep -q "verify: FAILED" "/mnt/hot/magp_s78/$SAMPLE.out" 2>/dev/null; then echo "refused: lane verify FAILED for $SAMPLE"; exit 3; fi
# memory (owner, 12-11): the unit runs with MemoryMax=${CAP_GB}G; start only if MemAvailable covers the cap + 20 GB, plus
# STEP8_GB (default 50) when the lane's current run is in step 8 or waiting to start it ("step 8 to top hits" or "waiting for memory" in /mnt/hot/magp_s78/<S>.out; the wait added 12-14: the lane then needs 67 GB and a pool step must not take it first). 50 is the owner's
# estimate for SF2_A_H2O at -p 0.2 (12-11 ~2:55 PM CST; measured minimap2 peaks: SF2 -p 0.5 42.7 GB, SF2 -N 1000 pilot 46.9 GB,
# R2_C_D2 -p 0.2 39.4 GB); it replaced 47 and is used for every run
# CAP_GB scales with the run's pool (owner, 12-11: per-fragment Python lists): given CAP_BASE_GB and CAP_PER_M_GB
# (fitted from measured runs: pilot 2.0 M pairs -> 9.1 GB peak; then R2_C_D2; then a mid-size run before SF2_A_H2O),
# the minimum cap is base + per_M x reads.n_pool / 1e6 (clusters/work/pool.json); a CAP_GB below it is refused.
NPOOL=$($PYQ -c "import json,sys; print(json.load(open(sys.argv[1]))['reads']['n_pool'])" "$R/clusters/work/pool.json")
if [ -n "${CAP_BASE_GB:-}" ] && [ -n "${CAP_PER_M_GB:-}" ]; then
  MINCAP=$($PYQ -c "import math,sys; print(math.ceil(float(sys.argv[1]) + float(sys.argv[2]) * int(sys.argv[3]) / 1e6))" "$CAP_BASE_GB" "$CAP_PER_M_GB" "$NPOOL")
  CAP_GB=${CAP_GB:-$MINCAP}
  if [ "$CAP_GB" -lt "$MINCAP" ]; then echo "refused: CAP_GB $CAP_GB < $MINCAP for a pool of $NPOOL pairs"; exit 4; fi
fi
: "${CAP_GB:?set CAP_GB to the MemoryMax of the unit in GB (systemd-run --user -p MemoryMax=NG), or CAP_BASE_GB and CAP_PER_M_GB}"
echo "pool: $NPOOL read pairs; cap $CAP_GB GB"
NEED=$((CAP_GB + 20)); STEP8_GB=${STEP8_GB:-50}
CUR=""
[ -f "$LS" ] && CUR=$(grep -E "\] [A-Za-z0-9_]+: start" "$LS" | tail -1 | sed -E 's/^\[[^]]*\] ([^:]+): start.*/\1/')
if [ -n "$CUR" ]; then
  CLAST=$(grep -E "(^|\] )$CUR: " "$LS" | tail -1)
  case "$CLAST" in *": rc="*) ;; *) grep -qE "step 8 to top hits|waiting for memory" "/mnt/hot/magp_s78/$CUR.out" 2>/dev/null && NEED=$((NEED + STEP8_GB));; esac
fi
AVAIL=$(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo)
if [ "$AVAIL" -lt "$NEED" ]; then echo "refused: MemAvailable ${AVAIL} GB < ${NEED} GB (cap ${CAP_GB} + 20 floor${CUR:+, lane run $CUR})"; exit 4; fi
echo "memory: MemAvailable ${AVAIL} GB >= ${NEED} GB (cap ${CAP_GB} GB)"
PY=/home/freiburger/Documents/py_venv/bin/python
export MAGP_CACHE=/home/freiburger/Documents/prFBA/mag_pipeline/cache
cd /home/freiburger/Documents/prFBA-taxfold
nice -n 10 $PY -m mag_pipeline.cpg_pool shadow --run-dir "$R" --build "$B" --tophits "$R/clusters/work/tophits.npz" --shadow "$S"
cd /home/freiburger/Documents/prFBA          # main's stages, unchanged
/usr/bin/time -v -o "$S/time_pool.txt" nice -n 10 $PY -m mag_pipeline cluster-pool --run-dir "$S" --clusters-subdir clusters --threads "$T"
/usr/bin/time -v -o "$S/time_clearinghouse.txt" nice -n 10 $PY -m mag_pipeline clearinghouse local --run-dir "$S" --threads "$T"
echo "contig search pending: $S/clearinghouse/contigs/run_skani.sh (poplar), then clearinghouse summarize --run-dir $S"
