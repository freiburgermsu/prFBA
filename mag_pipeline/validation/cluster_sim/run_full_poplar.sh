#!/bin/bash
# cluster_sim FULL run, poplar variant (recommended): minimap2 runs on poplar through
# refdb.poplar_script jobs; prepare, top hits, clustering, consensus and scoring stay on FM.
# Written 2026-12-03 (W6b); not launched by its author. The orchestrator runs the stages in order:
#
#   bash run_full_poplar.sh a        FM unit (light): prepare + cluster --stop-after pool
#   bash run_full_poplar.sh b        poplar launchers (refdb.poplar_script) written and started
#   bash run_full_poplar.sh status   state of the two poplar jobs
#   bash run_full_poplar.sh c        fetch the finished PAFs; FM unit: cluster --from-poplar, score
#
# Stage b writes W/poplar/clustersim_full_{reads,contigs}.sh through `sim poplar-jobs`, which
# first checks that refdb.targets(<targets.txt gids>) are exactly targets.txt (same files, same
# order) and records the queries' sha256; stage c refuses if a query changed or a job has no
# done.json. Each launcher checks `ssh -O check poplar`, poplar's available memory (>= ~240 GB)
# and our magp_* tmux jobs (< 5), rsyncs the target FASTAs (shared copy under
# /scratch1/afreiburger/magp_refdb/refdb; the second launcher finds them there), minimap2 2.28 and
# the query, and starts `nice -n 10` minimap2 -t 32 -I 4G --split-prefix in tmux (magp_<job>),
# with the same target stream, flags and partition as FM (pilot check: the job body run locally
# gave PAFs identical to FM's map stage, README section 4). The import (cluster --from-poplar)
# checks the CMD line's preset, flags and --split-prefix, the minimap2 version, that the job's
# minimap2 run mapped exactly the pool's query count, the job's targets.json (fetched with the
# PAF: same targets digest and gid order as targets.txt, else refused), query order and
# lengths, and that every hit genome is in targets.txt.
#
# Estimates, extrapolated from the pilot and refdb.MAP_RESOURCES (not measured at full scale;
# plan 2026-12-03 17:45 CST, design A1-A6: 120 sources, 9,633 targets, 32.00 Gbp, 8 parts of
# 4 Gbp per preset; nothing runs before PREREGISTRATION.json exists, README section 2 A6):
#   a: ~5-10 min, <= 8 GB RSS on FM (prepare), queries ~0.2 GB (reads, gz) + 20 MB (contigs).
#   b: first rsync ~32 GB of panel FASTAs to /scratch1 (once; ~10-60 min over the link), then
#      2 jobs x 32 threads (64 of poplar's 336; 2 of our 5 slots): reads (sr) and contigs
#      (map-ont), each 8 index builds (~3-6 min on loaded poplar) + mapping: ~1-2 h each,
#      concurrent. RAM ~30-35 GB per job (one 4-Gbp part at a time). Disk on /scratch1: the
#      32 GB target copy + split temp (reads: ~5-25 GB until the merge) + PAFs (~1-6 GB gz).
#   c: fetch ~1-6 GB; FM unit ~20-60 min, <= 8 GB RSS (PAF parse ~50k lines/s, clustering of
#      ~0.5-1 M informative fragments, score).
set -euo pipefail
PRFBA=/home/freiburger/Documents/prFBA
PY=/home/freiburger/Documents/py_venv/bin/python
HERE=$PRFBA/mag_pipeline/validation/cluster_sim
WORK=${WORK:-$HERE/work/full}
TAG=${TAG:-full}
SIM="$PY -m mag_pipeline.validation.cluster_sim.sim"
UNIT=${UNIT:-magp-clustersim-full}
# A6: the full design must be pre-registered (sim preregister = the sign-off) before anything
# is prepared; prepare itself refuses on any difference from the record.
if [ ! -f "$HERE/PREREGISTRATION.json" ]; then
  echo "no $HERE/PREREGISTRATION.json: the full design is not signed off (README section 2, A6)."
  echo "After sign-off: $PY -m mag_pipeline.validation.cluster_sim.sim preregister"
  exit 2
fi

unit() {   # unit NAME MEMMAX_GB COMMAND...: a nice'd systemd-run --user unit logging to WORK
  local name=$1 mem=$2; shift 2
  if systemctl --user is-active --quiet "$name"; then echo "unit $name is already running"; exit 1; fi
  mkdir -p "$WORK"
  systemd-run --user --unit="$name" --collect -p LimitNOFILE=1048576 -p Nice=10 \
    -p MemoryMax="${mem}G" -p MemorySwapMax=0 --working-directory="$PRFBA" \
    bash -c "set -euo pipefail; export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4; { $*; } >> $WORK/$name.log 2>&1"
  echo "started $name; log $WORK/$name.log"
}

jobs_tsv() {   # name, remote job dir, local out dir of each job in W/poplar/jobs.json
  $PY -c "import json,sys; J=json.load(open('$WORK/poplar/jobs.json'))
for k, j in J['jobs'].items(): print(j['name'], j['remote_job'], j['local_out'], sep='\t')"
}

case "${1:-}" in
  a)
    avail=$(free -g | awk '/^Mem:/{print $7}')
    [ "$avail" -ge 64 ] || { echo "FM has $avail GB available (< 64 = MemoryMax 24 + 40 kept free)"; exit 1; }
    unit "$UNIT-a" 24 "[ -f $WORK/config.json ] || $SIM prepare --work $WORK; $SIM cluster --work $WORK --threads 4 --stop-after pool"
    ;;
  b)
    [ -f "$WORK/run/clusters/work/stopped_after_pool.json" ] || { echo "run stage a first"; exit 1; }
    ssh -O check poplar || { echo "no ssh master to poplar (ssh -O check poplar failed)"; exit 1; }
    ssh poplar 'uptime; free -g | head -2'
    $SIM poplar-jobs --work "$WORK" --threads 32 --index-size 4G --tag "$TAG"
    for k in reads contigs; do       # sequential: the first launcher rsyncs the shared targets
      s="$WORK/poplar/clustersim_${TAG}_$k.sh"
      [ -f "$s" ] && bash "$s"
    done
    ;;
  status)
    ssh -O check poplar || exit 1
    mapfile -t JOBS < <(jobs_tsv)
    for line in "${JOBS[@]}"; do
      IFS=$'\t' read -r name rjob lout <<< "$line"
      echo "== $name ($rjob)"
      ssh -n poplar "tmux has-session -t magp_$name 2>/dev/null && echo running || echo 'no tmux session'; \
                     tail -n 3 $rjob/run.log 2>/dev/null; cat $rjob/done.json 2>/dev/null || true"
    done
    ;;
  c)
    ssh -O check poplar || { echo "no ssh master to poplar"; exit 1; }
    mapfile -t JOBS < <(jobs_tsv)
    [ "${#JOBS[@]}" -gt 0 ] || { echo "no jobs in $WORK/poplar/jobs.json"; exit 1; }
    for line in "${JOBS[@]}"; do
      IFS=$'\t' read -r name rjob lout <<< "$line"
      ssh -n poplar "test -f $rjob/done.json" || { echo "$name is not done ($rjob/done.json missing)"; exit 1; }
    done
    for line in "${JOBS[@]}"; do
      IFS=$'\t' read -r name rjob lout <<< "$line"
      mkdir -p "$lout"
      rsync -a "poplar:$rjob/hits.paf.gz" "poplar:$rjob/done.json" "poplar:$rjob/minimap2.log" \
            "poplar:$rjob/minimap2.version" "poplar:$rjob/targets.json" "$lout/"
      echo "fetched $name into $lout"
    done
    avail=$(free -g | awk '/^Mem:/{print $7}')
    [ "$avail" -ge 64 ] || { echo "FM has $avail GB available (< 64 = MemoryMax 24 + 40 kept free)"; exit 1; }
    unit "$UNIT-c" 24 "$SIM cluster --work $WORK --threads 4 --from-poplar && $SIM score --work $WORK"
    echo "after the unit: $WORK/score.json, $WORK/REPORT.md; remove the poplar job dirs when done"
    ;;
  *)
    sed -n '2,10p' "$0"; exit 2 ;;
esac
