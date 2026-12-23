#!/usr/bin/env bash
# One scoring lane for the fresh samples. Tasks, in this order, each done once (claim = mkdir) and one at a time per
# sample (lock dir): P = production's raw sets + DAS picks; Q = after the sample's three _Q sets exist, everything not
# yet scored; G = GUNC on the bins below 50% completeness (the P and Q passes run GUNC at >= 50 only, as rebin_multi did).
# P and Q: bins_fresh.py -> cm2_fresh.sh -> gunc_fresh.sh. Exits when every task is done or its binner failed.
# A task starts only with 1-min load <= 70 and >= 45 GB MemAvailable. usage: score_lane_fresh.sh LANE THREADS S...
set -uo pipefail
LANE=$1; TH=$2; shift 2
C=$(dirname "$(readlink -f "$0")"); M=$HOME/magp_refine_first/multi; K=$M/claims; mkdir -p $K; PY=$HOME/Documents/py_venv/bin/python
say(){ echo "$(date '+%F %T %Z') $LANE $*"; }
roomy(){ until awk "{exit !(\$1<=70)}" /proc/loadavg && [ "$(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo)" -ge 45 ]; do sleep 30; done; }
ready(){ # TASK S -> 0 ready, 1 not yet, 2 never
  case $1 in
    P) [ -s $M/$2/prep_info.json ] && [ -s $M/$2/eval/das_validation.json ];;
    Q) ls $M/$2/logs/FAILED_* > /dev/null 2>&1 && return 2
       [ -e $K/P_$2/done ] && [ -s $M/$2/c2b/mb1500_Q.tsv ] && [ -s $M/$2/c2b/mx1000_Q.tsv ] && [ -s $M/$2/c2b/cc1000_Q.tsv ];;
    G) ls $M/$2/logs/FAILED_* > /dev/null 2>&1 && return 2
       [ -e $K/Q_$2/done ];;
  esac
}
run(){ # TASK S
  local T=$1 S=$2 t0 rc=0; t0=$(date +%s); say "start $T $S"
  if [ $T = G ]; then roomy; bash $C/gunc_fresh.sh $S $TH 0 || rc=1
  else
    roomy; $PY -I $C/bins_fresh.py $S && bash $C/cm2_fresh.sh $S $TH && { roomy; bash $C/gunc_fresh.sh $S $TH 50; } || rc=1
  fi
  say "end $T $S rc=$rc wall=$(( $(date +%s)-t0 ))s"
  [ $rc -eq 0 ] && touch $K/${T}_$S/done || touch $K/${T}_$S/failed
}
while true; do
  left=0; did=0
  for T in P Q G; do for S in "$@"; do
    [ -e $K/${T}_$S ] && continue
    ready $T $S; r=$?
    [ $r -eq 2 ] && continue
    [ -e $K/P_$S/failed ] || [ -e $K/Q_$S/failed ] && continue
    left=1
    [ $r -eq 0 ] || continue
    mkdir $K/lock_$S 2>/dev/null || continue
    if mkdir $K/${T}_$S 2>/dev/null; then run $T $S; did=1; fi
    rmdir $K/lock_$S
    [ $did -eq 1 ] && break 2
  done; done
  [ $left -eq 0 ] && break
  [ $did -eq 0 ] && sleep 30
done
say "lane done"
