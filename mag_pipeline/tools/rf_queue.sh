#!/usr/bin/env bash
# Queue of refine-first lanes (tools/rf_lane.sh), one systemd user unit per sample (magp-rfL-<sample>), at most
# MAX_LANES at once. Andrew 2026-12-28: run the 37 merged samples, pinned to production's reference set.
#   rf_queue.sh QDIR
# QDIR/list.tsv: sample, run dir, hot_need_gb, root_need_gb, frag_need_gb (one row per sample, in start order).
# QDIR/lane.env: KEY=VALUE lines given to every lane (CODE, REFDB_GIDS, TARGETS_LIST, CLUSTER_EXTRA,
#   REUSE_ACCEPT_CODE, STEP8_OUT, ...); REUSE_FROM is runs/salterns_all/<sample>.combined_031.
# A lane starts only when (a) fewer than MAX_LANES (default 4, or QDIR/max_lanes) run, (b) MemAvailable >=
# START_MEM_GB (default 30; steps 7-8 have their own slot locks and memory wait in rf_lane.sh), (c) every disk keeps
# its reserve after the needs of the lanes already running (counted whole, as if none had written yet) and this
# one: /mnt/hot (RESERVE_HOT_GB, default 50; step 8 and later of every sample go there), / (RESERVE_ROOT_GB 30) and
# the disk of the sample's production step 7 (RESERVE_FRAG_GB 20). A lane that ends with rc != 0 writes QDIR/PAUSE:
# no new start until it is removed (the running lanes go on). QDIR/STOP: no new start; the queue exits when no lane
# runs. QDIR/queue.status gets one line per start and end; the queue exits 0 when every listed sample ended rc 0.
set -uo pipefail
QDIR=$(realpath "$1")
PRFBA=$HOME/Documents/prFBA
LANE=${LANE:-$PRFBA/mag_pipeline/tools/rf_lane.sh}
START_MEM_GB=${START_MEM_GB:-30}; RESERVE_HOT_GB=${RESERVE_HOT_GB:-50}; RESERVE_ROOT_GB=${RESERVE_ROOT_GB:-30}
RESERVE_FRAG_GB=${RESERVE_FRAG_GB:-20}
PROD_ROOT=${PROD_ROOT:-$PRFBA/mag_pipeline/runs/salterns_all}   # production runs: <PROD_ROOT>/<sample>.combined_031
ST=$QDIR/queue.status
log() { echo "[rf_queue $(date '+%F %T %Z')] $*" | tee -a "$ST"; }
free_gb() { df -BG --output=avail "$1" | tail -1 | tr -dc 0-9; }
fs_of() { df --output=target "$(readlink -f "$1")" | tail -1; }
unit() { echo "magp-rfL-$1"; }
declare -A RUNNING=()                       # sample -> "hot root fragfs frag"
mapfile -t ROWS < <(grep -v '^#' "$QDIR/list.tsv" | awk 'NF')
done_ok=0; failed=0; next=0
log "queue start: ${#ROWS[@]} samples, lane $LANE"
while :; do
  # finished lanes
  for s in "${!RUNNING[@]}"; do
    u=$(unit "$s")
    st=$(systemctl --user show -p ActiveState --value "$u" 2>/dev/null)
    case "$st" in active|activating|deactivating|reloading) continue ;; esac
    rc=$(systemctl --user show -p ExecMainStatus --value "$u" 2>/dev/null)
    res=$(systemctl --user show -p Result --value "$u" 2>/dev/null)
    unset "RUNNING[$s]"
    run_s=$(awk -F'\t' -v s="$s" '$1 == s {print $2}' "$QDIR/list.tsv")
    if [ "$rc" = 0 ] && [ "$res" = success ] && tail -1 "$run_s/logs/rf_lane.log" 2>/dev/null | grep -q '\] DONE$'; then
      done_ok=$((done_ok + 1)); log "done $s rc=0"
    else failed=$((failed + 1)); log "FAILED $s rc=$rc result=$res: PAUSE written (no new start)"; touch "$QDIR/PAUSE"; fi
    systemctl --user reset-failed "$u" 2>/dev/null
  done
  if [ $next -ge ${#ROWS[@]} ] || [ -e "$QDIR/STOP" ]; then
    [ ${#RUNNING[@]} -eq 0 ] && break
  elif [ ! -e "$QDIR/PAUSE" ]; then
    max=${MAX_LANES:-4}; [ -s "$QDIR/max_lanes" ] && max=$(tr -dc 0-9 < "$QDIR/max_lanes")
    if [ ${#RUNNING[@]} -lt "$max" ]; then
      IFS=$'\t' read -r s run hot root frag <<< "${ROWS[$next]}"
      prod=$PROD_ROOT/$s.combined_031
      ffs=$(fs_of "$prod/fragments" 2>/dev/null)
      if [ ! -d "$prod/fragments" ] || [ -z "$ffs" ]; then
        log "FAILED $s: no production step 7 at $prod/fragments: PAUSE written"; touch "$QDIR/PAUSE"; continue
      fi
      nh=$hot; nr=$root; nf=$frag
      for v in "${RUNNING[@]}"; do read -r h r f fr <<< "$v"
        nh=$((nh + h)); nr=$((nr + r)); [ "$f" = "$ffs" ] && nf=$((nf + fr)); done
      mem=$(awk '/MemAvailable/ {print int($2/1048576)}' /proc/meminfo)
      fh=$(free_gb /mnt/hot); fr_=$(free_gb /); ff=$(free_gb "$ffs")
      why=""
      [ "$mem" -lt "$START_MEM_GB" ] && why="memory ${mem} GB < ${START_MEM_GB}"
      [ $((fh - nh)) -lt "$RESERVE_HOT_GB" ] && why="${why:+$why; }/mnt/hot ${fh} GB free, needs ${nh} + ${RESERVE_HOT_GB}"
      [ $((fr_ - nr)) -lt "$RESERVE_ROOT_GB" ] && why="${why:+$why; }/ ${fr_} GB free, needs ${nr} + ${RESERVE_ROOT_GB}"
      [ $((ff - nf)) -lt "$RESERVE_FRAG_GB" ] && why="${why:+$why; }$ffs ${ff} GB free, needs ${nf} + ${RESERVE_FRAG_GB}"
      if [ -n "$why" ]; then
        [ "${lastwhy:-}" != "$s:$why" ] && log "waiting to start $s: $why"; lastwhy="$s:$why"
      else
        args=(--user --unit "$(unit "$s")" -p LimitNOFILE=1048576 --setenv=HOME="$HOME"
              --setenv=REUSE_FROM="$prod" --working-directory="$PRFBA")
        while IFS= read -r kv; do [ -n "$kv" ] && args+=(--setenv="$kv"); done < <(grep -v '^#' "$QDIR/lane.env" | awk 'NF')
        if systemd-run "${args[@]}" /usr/bin/bash "$LANE" "$run" > /dev/null 2>&1; then
          RUNNING[$s]="$hot $root $ffs $frag"; next=$((next + 1)); lastwhy=""
          log "start $s ($run; free hot ${fh} GB, / ${fr_} GB, $ffs ${ff} GB, memory ${mem} GB; running ${#RUNNING[@]})"
        else
          log "FAILED to start $s (systemd-run): PAUSE written"; touch "$QDIR/PAUSE"
        fi
      fi
    fi
  fi
  sleep "${POLL_S:-60}"
done
log "queue end: ${done_ok} done, ${failed} failed, $((${#ROWS[@]} - next)) not started"
[ $failed -eq 0 ] && [ $next -ge ${#ROWS[@]} ]
