#!/usr/bin/env bash
# Queue of refine-first lanes (tools/rf_lane.sh), one systemd user unit per sample (magp-rfL-<sample>), at most
# MAX_LANES at once. Andrew 2026-12-28: run the 37 merged samples, pinned to production's reference set.
#   rf_queue.sh QDIR
# QDIR/list.tsv: sample, run dir, step8_dirs, step8_need_gb, root_need_gb, frag_need_gb (one row per sample, in start
#   order). step8_dirs: comma-separated candidates for the lane's STEP8_OUT (its clusters/, greedy/, pool/,
#   clearinghouse/ and step-6 read work), the first with room is taken (recorded in QDIR/step8_dir.<sample>);
#   step 7 goes beside production's step 7 (hard links), the run directory under runs/ (on /).
# QDIR/lane.env: KEY=VALUE lines given to every lane (CODE, REFDB_GIDS, TARGETS_LIST, CLUSTER_EXTRA,
#   REUSE_ACCEPT_CODE, ...); REUSE_FROM is <PROD_ROOT>/<sample>.combined_031.
# Rows start in list order, a row that is not ready yet (0) being passed over. A lane starts only when (0) its merged
# run is built (merge.json) and production's step-7 labels of the sample are
# corrected (synth/header_fix.json of an apply pass; REQUIRE_HEADER_FIX=0 skips this), (a) fewer than MAX_LANES
# (default 4, or QDIR/max_lanes) run, (b) MemAvailable >= START_MEM_GB (default 30; steps 7-8 have their own slot
# locks and memory wait in rf_lane.sh), (c) every disk keeps its reserve after the needs of the lanes already running
# (counted whole, as if none had written yet) and this one's: /mnt/hot RESERVE_HOT_GB (default 50), / RESERVE_ROOT_GB
# (60: every session's home), any other RESERVE_OTHER_GB (40). A lane that ends with rc != 0 (or without its DONE line) writes QDIR/PAUSE: no new start until it is removed (the running lanes
# go on). QDIR/STOP: no new start; the queue exits when no lane runs. Restartable: a row whose unit is running is
# taken over, one whose lane log ends in DONE counts as done. QDIR/queue.status gets one line per start and end; the
# queue exits 0 when every listed sample ended rc 0.
set -uo pipefail
QDIR=$(realpath "$1")
PRFBA=$HOME/Documents/prFBA
LANE=${LANE:-$PRFBA/mag_pipeline/tools/rf_lane.sh}
START_MEM_GB=${START_MEM_GB:-30}; RESERVE_HOT_GB=${RESERVE_HOT_GB:-50}; RESERVE_ROOT_GB=${RESERVE_ROOT_GB:-60}
RESERVE_OTHER_GB=${RESERVE_OTHER_GB:-40}
PROD_ROOT=${PROD_ROOT:-$PRFBA/mag_pipeline/runs/salterns_all}   # production runs: <PROD_ROOT>/<sample>.combined_031
ST=$QDIR/queue.status
log() { echo "[rf_queue $(date '+%F %T %Z')] $*" | tee -a "$ST"; }
free_gb() { df -BG --output=avail "$1" | tail -1 | tr -dc 0-9; }
fs_of() { df --output=target "$(readlink -f "$1")" | tail -1; }
unit() { echo "magp-rfL-$1"; }
reserve() { case "$1" in /mnt/hot) echo "$RESERVE_HOT_GB" ;; /) echo "$RESERVE_ROOT_GB" ;; *) echo "$RESERVE_OTHER_GB" ;; esac; }
lane_done() { tail -1 "$1/logs/rf_lane.log" 2>/dev/null | grep -q '\] DONE$'; }
declare -A RUNNING=()                       # sample -> "s8fs s8need rootneed fragfs fragneed"
mapfile -t ROWS < <(grep -v '^#' "$QDIR/list.tsv" | awk 'NF')
done_ok=0; failed=0; declare -A HANDLED=()       # row index -> started, taken over or done before
# bash reads a script while it runs it: the lanes run a frozen copy, so an edit to tools/rf_lane.sh cannot reach them
[ -e "$QDIR/rf_lane.sh" ] || cp -p "$LANE" "$QDIR/rf_lane.sh"
LANE=$QDIR/rf_lane.sh
log "queue start: ${#ROWS[@]} samples, lane $LANE ($(sha256sum "$LANE" | cut -c1-12))"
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
    if [ "$rc" = 0 ] && [ "$res" = success ] && lane_done "$run_s"; then
      done_ok=$((done_ok + 1)); log "done $s rc=0"
    else failed=$((failed + 1)); log "FAILED $s rc=$rc result=$res: PAUSE written (no new start)"; touch "$QDIR/PAUSE"; fi
    systemctl --user reset-failed "$u" 2>/dev/null
  done
  if [ ${#HANDLED[@]} -ge ${#ROWS[@]} ] || [ -e "$QDIR/STOP" ]; then
    [ ${#RUNNING[@]} -eq 0 ] && break
  elif [ ! -e "$QDIR/PAUSE" ]; then
    max=${MAX_LANES:-4}; [ -s "$QDIR/max_lanes" ] && max=$(tr -dc 0-9 < "$QDIR/max_lanes")
    cand=""; notready=0
    for ((i = 0; i < ${#ROWS[@]}; i++)); do  # the first row, in list order, that is ready to start
      [ -n "${HANDLED[$i]:-}" ] && continue
      IFS=$'\t' read -r s run s8dirs s8 root frag <<< "${ROWS[$i]}"
      prod=$PROD_ROOT/$s.combined_031
      ffs=$(fs_of "$prod/fragments" 2>/dev/null)
      if [ ! -d "$prod/fragments" ] || [ -z "$ffs" ]; then
        HANDLED[$i]=bad; failed=$((failed + 1))
        log "FAILED $s: no production step 7 at $prod/fragments: PAUSE written"; touch "$QDIR/PAUSE"; break
      fi
      if lane_done "$run"; then
        HANDLED[$i]=done; done_ok=$((done_ok + 1)); log "done $s (finished before this queue)"; continue
      fi
      st=$(systemctl --user show -p ActiveState --value "$(unit "$s")" 2>/dev/null)
      if [ "$st" = active ] || [ "$st" = activating ]; then
        d=$(cat "$QDIR/step8_dir.$s" 2>/dev/null); f8=$(fs_of "${d:-/}" 2>/dev/null)
        RUNNING[$s]="${f8:-/} $s8 $root $ffs $frag"; HANDLED[$i]=run; log "taken over $s (unit running)"; continue
      fi
      nr=""
      [ -s "$run/merge.json" ] || nr="merged run not built yet"
      if [ "${REQUIRE_HEADER_FIX:-1}" = 1 ] && ! grep -q '"pass": "apply"' "$(readlink -f "$prod/fragments")/synth/header_fix.json" 2>/dev/null; then
        nr="${nr:+$nr; }step-7 labels not corrected yet"
      fi
      if [ -n "$nr" ]; then notready=$((notready + 1)); continue; fi
      cand=$i; break
    done
    if [ -z "$cand" ]; then
      w="no row ready to start ($notready waiting for their merged run or label correction)"
      [ "$notready" -gt 0 ] && [ "${lastwhy:-}" != "$w" ] && log "$w"; lastwhy=$w
    elif [ ${#RUNNING[@]} -lt "$max" ]; then
      IFS=$'\t' read -r s run s8dirs s8 root frag <<< "${ROWS[$cand]}"
      prod=$PROD_ROOT/$s.combined_031
      ffs=$(fs_of "$prod/fragments" 2>/dev/null)
      declare -A need=()                    # GB the running lanes may still write, per file system
      for v in "${RUNNING[@]}"; do read -r a1 a2 a3 a4 a5 <<< "$v"
        need[$a1]=$(( ${need[$a1]:-0} + a2 )); need[/]=$(( ${need[/]:-0} + a3 )); need[$a4]=$(( ${need[$a4]:-0} + a5 ))
      done
      need[/]=$(( ${need[/]:-0} + root )); need[$ffs]=$(( ${need[$ffs]:-0} + frag ))
      mem=$(awk '/MemAvailable/ {print int($2/1048576)}' /proc/meminfo)
      why=""; freeinfo=""
      [ "$mem" -lt "$START_MEM_GB" ] && why="memory ${mem} GB < ${START_MEM_GB}"
      for f in "${!need[@]}"; do
        fg=$(free_gb "$f"); rs=$(reserve "$f"); freeinfo="$freeinfo $f ${fg} GB"
        [ $((fg - ${need[$f]})) -lt "$rs" ] && why="${why:+$why; }$f ${fg} GB free, needs ${need[$f]} + ${rs}"
      done
      s8dir=""; s8fs=""                     # the first step-8 candidate with room for this lane's steps 8+
      IFS=, read -ra cands <<< "$s8dirs"
      for d in "${cands[@]}"; do
        mkdir -p "$d" 2>/dev/null || continue
        f=$(fs_of "$d" 2>/dev/null); [ -n "$f" ] || continue
        fg=$(free_gb "$f"); rs=$(reserve "$f")
        if [ $((fg - ${need[$f]:-0} - s8)) -ge "$rs" ]; then s8dir=$d; s8fs=$f; break; fi
      done
      [ -z "$s8dir" ] && why="${why:+$why; }no step-8 disk with ${s8} GB + reserve among $s8dirs"
      unset need
      if [ -n "$why" ]; then
        [ "${lastwhy:-}" != "$s:$why" ] && log "waiting to start $s: $why"; lastwhy="$s:$why"
      else
        args=(--user --unit "$(unit "$s")" -p LimitNOFILE=1048576 --setenv=HOME="$HOME"
              --setenv=REUSE_FROM="$prod" --setenv=STEP8_OUT="$s8dir" --working-directory="$PRFBA")
        while IFS= read -r kv; do [ -n "$kv" ] && args+=(--setenv="$kv"); done < <(grep -v '^#' "$QDIR/lane.env" | awk 'NF')
        if systemd-run "${args[@]}" /usr/bin/bash "$LANE" "$run" > /dev/null 2>&1; then
          echo "$s8dir" > "$QDIR/step8_dir.$s"
          RUNNING[$s]="$s8fs $s8 $root $ffs $frag"; HANDLED[$cand]=run; lastwhy=""
          log "start $s ($run; step 8 to $s8dir; free:$freeinfo; memory ${mem} GB; running ${#RUNNING[@]})"
          continue                          # look for the next start at once
        else
          log "FAILED to start $s (systemd-run): PAUSE written"; touch "$QDIR/PAUSE"
        fi
      fi
    fi
  fi
  sleep "${POLL_S:-60}"
done
log "queue end: ${done_ok} done, ${failed} failed, $((${#ROWS[@]} - ${#HANDLED[@]})) not started"
[ $failed -eq 0 ] && [ ${#HANDLED[@]} -ge ${#ROWS[@]} ]
