#!/usr/bin/env bash
# Refine-first lanes on FF (Andrew 2026-12-28 ~8:30 AM CST: "be sure that FF is given some of the work load here").
# FF (ssh FF, user andrew) has no /home/freiburger, no /mnt/{hot,cold,warm} and no route to poplar. Its lane runs
# inside bubblewrap, where ~/fm_mirror/{home,hot,cold,warm} on FF appear as /home/freiburger, /mnt/hot, /mnt/cold,
# /mnt/warm and FF's venv (~/venvs/py_venv, the same 359 packages as FM's) as /home/freiburger/Documents/py_venv: every
# path the run records is FM's path, so the outputs copy back to the same place on FM. FM pushes everything (FF
# cannot reach FM).
#   rf_ff.sh lane RUN [UNIT_TAG]  push, the FF part (rf_lane.sh LANE_PART=ff), wait, then (once FFDIR/VALIDATED
#                                 exists) pull and the finish on FM (rf_lane.sh LANE_PART=finish: the clearinghouse
#                                 search on poplar, du, DONE). Run it as unit magp-rfL-<sample> (the driver does):
#                                 rf_queue.sh then counts the sample as taken (running) or done (lane log ends DONE).
#   rf_ff.sh driver QDIR          claims rows from the END of QDIR/list.tsv for FF, at most FF_LANES (default 1, or
#                                 FFDIR/ff_lanes) at once, while at least 2 unstarted ready rows stand before the one
#                                 claimed (rf_queue.sh starts rows from the front, so the two never meet); exits when
#                                 none is left to claim and none of its lanes runs. FFDIR/STOP: no new claim.
#                                 Only rows of the type the check covered: raw reads from run.json (no READS_ON_FM)
#                                 and production's step 7 on /mnt/hot (FF_ALLOW_FMREADS=1, FF_ALLOW_COLD=1 widen it).
#                                 Brake: a lane that ends without success writes FFDIR/STOP; if it died before its
#                                 pull (no FFDIR/pulling.<run>) its unit is reset so rf_queue.sh can start the row on
#                                 FM, otherwise the unit stays failed (FM cannot start it) until someone looks.
#                                 FFDIR/NOT_VALIDATED acts as STOP.
#   rf_ff.sh push|ffrun|pull|finish RUN   the parts, by hand
#   rf_ff.sh hops PATH            the links and end of PATH's symlink chain, as push sends them (no network)
# Split mode (FFDIR/SPLIT exists; the first check, ff_2026-12-28, failed only on CheckM2 numbers, which depend on the
# file system's listing order: analysis/refine_first_merge/FF_CHECK_RESULT.md): every CheckM2 stage stays on FM. The
# lane runs step 6 on FM first (rf_lane.sh LANE_PART=fm6, FM's GPU), pushes, runs steps 7 to greedy on FF
# (LANE_PART=ffmid, in bubblewrap with CheckM2's and GUNC's environments mounted empty, so a call fails), pulls only
# steps 7 to greedy (refused if FF changed step 6, made a pool or clearinghouse, or fetched or changed a genome cache
# file), then the pool, the clearinghouse and DONE on FM (LANE_PART=finish8). A lane stopped only by an unreachable
# poplar ("FAILED: poplar mkdir") does not brake the driver: its unit is reset and FM's queue resumes it.
# The shared inputs (code snapshot, pins, reference sources, caches, envs, databases) were copied once by
# runs/salterns_rf/ff_2026-12-28/sync_shared.sh. A sample's own inputs are pushed here: its merged run, plan and prep,
# production's run folder and step 7 (for --reuse-from: linked on FF, re-linked to production's files on FM by
# rsync --link-dest), and every input run.json names (or the READS_ON_FM copy of the raw reads).
# Validation (Andrew's rule for mixing machines): the first FF lane is R2_restored_D_shore.rf_ffcheck, a fresh build of
# the gate sample, compared table by table with FM's R2_restored_D_shore.rf_merged; FFDIR/VALIDATED is written only if
# they are equal. FF_STRACE=1 runs the FF part under strace (failed file calls only) to find inputs not copied.
set -uo pipefail
PRFBA=/home/freiburger/Documents/prFBA
PKG=$PRFBA/mag_pipeline
SELF_DIR=$(cd "$(dirname "$(realpath "$0")")" && pwd)
case "$SELF_DIR" in */runs/salterns_rf/ff_*) FFDIR=${FFDIR:-$SELF_DIR} ;;    # a frozen copy: its own folder
  *) FFDIR=${FFDIR:-$PKG/runs/salterns_rf/ff_2026-12-28} ;; esac
SPLIT=0; [ -e "$FFDIR/SPLIT" ] && SPLIT=1
QDIR=${QDIR:-$PKG/runs/salterns_rf/queue_2026-12-28}
PROD_ROOT=${PROD_ROOT:-$PKG/runs/salterns_all}
FF=${FF_HOST:-FF}
PY=/home/freiburger/Documents/py_venv/bin/python
FF_STEP8=${FF_STEP8:-/mnt/hot/magp_rf}        # STEP8_OUT on both machines (FM: 900+ GB free on /mnt/hot, 12-28)
LANE=$FFDIR/rf_lane.sh                         # frozen copy (bash reads a script while it runs it)
log() { echo "[rf_ff $(date '+%F %T %Z')] $*" | tee -a "$FFDIR/rf_ff.log"; }
die() { log "FAILED: $*"; exit "${2:-1}"; }
R() { ionice -c3 nice -n 10 rsync -aRH --numeric-ids "$@"; }
mirror_of() { case "$1" in /home/freiburger/*) echo home ;; /mnt/hot/*) echo hot ;; /mnt/cold/*) echo cold ;;
  /mnt/warm/*) echo warm ;; *) return 1 ;; esac; }
# /home/freiburger/a/b -> /home/freiburger/./a/b (rsync -R keeps what follows /./)
rel() { case "$1" in /home/freiburger/*) echo "/home/freiburger/./${1#/home/freiburger/}" ;;
  /mnt/*/*) local t=${1#/mnt/}; echo "/mnt/${t%%/*}/./${t#*/}" ;; esac; }
send() { local p=$1 m; m=$(mirror_of "$p") || die "no mirror for $p"; R "$(rel "$p")" "$FF:fm_mirror/$m/" || die "push $p" 3; }
# The links of a symlink chain after P, one per line, then the chain's end (a file or folder), then the end's fully
# resolved path if a parent folder on the way is itself a link. rsync sends a link as a link, so every middle link must
# be sent too: the widening trial of 2026-12-28 (FF_WIDEN_TRIAL_RESULT.md) sent only the two ends of
# salterns_all/R2_C_D2.combined_031/fragments -> /mnt/hot/magp_runs/R2_C_D2/fragments -> /mnt/cold/magp_runs/...,
# and the chain dangled on FF. Prints nothing when P is not a link. Fails on a loop (more than 40 links).
chain_hops() {
  local p=$1 t n=0
  [ -L "$p" ] || return 0
  while [ -L "$p" ]; do
    n=$((n + 1)); [ "$n" -le 40 ] || { echo "symlink loop at $1" >&2; return 1; }
    t=$(readlink "$p"); case "$t" in /*) ;; *) t=$(dirname "$p")/$t ;; esac
    p=$(realpath -s -m "$t"); echo "$p"
  done
  t=$(readlink -f "$1"); [ "$t" = "$p" ] || echo "$t"
}
# send every hop of P's chain (chain_hops); strict: a hop outside the mirrors fails the push, else it is skipped.
send_chain() {
  local h hops; hops=$(chain_hops "$1") || die "push: $1: symlink loop" 3
  while read -r h; do
    [ -n "$h" ] || continue
    if mirror_of "$h" > /dev/null; then [ -e "$h" ] || [ -L "$h" ] && send "$h"
    elif [ "${2:-}" = strict ]; then die "push: $1 leads outside the mirrors ($h)" 3; fi
  done <<< "$hops"
}
sample_of() { $PY -c "import json,sys; print(json.load(open(sys.argv[1]))['sample'])" "$1/run.json"; }
info() {   # RUN -> globals NAME S PROD PF PFS (production's step-7 dir and its mirror)
  RUN=$(realpath "$1"); NAME=$(basename "$RUN"); S=$(sample_of "$RUN"); PROD=$PROD_ROOT/$S.combined_031
  PF=$(readlink -f "$PROD/fragments"); PFS=$(mirror_of "$PF") || die "production step 7 of $S not on /mnt"
  FRAG_HOT=$(df --output=target "$PF" | tail -1)/magp_rf
  UNIT_FF=magp-rfFF-$NAME
}
lane_env() {   # the env of every lane (QDIR/lane.env) + this lane's
  grep -v '^#' "$FFDIR/lane.env" | awk 'NF'
  echo "REUSE_FROM=$PROD"; echo "STEP8_OUT=$FF_STEP8"; echo "THREADS=8"; echo "SPOT_N=20"
}

ensure_ff() {   # the bubblewrap wrapper on FF and the venv mount point; the frozen lane copy + env on FF
  ssh "$FF" 'mkdir -p ~/fm_mirror/home/Documents/py_venv ~/fm_mirror/hot ~/fm_mirror/cold ~/fm_mirror/warm && cat > ~/fm_mirror/ff_bwrap.sh && chmod +x ~/fm_mirror/ff_bwrap.sh' <<'EOF' || die "ff_bwrap.sh on FF" 3
#!/usr/bin/env bash
# FM's paths on FF (tools/rf_ff.sh): run "$@" with ~/fm_mirror/* as /home/freiburger and /mnt/{hot,cold,warm}
M=/home/andrew/fm_mirror
exec bwrap --dev-bind / / --tmpfs /home --bind /home/andrew /home/andrew --bind "$M/home" /home/freiburger \
  --bind /home/andrew/venvs/py_venv /home/freiburger/Documents/py_venv \
  --tmpfs /mnt --bind "$M/hot" /mnt/hot --bind "$M/cold" /mnt/cold --bind "$M/warm" /mnt/warm \
  --dev-bind /dev /dev --proc /proc --setenv HOME /home/freiburger --chdir /home/freiburger -- "$@"
EOF
  if [ "$SPLIT" = 1 ]; then   # the same, with CheckM2's and GUNC's environments empty: a call on FF fails
    ssh "$FF" 'cd ~/fm_mirror && sed "s#--chdir /home/freiburger --#--tmpfs /home/freiburger/Documents/salterns_rollout_local/envs/checkm2 --tmpfs /home/freiburger/Documents/salterns_rollout_local/envs/bt_gunc --chdir /home/freiburger --#" ff_bwrap.sh > ff_bwrap_split.sh && chmod +x ff_bwrap_split.sh && grep -q "envs/checkm2" ff_bwrap_split.sh' \
      || die "ff_bwrap_split.sh on FF" 3
  fi
  send "$LANE"; send "$FFDIR/lane.env"
}

push() {
  info "$1"; log "push $NAME ($S): production step 7 $PF"
  ensure_ff
  if [ "$SPLIT" = 1 ]; then   # a fresh FF copy of the run: nothing left from an earlier attempt or the first check
    case "$RUN" in "$PKG"/runs/salterns_rf/?*.rf_*) ;; *) die "refusing to clean FF's copy of '$RUN'" 2 ;; esac
    [ -n "$NAME" ] && [ "$NAME" = "$(basename "$RUN")" ] || die "refusing to clean FF's copy: run name '$NAME'" 2
    ssh "$FF" "rm -rf fm_mirror/home/${RUN#/home/freiburger/} fm_mirror/*/magp_rf/$NAME" || die "clean FF's copy of $NAME" 3
  fi
  send "$RUN"
  # production's older run folder of the sample too: genome records name files under it (the first check probed them)
  for d in "$PKG/runs/salterns_rf/$S.rf_plan" "$PKG/runs/salterns_rf/$S.rf_prep" "$PROD" "$PROD_ROOT/$S"; do [ -e "$d" ] && send "$d"; done
  send_chain "$PROD/fragments" strict   # its middle links too (one on /mnt/hot for samples whose step 7 is on /mnt/cold)
  if [ "$SPLIT" = 1 ]; then   # FM's genome cache as it is now (mtimes kept: step 7's reuse guard reads them)
    R "$(rel "$PKG/cache/genomes")" "$FF:fm_mirror/home/" || die "push cache/genomes" 3
  fi
  # every input run.json names that exists (the reads: or the READS_ON_FM copy)
  local p t
  while read -r p; do
    [ -e "$p" ] || continue
    send "$p"
    # symlinks (the input itself or inside it, e.g. rollout_poplar/reads/<S>/map_1.fq.gz -> rollout/reads/...): every hop
    # of their chains too (send_chain; hops outside the mirrors are skipped, as before)
    while read -r t; do send_chain "$t"; done < <({ [ -L "$p" ] && echo "$p"; [ -d "$p" ] && find "$p" -type l; } | sort -u)
  done < <($PY - "$RUN/run.json" <<'PY'
import json, os, sys
i = json.load(open(sys.argv[1]))["inputs"]
for k, v in i.items():
    if isinstance(v, str) and v.startswith("/"):
        print(v)
r1 = i.get("reads1", "")
if r1 and not os.path.exists(r1):        # rf_lane.sh's READS_ON_FM rule: <rollout>/<sample>/READS_ON_FM
    mark = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(r1))), json.load(open(sys.argv[1]))["sample"], "READS_ON_FM")
    if os.path.exists(mark):
        print(mark)
        for line in open(mark):
            f = line.split()
            if len(f) == 3:
                print(f[2])
PY
)
  log "push $NAME done"
}

fm6() {   # split mode, on FM: step 6 and its reads (rf_lane.sh LANE_PART=fm6), in this unit
  info "$1"
  local kv args=()
  while IFS= read -r kv; do args+=("$kv"); done < <(lane_env)
  log "step 6 of $NAME on FM"
  env "${args[@]}" LANE_PART=fm6 /usr/bin/bash "$LANE" "$RUN" || die "step 6 of $NAME on FM" 6
  tail -1 "$RUN/logs/rf_lane.log" | grep -q 'FM step-6 part done' || die "step 6 of $NAME: no 'FM step-6 part done' line" 6
  log "step 6 of $NAME on FM done"
}

ffrun() {   # the FF part as unit magp-rfFF-<run> on FF; waits for it
  info "$1"
  local envs=() kv cmd st rc res t0 part=ff wrap=ff_bwrap.sh
  if [ "$SPLIT" = 1 ]; then part=ffmid; wrap=ff_bwrap_split.sh; fi
  while IFS= read -r kv; do envs+=("--setenv=$kv"); done < <(lane_env)
  envs+=("--setenv=LANE_PART=$part" "--setenv=HEAVY_SLOTS=1" "--setenv=HEAVY_NEED_GB=${FF_HEAVY_NEED_GB:-60}")
  cmd=(/home/andrew/fm_mirror/$wrap)
  if [ "${FF_STRACE:-0}" = 1 ]; then
    cmd+=(strace -f -Z --seccomp-bpf -e trace=%file -o "/home/freiburger/strace_$NAME.txt")
  fi
  cmd+=(/usr/bin/bash "$LANE" "$RUN")
  ssh "$FF" "systemctl --user reset-failed $UNIT_FF 2>/dev/null; systemd-run --user --unit $UNIT_FF -p LimitNOFILE=1048576 $(printf '%q ' "${envs[@]}" "${cmd[@]}")" \
    || die "systemd-run on FF for $NAME" 3
  log "FF part of $NAME started on FF (unit $UNIT_FF)"
  t0=$(date +%s)
  while :; do
    sleep 60
    st=$(ssh "$FF" "systemctl --user show -p ActiveState --value $UNIT_FF" 2>/dev/null) || continue   # a dropped ssh is not an end
    case "$st" in active|activating|deactivating|reloading) continue ;; esac
    rc=$(ssh "$FF" "systemctl --user show -p ExecMainStatus --value $UNIT_FF"); res=$(ssh "$FF" "systemctl --user show -p Result --value $UNIT_FF")
    break
  done
  local last; last=$(ssh "$FF" "tail -1 fm_mirror/home/${RUN#/home/freiburger/}/logs/rf_lane.log")
  log "FF part of $NAME ended after $(( ($(date +%s) - t0) / 60 )) min: rc=$rc result=$res; $last"
  [ "$rc" = 0 ] && [ "$res" = success ] && grep -q "FF part done (LANE_PART=$part" <<< "$last" || die "FF part of $NAME (rc=$rc)" 4
}

pull() {   # FF's outputs back to the same paths on FM; production's unchanged step-7 genomes re-linked
  info "$1"
  [ -e "$FFDIR/VALIDATED" ] || [ "${FF_CHECK:-0}" = 1 ] \
    || die "no $FFDIR/VALIDATED: nothing of FF is copied into FM's runs before the check passes" 5
  local fr=fm_mirror/home/${RUN#/home/freiburger/} m8; m8=$(mirror_of "$FF_STEP8/x")
  log "pull $NAME"
  local rx=()
  if [ "$SPLIT" = 1 ]; then   # only steps 7 to greedy come back: refuse anything else FF made or changed
    local rr=home/${RUN#/home/freiburger/}
    ssh "$FF" "cd fm_mirror && ! ls -d $rr/pool $rr/clearinghouse $m8/magp_rf/$NAME/pool $m8/magp_rf/$NAME/clearinghouse 2>/dev/null | grep -q ." \
      || die "pull of $NAME: FF has a pool or clearinghouse (they belong to FM)" 5
    local d6; d6=$(rsync -rlcn -i --delete "$FF:$fr/recruit/" "$RUN/recruit/" | grep -vE '^\.d' | wc -l)
    [ "$d6" = 0 ] || die "pull of $NAME: step 6 (recruit/) differs on FF in $d6 items" 5
    local gc; gc=$(rsync -rlcn -i "$FF:fm_mirror/home/Documents/prFBA/mag_pipeline/cache/genomes/" "$PKG/cache/genomes/" | grep -vE '^(\.|cd)')
    if [ -n "$gc" ]; then
      printf '%s\n' "$gc" > "$FFDIR/genome_cache_diff.$NAME.txt"
      die "pull of $NAME: FF fetched or changed $(wc -l <<< "$gc") genome cache files ($FFDIR/genome_cache_diff.$NAME.txt)" 5
    fi
    rx=(--exclude recruit/)
    log "pull $NAME: no pool or clearinghouse on FF, step 6 equal, genome cache unchanged"
  fi
  mkdir -p "$FRAG_HOT/$NAME" "$FF_STEP8/$NAME"
  # step 7 beside production's (hard links need the same file system); identical files linked to production's
  ionice -c3 rsync -aH --numeric-ids --link-dest="$PF/" "$FF:fm_mirror/$(mirror_of "$FRAG_HOT/x")/magp_rf/$NAME/fragments/" \
    "$FRAG_HOT/$NAME/fragments/" || die "pull fragments" 3
  # step 8 and later, the step-6 read work
  ionice -c3 rsync -aH --numeric-ids --exclude fragments "$FF:fm_mirror/$m8/magp_rf/$NAME/" "$FF_STEP8/$NAME/" || die "pull step 8" 3
  # references fetched on FF (the separate fetch folder; never the shared cache)
  ionice -c3 rsync -a --ignore-existing "$FF:fm_mirror/home/Documents/prFBA/mag_pipeline/cache/ref_contigs_fetched/" \
    "$PKG/cache/ref_contigs_fetched/" || die "pull fetched references" 3
  # the run folder last (its symlinks point at the two folders above)
  ionice -c3 rsync -aH --numeric-ids --delete "${rx[@]}" "$FF:$fr/" "$RUN/" || die "pull run folder" 3
  # nothing left to copy: a second pass must find no difference (size and mtime)
  local left
  left=$( { rsync -aHn -i --numeric-ids --link-dest="$PF/" "$FF:fm_mirror/$(mirror_of "$FRAG_HOT/x")/magp_rf/$NAME/fragments/" "$FRAG_HOT/$NAME/fragments/"
            rsync -aHn -i --numeric-ids --exclude fragments "$FF:fm_mirror/$m8/magp_rf/$NAME/" "$FF_STEP8/$NAME/"
            rsync -aHn -i --numeric-ids --delete "${rx[@]}" "$FF:$fr/" "$RUN/"; } | grep -vE '^\.d' | wc -l)
  [ "$left" = 0 ] || die "pull of $NAME: $left items still differ after the copy" 3
  log "pull $NAME done: step-7 new blocks $(du -sk "$PF" "$FRAG_HOT/$NAME/fragments" | sed -n 2p | cut -f1) kB (the rest linked to production's)"
}

finish() {   # on FM: rf_lane.sh LANE_PART=finish (checks, spot check on FM, poplar search, du, DONE)
  info "$1"
  local kv args=()
  while IFS= read -r kv; do args+=("$kv"); done < <(lane_env)
  local part=finish; [ "$SPLIT" = 1 ] && part=finish8
  log "finish $NAME on FM ($part)"
  env "${args[@]}" LANE_PART=$part /usr/bin/bash "$LANE" "$RUN" || die "finish of $NAME" 6
  tail -1 "$RUN/logs/rf_lane.log" | grep -q '\] DONE$' || die "finish of $NAME: no DONE line" 6
  log "finish $NAME done"
}

lane() {
  info "$1"; log "lane $NAME ($S) on FF"
  [ -e "$FFDIR/VALIDATED" ] || [ "${FF_CHECK:-0}" = 1 ] || log "not validated yet: the FF part runs, the pull waits for $FFDIR/VALIDATED"
  [ "$SPLIT" = 1 ] && fm6 "$RUN"
  push "$RUN"; ffrun "$RUN"
  while [ ! -e "$FFDIR/VALIDATED" ] && [ "${FF_CHECK:-0}" != 1 ]; do
    [ -e "$FFDIR/NOT_VALIDATED" ] && die "FF check failed ($FFDIR/NOT_VALIDATED): $NAME stays on FF only" 5
    sleep 120
  done
  touch "$FFDIR/pulling.$NAME"
  pull "$RUN"
  finish "$RUN"
  ssh "$FF" "rm -rf fm_mirror/home/${RUN#/home/freiburger/} fm_mirror/*/magp_rf/$NAME fm_mirror/$PFS/${PF#/mnt/$PFS/}" \
    && log "removed $NAME and its production step 7 from FF's mirror"
}

driver() {
  local q=$1 rows i s run ready unstarted_before st n_ff
  mapfile -t rows < <(grep -v '^#' "$q/list.tsv" | awk 'NF')
  log "driver start: ${#rows[@]} rows in $q/list.tsv; FF_LANES ${FF_LANES:-1}"
  declare -A mine=() runof=()
  for ((i = 0; i < ${#rows[@]}; i++)); do   # a restarted driver adopts the FF lanes still running (unit runs rf_ff.sh)
    IFS=$'\t' read -r s run _ <<< "${rows[$i]}"
    st=$(systemctl --user show -p ActiveState --value "magp-rfL-$s" 2>/dev/null)
    if { [ "$st" = active ] || [ "$st" = activating ]; } && systemctl --user show -p ExecStart --value "magp-rfL-$s" | grep -q 'rf_ff\.sh lane'; then
      mine[$s]=run; runof[$s]=$run; log "driver: adopted running FF lane $s"
    fi
  done
  while :; do
    n_ff=0
    for s in "${!mine[@]}"; do
      st=$(systemctl --user show -p ActiveState --value "magp-rfL-$s" 2>/dev/null)
      case "$st" in active|activating) n_ff=$((n_ff + 1)) ;; *)
        if [ "${mine[$s]}" = run ]; then
          local res; res=$(systemctl --user show -p Result --value "magp-rfL-$s"); mine[$s]=ended
          if [ "$res" = success ]; then log "driver: $s ended (success)"
          else
            local nm; nm=$(basename "${runof[$s]}")
            if [ "$SPLIT" = 1 ] && tail -1 "${runof[$s]}/logs/rf_lane.log" 2>/dev/null | grep -q '\] FAILED: poplar mkdir$'; then
              systemctl --user reset-failed "magp-rfL-$s" 2>/dev/null
              log "driver: $s stopped at the poplar contig search only (poplar unreachable): unit reset, FM's queue resumes it; no brake"
            elif touch "$FFDIR/STOP" && { [ -e "$FFDIR/pulling.$nm" ] || grep -q "\] pull $nm\( \|$\)" "$FFDIR/rf_ff.log"; }; then
              log "driver: STOP written: $s FAILED ($res) during or after its pull: unit left failed, FM's queue cannot start it; needs a look"
            else
              systemctl --user reset-failed "magp-rfL-$s" 2>/dev/null
              log "driver: STOP written: $s FAILED ($res) before its pull: unit reset, the row goes back to FM's queue"
            fi
          fi
        fi ;; esac
    done
    local max=${FF_LANES:-1}; [ -s "$FFDIR/ff_lanes" ] && max=$(tr -dc 0-9 < "$FFDIR/ff_lanes")
    local cand=""
    if [ ! -e "$FFDIR/STOP" ] && [ ! -e "$FFDIR/NOT_VALIDATED" ] && [ "$n_ff" -lt "$max" ]; then
      for ((i = ${#rows[@]} - 1; i >= 0; i--)); do
        IFS=$'\t' read -r s run _ <<< "${rows[$i]}"
        [ -n "${mine[$s]:-}" ] && continue
        grep -qx "$s" "$FFDIR/skip_rows" 2>/dev/null && continue   # samples kept off FF (one per line)
        tail -1 "$run/logs/rf_lane.log" 2>/dev/null | grep -q '\] DONE$' && continue
        st=$(systemctl --user show -p ActiveState --value "magp-rfL-$s" 2>/dev/null)
        [ "$st" = active ] || [ "$st" = activating ] && continue
        [ -s "$run/logs/rf_lane.log" ] && continue          # started on FM before (its lane resumes there)
        ff_type_ok "$s" || continue
        is_ready "$s" "$run" || continue
        # at least 2 unstarted, ready rows before it: rf_queue.sh takes those first
        local j c=0
        for ((j = 0; j < i; j++)); do
          IFS=$'\t' read -r s2 run2 _ <<< "${rows[$j]}"
          [ -s "$run2/logs/rf_lane.log" ] && continue
          st=$(systemctl --user show -p ActiveState --value "magp-rfL-$s2" 2>/dev/null)
          [ "$st" = active ] || [ "$st" = activating ] && continue
          is_ready "$s2" "$run2" && c=$((c + 1))
        done
        [ "$c" -ge 2 ] && cand=$i
        break                                              # only the last unclaimed row is a candidate
      done
    fi
    if [ -n "$cand" ]; then
      IFS=$'\t' read -r s run _ <<< "${rows[$cand]}"
      if systemd-run --user --unit "magp-rfL-$s" -p LimitNOFILE=1048576 --working-directory="$PRFBA" \
           /usr/bin/bash "$FFDIR/rf_ff.sh" lane "$run" > /dev/null 2>&1; then
        mine[$s]=run; runof[$s]=$run; log "driver: claimed $s for FF (unit magp-rfL-$s)"
      else
        mine[$s]=skip; log "driver: could not start magp-rfL-$s (taken by the FM queue?): skipped"
      fi
      continue
    fi
    if [ "$n_ff" -eq 0 ] && { [ -e "$FFDIR/STOP" ] || [ -e "$FFDIR/NOT_VALIDATED" ] || [ -z "$cand" ]; }; then
      # nothing of ours runs and nothing to claim: end (the claim rule is re-checked once more after a pause)
      sleep "${POLL_S:-60}"
      [ -e "$FFDIR/STOP" ] || [ -e "$FFDIR/NOT_VALIDATED" ] && break
      local again=""; for ((i = ${#rows[@]} - 1; i >= 0; i--)); do
        IFS=$'\t' read -r s run _ <<< "${rows[$i]}"; [ -n "${mine[$s]:-}" ] && continue
        grep -qx "$s" "$FFDIR/skip_rows" 2>/dev/null && continue
        ff_type_ok "$s" || continue
        tail -1 "$run/logs/rf_lane.log" 2>/dev/null | grep -q '\] DONE$' && continue
        [ -s "$run/logs/rf_lane.log" ] && continue; again=y; break; done
      [ -z "$again" ] && break
      continue
    fi
    sleep "${POLL_S:-60}"
  done
  log "driver end: $(printf '%s ' "${!mine[@]}")"
}
ff_type_ok() {   # the row type the FF check covered (see the header)
  local s=$1 pf
  if [ "${FF_ALLOW_FMREADS:-0}" != 1 ] && [ -e "/home/freiburger/Documents/salterns_rollout_local/rollout_poplar/$s/READS_ON_FM" ]; then return 1; fi
  pf=$(readlink -f "$PROD_ROOT/$s.combined_031/fragments") || return 1
  [ "${FF_ALLOW_COLD:-0}" = 1 ] || [ "$(df --output=target "$pf" | tail -1)" = /mnt/hot ]
}
is_ready() {   # rf_queue.sh's rule: merged run built and production's step-7 labels corrected
  local s=$1 run=$2 pf
  [ -s "$run/merge.json" ] || return 1
  pf=$(readlink -f "$PROD_ROOT/$s.combined_031/fragments") || return 1
  grep -q '"pass": "apply"' "$pf/synth/header_fix.json" 2>/dev/null
}

case "${1:-}" in
  lane) lane "$2" ;;
  driver) driver "$(realpath "$2")" ;;
  push|ffrun|pull|finish) "$1" "$2" ;;
  hops) chain_hops "$2" ;;                 # no network: what send_chain would send for a path (tests)
  *) echo "usage: rf_ff.sh lane RUN | driver QDIR | push|ffrun|pull|finish RUN" >&2; exit 2 ;;
esac
