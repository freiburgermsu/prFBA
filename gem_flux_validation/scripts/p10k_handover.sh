#!/usr/bin/env bash
# Runs on FM (light: copies and waits). Collect the split truth models from poplar and TF, and give TF whatever is
# still missing. Poplar must be clear of the rebuild by 6 AM CST on 2026-12-23 (Andrew, 12-22); it stops by itself
# (clear_by_6am.sh there). When TF has finished its own share it takes poplar's list from the end while poplar still
# works from the start; after poplar has stopped it builds whatever is missing. Ends when all 9,996 are on FM, and
# then stops both hosts, so that nothing is built twice for long.
set -uo pipefail
D=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd); F=$D/data/panel10k_fix; O=$F/models_split; mkdir -p "$O"
PR=${P10K_ROOT:?}; PP=$PR/Documents/prFBA/gem_flux_validation/data/panel10k_fix/models_split
TG=tf_runs/gemflux_p10k/Documents/prFBA/gem_flux_validation; TU=gemflux-p10kfix-tf; FU=gemflux-p10kfix-fm; N=9996
log() { echo "$(date '+%F %T %Z') $*" >> "$F/handover.log"; }
have() { find "$O" -name '*.json' | wc -l; }
pull() { rsync -a --exclude '*.tmp' "$1" "$O/" 2>> "$F/handover.log" || { log "copy from ${1%%:*} failed, will retry"; return 1; }; }
# "up", "down", or "" when the host does not answer (never read as down)
poplar() { timeout 60 ssh -o BatchMode=yes poplar "p=\$(cat $PR/run.pid); [ -n \"\$p\" ] && tr '\\0' ' ' < /proc/\$p/cmdline 2>/dev/null | grep -q 'p10k_rebuild.py run' && echo up || echo down" 2>/dev/null; }
tf() { s=$(timeout 60 ssh -o BatchMode=yes TF "systemctl --user is-active $TU" 2>/dev/null); case "$s" in active|activating) echo up ;; inactive|failed) echo down ;; esac; }
log "start"
while :; do
  p=$(poplar); t=$(tf)
  pull "poplar:$PP/"; a=$?; pull "TF:$TG/data/panel10k_fix/models_split/"; b=$?
  n=$(have); log "poplar ${p:-no answer}, TF ${t:-no answer}, $n of $N on FM"
  [ "$n" -ge "$N" ] && break
  if [ -n "$p" ] && [ "$t" = down ] && [ $a = 0 ] && [ $b = 0 ]; then
    # poplar works shards 0-6 from the start and FM shards 0-2 from the end, so TF takes 3-9 from the end
    SH=0-9/10; REV=""
    [ "$p" = up ] && REV=" --reverse" && systemctl --user is-active --quiet $FU && SH=3-9/10
    c=$(( ${c:-0} + 1 )); [ $c -gt 4 ] && { log "STOP: $((N - n)) units still missing after 4 TF passes"; exit 1; }
    log "TF pass $c: $((N - n)) units left, shard $SH$REV"
    rsync -a --include='*.json' --exclude='*' "$O/" "TF:$TG/data/panel10k_fix/models_split/" && \
      ssh TF "systemctl --user reset-failed $TU 2>/dev/null; systemd-run --user --unit=$TU --nice=10 bash \$HOME/$TG/scripts/p10k_tf_rebuild.sh truth $SH$REV" >> "$F/handover.log" 2>&1
  fi
  sleep "$([ "$t" = down ] && echo 300 || echo 900)"
done
ssh poplar "echo 0 > $PR/Documents/prFBA/gem_flux_validation/data/panel10k_fix/workers_max_split" 2>> "$F/handover.log"
ssh TF "systemctl --user stop $TU" 2>> "$F/handover.log"
systemctl --user stop $FU 2>> "$F/handover.log"
log "DONE: all $N truth models are on FM; all hosts told to stop"
