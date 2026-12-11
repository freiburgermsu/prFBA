#!/usr/bin/env bash
# Keep /mnt/hot from stopping the step 7/8 lane (Andrew, 2026-12-11 ~3:15 PM CST: "yes, move files to other drives as
# is necessary for runs to complete"). Every move is copy, check, then swap: rsync to the other drive, a dry rsync that
# must list nothing (sizes and mtimes equal) and equal file counts, then the source is renamed aside, a symlink to
# the copy takes its path, and only then is the renamed source removed. So every old path keeps working.
#
#   1. Once: /mnt/hot/read_credit_tiers (315 GB, the finished 12-08 tier calibration study) -> /mnt/cold.
#   2. Then every 10 min while the lane unit runs: when /mnt/hot has < LOW_GB free, move the fragments/ of the oldest
#      finished lane runs (lane.status "<S>: rc=0", not the run in progress) to /mnt/cold/magp_runs/<S>/fragments,
#      until HIGH_GB are free. The run dir's fragments -> /mnt/hot/magp_runs/<S>/fragments link then resolves through
#      the new link to /mnt/cold.
# Usage: hot_room.sh   (run as a systemd-run --user unit; log lines go to /mnt/hot/magp_s78/hot_room.log)
set -uo pipefail
LOW_GB=${LOW_GB:-250}; HIGH_GB=${HIGH_GB:-300}
COLD=/mnt/cold
LOG=/mnt/hot/magp_s78/hot_room.log
STATUS=/mnt/hot/magp_s78/lane.status
stamp() { TZ=America/Chicago date '+%Y-%m-%d %H:%M:%S %Z'; }
say() { echo "[$(stamp)] $*" | tee -a "$LOG"; }
free_gb() { df --output=avail -BG "$1" | tail -1 | tr -dc 0-9; }

move_dir() {            # move_dir <src dir on /mnt/hot> <dst dir on another drive>
  local src=$1 dst=$2 n_src n_dst diffs
  [ -d "$src" ] && [ ! -L "$src" ] || { say "skip $src: not a real directory"; return 1; }
  [ -e "$dst" ] && [ -n "$(ls -A "$dst" 2>/dev/null)" ] && { say "skip $src: $dst exists and is not empty"; return 1; }
  local need; need=$(( $(du -s -BG "$src" | cut -f1 | tr -dc 0-9) + 20 ))
  [ "$(free_gb "$COLD")" -ge "$need" ] || { say "skip $src: $COLD has < ${need} GB free"; return 1; }
  mkdir -p "$dst"
  say "copy $src -> $dst"
  rsync -a "$src/" "$dst/" || { say "rsync failed for $src; source kept"; return 1; }
  diffs=$(rsync -a -n --itemize-changes "$src/" "$dst/" | head -5)
  n_src=$(find "$src" | wc -l); n_dst=$(find "$dst" | wc -l)
  if [ -n "$diffs" ] || [ "$n_src" -ne "$n_dst" ]; then
    say "check FAILED for $src (entries $n_src vs $n_dst; diffs: ${diffs:-none}); source kept, copy left at $dst"
    return 1
  fi
  mv "$src" "$src.moved_away" && ln -s "$dst" "$src" || { say "swap failed for $src"; return 1; }
  rm -rf "$src.moved_away"
  say "moved $src -> $dst ($n_src entries); /mnt/hot now $(free_gb /mnt/hot) GB free"
}

say "start (LOW_GB=$LOW_GB HIGH_GB=$HIGH_GB); /mnt/hot $(free_gb /mnt/hot) GB free, $COLD $(free_gb $COLD) GB free"
[ -L /mnt/hot/read_credit_tiers ] || move_dir /mnt/hot/read_credit_tiers "$COLD/read_credit_tiers"

while systemctl --user is-active -q magp-s78-lane; do
  if [ "$(free_gb /mnt/hot)" -lt "$LOW_GB" ]; then
    current=$(grep -o '\] [A-Za-z0-9_.]*: start' "$STATUS" | tail -1 | awk '{print $2}' | tr -d :)
    for S in $(grep -o '\] [A-Za-z0-9_.]*: rc=0' "$STATUS" | awk '{print $2}' | tr -d : | awk '!seen[$0]++'); do
      [ "$S" = "$current" ] && continue
      [ "$(free_gb /mnt/hot)" -ge "$HIGH_GB" ] && break
      src=/mnt/hot/magp_runs/$S/fragments
      [ -d "$src" ] && [ ! -L "$src" ] || continue
      move_dir "$src" "$COLD/magp_runs/$S/fragments"
    done
    [ "$(free_gb /mnt/hot)" -lt "$LOW_GB" ] && say "still $(free_gb /mnt/hot) GB free after moving what is finished"
  fi
  sleep 600
done
say "lane unit not active; exit"
