#!/usr/bin/env bash
# Inputs an FF lane looked for and did not find, that FM had (refine-first FF split check, 2026-12-28).
#   bash mag_pipeline/analysis/refine_first_merge/ff_strace_gaps2.sh RUN_NAME START_EPOCH [OUT.tsv]
# Reads FF:~/fm_mirror/home/strace_<RUN_NAME>.txt (rf_ff.sh with FF_STRACE=1: strace -f -Z -e trace=%file, failed
# calls only) and keeps the path of each ENOENT call (its first quoted string) under /home/freiburger and /mnt/{hot,cold,warm}. Unlike ff_strace_gaps.sh
# (which dropped every path that existed on FF when it ran, so it missed inputs the lane re-created on FF), a path
# counts whenever FM has it with a modification time (lstat) at or before START_EPOCH, the FF part's start: FM had it,
# FF did not. Paths under the run's own outputs (its run folder, /mnt/hot/magp_rf/RUN_NAME) are outputs, not inputs.
# Each counted path is classed: EXEMPT_<class> for the classes declared before the check (VALIDATION_CRITERIA.md of
# ff_split_2026-12-28), GAP otherwise. Relative paths are counted, not resolved. Reads only.
set -uo pipefail
NAME=$1; START=$2; OUT=${3:-/dev/stdout}
RUNDIR=/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_rf/$NAME
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
ssh FF "grep -h ENOENT fm_mirror/home/strace_$NAME.txt" > "$T/enoent.txt" || { echo "no strace for $NAME on FF" >&2; exit 2; }
# the call's own path: its first quoted string (later ones are argv strings of execve, link targets and the like)
awk '{ if (match($0, /"[^"]*"/)) print substr($0, RSTART + 1, RLENGTH - 2) }' "$T/enoent.txt" \
  | grep -E '^(/home/freiburger|/mnt/(hot|cold|warm))/' | sort -u > "$T/paths.txt"
rel=$(grep -cE '\("[^/"][^"]*"' "$T/enoent.txt" || true)
n_out=0; : > "$T/counted.txt"
while IFS= read -r p; do
  case "$p" in "$RUNDIR"|"$RUNDIR"/*|/mnt/hot/magp_rf/"$NAME"|/mnt/hot/magp_rf/"$NAME"/*) n_out=$((n_out + 1)); continue ;; esac
  m=$(stat -c %Y -- "$p" 2>/dev/null) || continue          # not on FM (lstat: a link counts as itself)
  [ "$m" -le "$START" ] && printf '%s\n' "$p" >> "$T/counted.txt"
done < "$T/paths.txt"
class() {
  case "$1" in
    */__pycache__|*/__pycache__/*) echo EXEMPT_pycache ;;
    /mnt/hot/magp_s78/lane.status) echo EXEMPT_lane_status ;;
    /home/freiburger/Documents/salterns/reassembly_2026|/home/freiburger/Documents/salterns) echo EXEMPT_forbidden_write_root ;;
    /home/freiburger/.gitconfig|/home/freiburger/.config/git/ignore) echo EXEMPT_git_config ;;
    *) echo GAP ;;
  esac
}
{
  printf '# %s (FF part start %s): %s failed calls (ENOENT), %s absolute paths under FM roots, %s under the run outputs, %s on FM before the start; %s relative-path ENOENT not resolved\n' \
    "$NAME" "$(date -d "@$START" '+%F %T %Z')" "$(wc -l < "$T/enoent.txt")" "$(wc -l < "$T/paths.txt")" "$n_out" "$(wc -l < "$T/counted.txt")" "$rel"
  while IFS= read -r p; do printf '%s\t%s\n' "$(class "$p")" "$p"; done < "$T/counted.txt"
} > "$OUT"
