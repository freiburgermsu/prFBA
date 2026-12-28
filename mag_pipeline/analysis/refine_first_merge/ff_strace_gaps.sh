#!/usr/bin/env bash
# Inputs an FF lane looked for and did not find, that FM has (refine-first FF lanes, 2026-12-28).
#   bash mag_pipeline/analysis/refine_first_merge/ff_strace_gaps.sh RUN_NAME [OUT.tsv]
# Reads FF:~/fm_mirror/home/strace_<RUN_NAME>.txt (rf_ff.sh with FF_STRACE=1: strace -f -Z -e trace=%file, failed
# calls only), keeps the ENOENT paths under /home/freiburger and /mnt/{hot,cold,warm}, and reports each path that
# exists on FM and still does not exist inside FF's bubblewrap view (so outputs the lane created later, and probes
# for files that exist nowhere, drop out). Relative paths are counted, not resolved. Reads only.
set -uo pipefail
NAME=$1; OUT=${2:-/dev/stdout}
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
ssh FF "grep -h ENOENT fm_mirror/home/strace_$NAME.txt" > "$T/enoent.txt" || { echo "no strace for $NAME on FF" >&2; exit 2; }
grep -oE '"(/home/freiburger|/mnt/(hot|cold|warm))/[^"]*"' "$T/enoent.txt" | tr -d '"' | sort -u > "$T/paths.txt"
rel=$(grep -cE '\("[^/"][^"]*"' "$T/enoent.txt" || true)
while IFS= read -r p; do [ -e "$p" ] && printf '%s\n' "$p"; done < "$T/paths.txt" > "$T/on_fm.txt"
ssh FF '~/fm_mirror/ff_bwrap.sh /usr/bin/bash -c "while IFS= read -r p; do [ -e \"\$p\" ] || printf \"%s\n\" \"\$p\"; done"' \
  < "$T/on_fm.txt" > "$T/gaps.txt"
{
  printf '# %s: %s failed calls (ENOENT), %s absolute paths under FM roots, %s exist on FM, %s still missing on FF; %s relative-path ENOENT not resolved\n' \
    "$NAME" "$(wc -l < "$T/enoent.txt")" "$(wc -l < "$T/paths.txt")" "$(wc -l < "$T/on_fm.txt")" "$(wc -l < "$T/gaps.txt")" "$rel"
  while IFS= read -r p; do printf 'MISSING_ON_FF\t%s\t%s\n' "$(du -sh "$p" 2>/dev/null | cut -f1)" "$p"; done < "$T/gaps.txt"
} > "$OUT"
