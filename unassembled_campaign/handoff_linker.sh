#!/usr/bin/env bash
# Sidecar handoff for wetland drivers that were started without UNASM_HANDOFF (poplar, 2026-12-02): restarting them
# would cost hours of MEGAHIT progress, so this loop takes the reads without touching the driver.
#   1. As soon as both read files of a run are downloaded (<B>/work/<run>/<file>.ok), they are HARD-LINKED into
#      $H/.stage/<run>/ (same filesystem: no copy; the driver's later rm -rf of its work dir leaves our links).
#   2. When the driver marks the run done (<B>/done/<run>/DONE), the 1 kb assembly is copied in and the stage dir becomes
#      $H/<run>/ with READY last, for wetland_handoff_worker.py.
#   A stage whose work dir disappears without DONE, or whose run failed twice, is dropped.
#   No new run is linked while $H holds MAXQ or more READY runs or the disk has less than MIN_FREE_GB free (those
#   runs' reads are deleted by the driver as before: re-download later, see redownload_handoff.sh).
# Usage: H=... MAXQ=8 MIN_FREE_GB=1500 handoff_linker.sh B1 [B2 ...]     (stop: touch $H/STOP_LINKER)
set -u
: "${H:?}"; MAXQ=${MAXQ:-8}; MIN_FREE_GB=${MIN_FREE_GB:-1500}
mkdir -p "$H/.stage"
lg() { echo "[$(date '+%F %T %Z')] $*" >> "$H/linker.log"; }
lg "linker start: ${*} MAXQ=$MAXQ MIN_FREE_GB=$MIN_FREE_GB"
while [ ! -e "$H/STOP_LINKER" ]; do
  for B in "$@"; do
    for w in "$B"/work/*/; do
      [ -d "$w" ] || continue
      r=$(basename "$w")
      [ -e "$H/$r" ] || [ -e "$H/.stage/$r" ] || [ -e "$B/done/$r/DONE" ] && continue
      [ -e "$w/FAILED" ] && [ "$(grep -c ^attempt "$w/FAILED")" -ge 2 ] && continue
      oks=( "$w"*.fastq.gz.ok )
      [ "${#oks[@]}" -eq 2 ] && [ -e "${oks[0]}" ] && [ -e "${oks[1]}" ] || continue
      q=$(ls -d "$H"/*/READY 2>/dev/null | wc -l)
      free=$(( $(df --output=avail -B1 "$H" | tail -1) / 1000000000 ))
      if [ "$q" -ge "$MAXQ" ] || [ "$free" -lt "$MIN_FREE_GB" ]; then continue; fi
      s="$H/.stage/$r"; rm -rf "$s.tmp"; mkdir -p "$s.tmp"
      if ln "${oks[0]%.ok}" "${oks[1]%.ok}" "$s.tmp/" && echo "$B" > "$s.tmp/SRC" && mv "$s.tmp" "$s"; then
        lg "LINKED $r from $B"
      else
        lg "LINK_FAILED $r"; rm -rf "$s.tmp"
      fi
    done
  done
  for s in "$H"/.stage/*/; do
    [ -d "$s" ] || continue
    s=${s%/}; r=$(basename "$s"); case "$r" in *.tmp) continue;; esac
    B=$(cat "$s/SRC")
    if [ -e "$B/done/$r/DONE" ]; then
      if cp "$B/done/$r/$r.min1000.fa.gz" "$s/.asm.tmp" && mv "$s/.asm.tmp" "$s/$r.min1000.fa.gz" && rm -f "$s/SRC" &&
         mv "$s" "$H/$r" && touch "$H/$r/READY"; then
        lg "HANDOFF $r"
      else
        lg "HANDOFF_FAILED $r"
      fi
    elif [ ! -d "$B/work/$r" ] || { [ -e "$B/work/$r/FAILED" ] && [ "$(grep -c ^attempt "$B/work/$r/FAILED")" -ge 2 ]; }; then
      [ -e "$B/done/$r/DONE" ] && continue
      lg "DROP $r (work dir gone or failed twice without DONE)"; rm -rf "$s"
    fi
  done
  sleep 60
done
lg "linker stop"
