#!/usr/bin/env bash
# Re-download the reads of wetland runs that were re-assembled before the GPU handoff existed (their reads were
# deleted), and queue them for wetland_handoff_worker.py exactly like a driver handoff: $H/<run>/ with both read files
# (ENA, 16 parallel HTTP ranges per file, md5-checked: the driver's own pget), <run>.min1000.fa.gz and READY last.
# LIST.tsv (no header): run, read_count, base_count, fastq_ftp, fastq_bytes, fastq_md5, assembly path.
# A run is skipped when it is already queued, staged, or has a manifest under $OUT/runs/<run>/.
# Waits while $H holds MAXQ or more READY runs or the disk has less than MIN_FREE_GB free. JOBS runs download at once.
# Usage: H=... OUT=... TMPD=... MAXQ=6 JOBS=2 redownload_handoff.sh LIST.tsv      (stop: touch $H/STOP_REDOWNLOAD)
set -uo pipefail
LIST=$1
: "${H:?}" "${OUT:?}" "${TMPD:?}"; MAXQ=${MAXQ:-6}; JOBS=${JOBS:-2}; MIN_FREE_GB=${MIN_FREE_GB:-1500}; NPART=${NPART:-16}
export H OUT TMPD MAXQ MIN_FREE_GB NPART
mkdir -p "$TMPD"
lg() { echo "[$(date '+%F %T %Z')] $*" >> "$H/redownload.log"; }; export -f lg


# part/pget (2026-12-03, Documents session; the same code as reasm1k_driver.sh's). Since about 08:00 CST ENA has refused
# most new HTTPS connections from all of our hosts (poplar, FM, TF; FM even with none of its own open), and connections
# that do open often crawl at ~10 KB/s. The old part() gave a range 8 tries (~6 min), then pget threw away every finished
# range. Now a range is retried until PART_TRIES tries in a row bring no new bytes (backoff up to 60 s; any new bytes
# reset the count), curl -f keeps HTTP error bodies out of the part files, a transfer under 20 KB/s for 2 min is dropped
# and resumed on a new connection, and an incomplete file keeps its finished ranges for the next pget. Only an md5
# mismatch starts a file over. A parts dir records its NPART (dirs from before: 16) and is restarted under another.
# ENA also answers some files with "301 Moved Permanently" to <file>/, an empty directory listing (HTML, 200), and curl -L
# appended that page to the part file as data (seen 2026-12-03 for SRR5823773_2, SRR7151614_1/_2, SRR9617297_1/_2,
# SRR23247709_1 and SRR11595477_1; the first four samples also failed their downloads on 11-29; 6 of 70 pending files at
# 13:55 CST). Now redirects are not followed, the bytes of any response other than 206 Partial Content are cut off
# again, and such a file (or a 403/404/410/416) is given up at its first answer (pget's probe or any range's) instead of
# holding the sample for PART_TRIES tries per range.
PART_TRIES=${PART_TRIES:-40}; export PART_TRIES
part() {   # url partfile start end
  local url=$1 p=$2 s=$3 e=$4 want have code t=0 last=-1; want=$(( e - s + 1 ))
  while :; do
    have=$(stat -c %s "$p" 2>/dev/null || echo 0)
    [ "$have" -gt "$want" ] && { rm -f "$p"; have=0; last=0; }
    [ "$have" -eq "$want" ] && return 0
    [ "$have" -gt "$last" ] && { last=$have; t=0; }
    [ "$t" -ge "$PART_TRIES" ] && return 1
    sleep $(( t == 0 ? 1 : (t < 6 ? t * 10 : 60) ))
    t=$(( t + 1 ))
    code=$(curl -s -f --connect-timeout 60 --speed-limit 20000 --speed-time 120 --max-time 14400 -w '%{stderr}%{http_code}' \
                -r $(( s + have ))-"$e" "$url" 2>&1 >> "$p")
    [ "$code" = 206 ] || truncate -s "$have" "$p"   # only a 206 carries our bytes (see above: ENA's 301s)
    case $code in 3??|403|404|410|416) return 1;; esac   # not a file at ENA now: no use retrying
  done
}
pget() {   # url size md5 out
  local url=$1 size=$2 md5=$3 out=$4 i code
  for ((i = 0; i < 10; i++)); do   # a file ENA shows as a directory (301) or lacks (404) would hold the sample ~40 min a pget
    code=$(curl -s -o /dev/null --connect-timeout 60 -r 0-0 -w '%{http_code}' "$url"); [ "$code" != 000 ] && break; sleep 10
  done
  case $code in 3??|403|404|410|416) echo "[$(date '+%F %T')] pget: $url answers $code: not a file at ENA now" >&2; return 1;; esac
  [ "$(cat "$out.parts/npart" 2>/dev/null || echo 16)" = "$NPART" ] || rm -rf "$out.parts"
  mkdir -p "$out.parts"; echo "$NPART" > "$out.parts/npart"
  for ((i = 0; i < NPART; i++)); do
    echo "$url $out.parts/$i $(( size * i / NPART )) $(( size * (i + 1) / NPART - 1 ))"
  done | xargs -P "$NPART" -n 4 bash -c 'part "$@"' _
  for ((i = 0; i < NPART; i++)); do   # a range still short: keep the finished ones for the next pget
    [ "$(stat -c %s "$out.parts/$i" 2>/dev/null || echo 0)" -eq $(( size * (i + 1) / NPART - size * i / NPART )) ] || return 1
  done
  for ((i = 0; i < NPART; i++)); do cat "$out.parts/$i"; done > "$out"
  if [ "$(stat -c %s "$out")" -eq "$size" ] && [ "$(md5sum "$out" | cut -d' ' -f1)" = "$md5" ]; then rm -rf "$out.parts"; return 0; fi
  rm -rf "$out" "$out.parts"; return 1
}
export -f part pget

one() {   # run urls sizes md5s asm
  local r=$1 urls=$2 sizes=$3 md5s=$4 asm=$5 s i f t0 q free
  [ -e "$H/$r" ] || [ -e "$H/.stage/$r" ] || [ -e "$OUT/runs/$r/$r.manifest.json" ] && return 0
  [ -e "$asm" ] || { lg "NO_ASSEMBLY $r $asm"; return 1; }
  while :; do
    [ -e "$H/STOP_REDOWNLOAD" ] && return 0
    q=$(ls -d "$H"/*/READY 2>/dev/null | wc -l); free=$(( $(df --output=avail -B1 "$H" | tail -1) / 1000000000 ))
    [ "$q" -lt "$MAXQ" ] && [ "$free" -ge "$MIN_FREE_GB" ] && break
    sleep 120
  done
  IFS=';' read -r -a U <<< "$urls"; IFS=';' read -r -a S <<< "$sizes"; IFS=';' read -r -a M <<< "$md5s"
  s="$TMPD/$r"; mkdir -p "$s"; t0=$(date +%s)
  for i in 0 1; do
    f=$(basename "${U[$i]}")
    [ -e "$s/$f.ok" ] && continue
    ( cd "$s" && { pget "https://${U[$i]}" "${S[$i]}" "${M[$i]}" "$f" || pget "https://${U[$i]}" "${S[$i]}" "${M[$i]}" "$f"; } ) ||
      { lg "FAIL $r download $f"; return 1; }
    touch "$s/$f.ok"
  done
  rm -f "$s"/*.ok
  if cp "$asm" "$s/.asm.tmp" && mv "$s/.asm.tmp" "$s/$r.min1000.fa.gz" && mv "$s" "$H/$r" && touch "$H/$r/READY"; then
    lg "QUEUED $r $(( S[0] + S[1] )) bytes in $(( $(date +%s) - t0 )) s"
  else
    lg "QUEUE_FAILED $r"; return 1
  fi
}
export -f one
lg "start $LIST ($(wc -l < "$LIST") runs) JOBS=$JOBS MAXQ=$MAXQ"
for pass in 1 2; do
  awk -F'\t' '{print $1, $4, $5, $6, $7}' "$LIST" | xargs -P "$JOBS" -n 5 bash -c 'one "$@"' _
done
lg "finished"
