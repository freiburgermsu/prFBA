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


part() {   # url partfile start end   (verbatim from reasm1k_driver.sh)
  local url=$1 p=$2 s=$3 e=$4 want have t; want=$(( e - s + 1 ))
  for t in 1 2 3 4 5 6 7 8; do
    have=$(stat -c %s "$p" 2>/dev/null || echo 0)
    [ "$have" -eq "$want" ] && return 0
    [ "$have" -gt "$want" ] && { rm -f "$p"; have=0; }
    curl -s -L --max-time 14400 -r $(( s + have ))-"$e" "$url" >> "$p"; sleep $(( t * 10 ))
  done
  [ "$(stat -c %s "$p" 2>/dev/null || echo 0)" -eq "$want" ]
}
pget() {   # url size md5 out
  local url=$1 size=$2 md5=$3 out=$4 i
  mkdir -p "$out.parts"
  for ((i = 0; i < NPART; i++)); do
    echo "$url $out.parts/$i $(( size * i / NPART )) $(( size * (i + 1) / NPART - 1 ))"
  done | xargs -P "$NPART" -n 4 bash -c 'part "$@"' _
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
