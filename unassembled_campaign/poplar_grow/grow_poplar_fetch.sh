#!/usr/bin/env bash
# grow_poplar_fetch.sh (runs ON poplar) -- GROW read pairs for poplar's H100 workers (2026-12-03: FM's GPU is off until its PSU is
# replaced, so GROW runs on poplar's H100s and TF). Downloads each sample's raw read pairs from ENA (pget: 16 HTTP ranges per file,
# md5-checked; byte-identical to FM's /mnt/cold/Documents/GROW_raw_metagenomes copies) into $GB/reads/<S>/, then READY.
# Order: meta/samples_poplar.tsv (FM's samples.tsv reversed: TF's worker takes the list from the top, poplar from the bottom).
# Skips a sample that is done (out/<S>/<S>.manifest.json) or claimed (out/<S>/.lock, incl. the stubs FM's grow_poplar_sync.sh
# writes for samples FM/TF took), and samples FM is pushing from its own copies (FM_PUSH marker, grow_poplar_push.sh, since
# 2026-12-03). Waits while MAXQ downloaded samples are unprocessed, while the disk has < MIN_FREE_GB free,
# and until the sample's assembly has arrived from FM (asm/<S>.contigs.fa, pushed by grow_poplar_sync.sh).
# usage (tmux unasm_gfetch): GB=/scratch1/afreiburger/unasm_grow MAXQ=6 JOBS=2 bash grow_poplar_fetch.sh   (stop: touch $GB/reads/STOP_FETCH)
set -uo pipefail
: "${GB:?}"; MAXQ=${MAXQ:-6}; JOBS=${JOBS:-2}; MIN_FREE_GB=${MIN_FREE_GB:-2000}; NPART=${NPART:-16}
export GB MAXQ MIN_FREE_GB NPART
mkdir -p "$GB/reads"
lg() { echo "[$(date '+%F %T %Z')] $*" >> "$GB/reads/fetch.log"; }; export -f lg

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

one() {   # sample
  local S=$1 D=$GB/reads/$1 r line f i t0 q free
  [ -e "$GB/out/$S/$S.manifest.json" ] || [ -e "$GB/out/$S/.lock" ] || [ -e "$D/READY" ] && return 0
  [ -e "$D/FM_PUSH" ] || [ -e "$D.part/FM_PUSH" ] && return 0   # FM is pushing it (grow_poplar_push.sh)
  while :; do
    [ -e "$GB/reads/STOP_FETCH" ] && return 0
    [ -e "$GB/out/$S/.lock" ] && return 0                       # claimed meanwhile (FM/TF stub, or another poplar host)
    [ -e "$D/READY" ] || [ -e "$D/FM_PUSH" ] || [ -e "$D.part/FM_PUSH" ] && return 0   # pushed from FM meanwhile
    q=0; for f in "$GB"/reads/*/READY; do [ -e "$f" ] || continue; i=$(basename "$(dirname "$f")"); [ -e "$GB/out/$i/$i.manifest.json" ] || q=$((q + 1)); done
    free=$(( $(df --output=avail -B1 "$GB/reads" | tail -1) / 1000000000 ))
    [ "$q" -lt "$MAXQ" ] && [ "$free" -ge "$MIN_FREE_GB" ] && [ -s "$GB/asm/$S.contigs.fa" ] && break
    sleep 120
  done
  t0=$(date +%s); mkdir -p "$D.part"
  for r in $(awk -F'\t' -v s="$S" '$1 == s {print $2}' "$GB/meta/sample_runs.tsv"); do
    line=$(awk -F'\t' -v r="$r" '$1 == r' "$GB/meta/grow_ena.tsv")
    [ -n "$line" ] || { lg "FAIL $S: run $r not in grow_ena.tsv"; return 1; }
    IFS=';' read -r -a U <<< "$(cut -f4 <<< "$line")"; IFS=';' read -r -a SZ <<< "$(cut -f5 <<< "$line")"; IFS=';' read -r -a M5 <<< "$(cut -f6 <<< "$line")"
    for i in 0 1; do
      f=$(basename "${U[$i]}")
      [ -e "$D.part/$f.ok" ] && continue
      ( cd "$D.part" && { pget "https://${U[$i]}" "${SZ[$i]}" "${M5[$i]}" "$f" || pget "https://${U[$i]}" "${SZ[$i]}" "${M5[$i]}" "$f"; } ) ||
        { lg "FAIL $S download $f"; return 1; }
      touch "$D.part/$f.ok"
    done
  done
  rm -f "$D.part"/*.ok; rm -rf "$D"
  if mv "$D.part" "$D" && touch "$D/READY"; then lg "READY $S $(du -sb "$D" | cut -f1) bytes in $(( $(date +%s) - t0 )) s"; else lg "QUEUE_FAILED $S"; fi
}
export -f one
lg "start ($(( $(wc -l < "$GB/meta/samples_poplar.tsv") - 1 )) samples) JOBS=$JOBS MAXQ=$MAXQ MIN_FREE_GB=$MIN_FREE_GB"
for pass in 1 2; do
  awk -F'\t' 'NR > 1 {print $1}' "$GB/meta/samples_poplar.tsv" | xargs -P "$JOBS" -n 1 bash -c 'one "$@"' _
done
lg "finished"
