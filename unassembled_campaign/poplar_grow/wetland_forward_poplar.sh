#!/bin/bash
# wetland_forward_poplar.sh (runs ON FM, user service wetland-forward-poplar) -- 2026-12-03: FM's GPU is off until its PSU is
# replaced, so the wetland runs that the FM and TF re-assembly drivers finish after the GPU hook (2026-12-02 22:20) go to poplar's
# H100 workers instead of unasm-wetland-fm. Per run: its 1 kb assembly (collected on FM in ~/gtdbtk_kbase/reasm/ by
# collect_reasm1k.sh) is copied to poplar asm/, and its ENA line (the drivers' lists) plus that path is appended to poplar
# meta/fmtf_forward.tsv, which poplar's tmux unasm_fwd feeds to redownload_handoff.sh: the reads are re-downloaded from ENA on
# poplar, so nothing large crosses the ~5 MB/s FM-poplar link. FM's handoff queue (wetland/handoff/, cap 4) is left alone: once
# it is full the drivers delete reads as before (HANDOFF_SKIP). Every poplar call is preceded by `ssh -O check poplar`.
set -uo pipefail
M=/home/freiburger/Documents/maintenance_2026-12-03; ST=$M/wetland_forwarded.tsv; touch "$ST"
REASM=/home/freiburger/gtdbtk_kbase/reasm; PW=/scratch1/afreiburger/unasm_wetland
HOOK=${HOOK:-2026-12-02 22:20:00}; INTERVAL=${INTERVAL:-1200}
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
log() { echo "[$(date '+%F %T')] $*"; }
up() { ssh -O check poplar >/dev/null 2>&1 < /dev/null; }
# every ssh/rsync inside the `while read` loop gets < /dev/null: ssh otherwise swallows the rest of the run list (2026-12-03 fix)
log "wetland-forward-poplar start (hook $HOOK, interval ${INTERVAL}s)"
while :; do
  { awk -v h="$HOOK" '$3 == "DONE" { t = substr($0, 2, 19); if (t >= h) print $4 }' /home/freiburger/gtdbtk_kbase/reasm1k_work/events.log
    timeout 60 ssh -o BatchMode=yes TF "cat /home/andrew/tf_runs/wetland_reasm1k/events.log" 2>/dev/null \
      | awk -v h="$HOOK" '$3 == "DONE" { t = substr($0, 2, 19); if (t >= h) print $4 }'
  } | sort -u > "$TMP/done"
  cut -f1 "$ST" | sort -u > "$TMP/sent"
  comm -23 "$TMP/done" "$TMP/sent" > "$TMP/new"
  while read -r r; do
    asm=$REASM/$r.min1000.fa.gz
    [ -s "$asm" ] || continue                                     # not collected onto FM yet: next round
    line=$(cat /home/freiburger/gtdbtk_kbase/reasm1k_work/lists/*.tsv /home/freiburger/gtdbtk_kbase/reasm1k_list_*.tsv 2>/dev/null \
           | awk -F'\t' -v r="$r" '$1 == r && NF == 6 { print; exit }')
    [ -n "$line" ] || { log "$r: no ENA line in the driver lists; skipped"; continue; }
    up || break
    if timeout 1800 rsync -a --timeout=600 "$asm" "poplar:$PW/asm/.$r.min1000.fa.gz.part" < /dev/null \
       && up && timeout 120 ssh -n -o BatchMode=yes poplar "mv $PW/asm/.$r.min1000.fa.gz.part $PW/asm/$r.min1000.fa.gz && printf '%s\t%s\n' \"$line\" $PW/asm/$r.min1000.fa.gz >> $PW/meta/fmtf_forward.tsv"; then
      printf '%s\t%s\n' "$r" "$(date '+%F %T')" >> "$ST"; log "forwarded $r to poplar"
    else log "$r: forward failed; retrying next round"; fi
  done < "$TMP/new"
  sleep "$INTERVAL"
done
