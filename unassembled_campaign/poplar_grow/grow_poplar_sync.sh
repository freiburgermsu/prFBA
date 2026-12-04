#!/bin/bash
# grow_poplar_sync.sh (runs ON FM, user service grow-poplar-sync) -- FM <-> poplar bookkeeping for GROW on poplar's H100s
# (2026-12-03: FM's GPU is off until its PSU is replaced). Every $INTERVAL s, only while the poplar ControlMaster is up: every
# poplar call is preceded by `ssh -O check poplar` (never a fresh login; see the poplar-login-lockout notes).
#   1. FM/TF -> poplar claims: every sample done or claimed in FM's grow/runs (TF's unasm-grow-tf) gets a claim stub out/<S>/.lock
#      (owner "FM-sync ...") on poplar, so poplar's fetcher and workers skip it; stubs whose FM/TF claim is gone are released;
#   2. poplar -> FM claims: every sample a poplar worker holds gets a stub grow/runs/<S>/.lock (owner "poplar ...") on FM, so TF's
#      worker skips it; a stub whose poplar claim is gone (failed there) is removed;
#   3. results: each sample finished on poplar is copied into grow/runs/<S>/ (the manifest last), then its FM stub is removed;
#   4. assemblies: the next $AHEAD pending samples in poplar's order get asm/<S>.contigs.fa on poplar (47 GB in all at ~5 MB/s).
set -uo pipefail
G=/home/freiburger/Documents/unassembled_nt_lca/grow; GB=/scratch1/afreiburger/unasm_grow
INTERVAL=${INTERVAL:-600}; AHEAD=${AHEAD:-10}
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
log() { echo "[$(date '+%F %T')] $*"; }
up() { ssh -O check poplar >/dev/null 2>&1 < /dev/null; }
# every ssh/rsync inside a `while read` loop gets < /dev/null: ssh otherwise swallows the rest of the loop's input (2026-12-03 fix)
P() { up && timeout "${T:-300}" ssh -o BatchMode=yes poplar "$@"; }
log "grow-poplar-sync start (interval ${INTERVAL}s, assemblies ahead $AHEAD)"
while :; do
  if ! up; then sleep "$INTERVAL"; continue; fi
  # 1. FM/TF claims and results -> stubs on poplar (and release stubs FM/TF no longer hold)
  for d in "$G"/runs/*/; do S=$(basename "$d")
    if [ -e "$d/$S.manifest.json" ]; then echo "$S"
    elif [ -d "$d/.lock" ] && ! grep -q '^poplar' "$d/.lock/owner" 2>/dev/null; then echo "$S"; fi
  done > "$TMP/fmtf"
  P "cat > $GB/meta/fmtf_claims.txt" < "$TMP/fmtf" || { sleep "$INTERVAL"; continue; }
  P "cd $GB/out && while read -r S; do [ -e \$S/\$S.manifest.json ] || [ -d \$S/.lock ] || { mkdir -p \$S && mkdir \$S/.lock 2>/dev/null && echo 'FM-sync: done or claimed on FM/TF' > \$S/.lock/owner && echo stub \$S; }; done < $GB/meta/fmtf_claims.txt;
     for d in */; do S=\${d%/}; grep -q '^FM-sync' \$S/.lock/owner 2>/dev/null || continue; grep -qx \"\$S\" $GB/meta/fmtf_claims.txt || { rm -rf \$S/.lock; echo released \$S; }; done" \
    | sed 's/^/  poplar: /'
  # 2./3. poplar claims and results -> FM
  P "cd $GB/out && for d in */; do S=\${d%/}; if [ -e \$S/\$S.manifest.json ]; then echo done \$S; elif [ -d \$S/.lock ] && ! grep -q '^FM-sync' \$S/.lock/owner 2>/dev/null; then echo claim \$S; fi; done" > "$TMP/pop" \
    || { sleep "$INTERVAL"; continue; }
  while read -r k S; do
    D=$G/runs/$S
    case $k in
      claim) [ -e "$D/$S.manifest.json" ] || [ -d "$D/.lock" ] || { mkdir -p "$D" && mkdir "$D/.lock" 2>/dev/null && echo "poplar: claimed there (stub by grow_poplar_sync.sh)" > "$D/.lock/owner" && log "claim stub on FM: $S"; } ;;
      done) [ -e "$D/$S.manifest.json" ] && continue
            if [ -d "$D/.lock" ] && ! grep -q '^poplar' "$D/.lock/owner" 2>/dev/null; then log "WARNING: $S done on poplar but claimed on FM/TF; not copied"; continue; fi
            mkdir -p "$D"
            # --partial-dir: a copy cut by the 2 h timeout keeps its partial files, so the next round resumes instead of starting the
            # file over (pringlecreek's results were 14 GB, one file 8.2 GB, arriving at ~1.3 MB/s via TF; 2026-12-03 8:15 PM CST)
            if up && timeout 7200 rsync -a --timeout=600 --partial-dir=.rsync-partial --exclude=.lock --exclude="$S.manifest.json" "poplar:$GB/out/$S/" "$D/" < /dev/null \
               && up && timeout 600 rsync -a --timeout=300 "poplar:$GB/out/$S/$S.manifest.json" "$D/" < /dev/null; then
              rm -rf "$D/.lock"; log "results of $S copied from poplar ($(du -sh "$D" | cut -f1))"
            else log "copy of $S from poplar incomplete; retrying next round"; fi ;;
    esac
  done < "$TMP/pop"
  for d in "$G"/runs/*/; do S=$(basename "$d")
    [ -d "$d/.lock" ] && grep -q '^poplar' "$d/.lock/owner" 2>/dev/null || continue
    grep -qE "^(claim|done) $S\$" "$TMP/pop" || { rm -rf "$d/.lock"; log "poplar no longer holds $S: FM stub removed"; }
  done
  # 4. assemblies ahead of poplar's fetcher, in poplar's order
  P "ls $GB/asm" > "$TMP/asm" || { sleep "$INTERVAL"; continue; }
  n=0
  while IFS=$'\t' read -r S rest; do
    [ "$n" -ge "$AHEAD" ] && break
    [ -e "$G/runs/$S/$S.manifest.json" ] || [ -d "$G/runs/$S/.lock" ] && continue
    n=$((n + 1))
    grep -qx "$S.contigs.fa" "$TMP/asm" && continue
    if up && timeout 3600 rsync -az --timeout=600 "$G/assemblies/$S.contigs.fa" "poplar:$GB/asm/.$S.contigs.fa.part" < /dev/null \
       && P "mv $GB/asm/.$S.contigs.fa.part $GB/asm/$S.contigs.fa" < /dev/null; then log "assembly $S -> poplar"; else log "assembly $S: transfer failed"; fi
  done < <(tail -n +2 "$G/meta/samples_poplar.tsv")
  sleep "$INTERVAL"
done
