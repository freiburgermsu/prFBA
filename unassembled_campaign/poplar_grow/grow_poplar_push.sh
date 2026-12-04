#!/usr/bin/env bash
# grow_poplar_push.sh (runs ON FM, user service grow-poplar-push) -- feeds poplar's GROW H100 workers from FM's own copies of
# the GROW read pairs while ENA is degraded (2026-12-03, Documents session: ENA refuses most connections, and its downloads to
# poplar ran at ~3.5 MB/s per sample). FM -> poplar goes over the one ControlMaster, routed FM -> TF -> login.kbase.us -> poplar
# while Argonne drops FM's own address (since 2026-12-02; see maintenance_2026-12-01/poplar_conn.sh). Measured 2.7-12 MB/s
# in total on the FM -> TF leg, the limit (a second stream on it halves the push), so files go one at a time; direct = faster.
# /mnt/cold/Documents/GROW_raw_metagenomes/<S>/<run>_{1,2}.fastq.gz are the ENA files (ENA's md5 in <file>.md5, checked
# again here before sending), so poplar gets the same bytes grow_poplar_fetch.sh would have downloaded.
# Per sample, in poplar's order (meta/samples_poplar.tsv; an interrupted push of ours first): skip it if done or claimed on
# poplar (out/<S>) or on FM/TF (grow/runs/<S>), queued (reads/<S>), or being downloaded by the fetcher (reads/<S>.part
# without FM_PUSH). Otherwise wait for the fetcher's gates (fewer than MAXQ queued samples unprocessed, MIN_FREE_GB free),
# claim reads/<S>.part with an FM_PUSH marker (grow_poplar_fetch.sh skips such samples), send the assembly if poplar lacks
# it, rsync each read file (--append-verify resumes a cut transfer), then reads/<S>.part -> reads/<S> + READY, logged in
# reads/fetch.log as "READY <S> ... (pushed from FM)". Every poplar call is preceded by `ssh -O check poplar`.
# usage: systemctl --user start grow-poplar-push       stop: systemctl --user stop grow-poplar-push
#        DRY=1 bash grow_poplar_push.sh   (print the next pick and exit)
set -uo pipefail
G=/home/freiburger/Documents/unassembled_nt_lca/grow; GB=/scratch1/afreiburger/unasm_grow
SRC=${SRC:-/mnt/cold/Documents/GROW_raw_metagenomes}; MAXQ=${MAXQ:-6}; MIN_FREE_GB=${MIN_FREE_GB:-2000}
INTERVAL=${INTERVAL:-300}; DRY=${DRY:-}
log() { echo "[$(date '+%F %T')] $*"; }
up() { ssh -O check poplar >/dev/null 2>&1 < /dev/null; }
P() { up && timeout "${T:-300}" ssh -o BatchMode=yes poplar "$@" < /dev/null; }
declare -A SKIP=()

state() {   # poplar: q <n>, free <GB>, busy <S>, mine <S>, asm <S>
  up && timeout 300 ssh -o BatchMode=yes poplar "GB=$GB bash -s" <<'EOS'
cd "$GB" || exit 1
q=0; for f in reads/*/READY; do [ -e "$f" ] || continue; i=$(basename "$(dirname "$f")"); [ -e "out/$i/$i.manifest.json" ] || q=$((q + 1)); done
echo "q $q"; echo "free $(( $(df --output=avail -B1 reads | tail -1) / 1000000000 ))"
for d in out/*/; do [ -d "$d" ] || continue; S=$(basename "$d"); if [ -e "$d/$S.manifest.json" ] || [ -e "$d/.lock" ]; then echo "busy $S"; fi; done
for d in reads/*/; do [ -d "$d" ] || continue; b=$(basename "$d")
  case $b in *.part) if [ -e "$d/FM_PUSH" ]; then echo "mine ${b%.part}"; else echo "busy ${b%.part}"; fi;; *) echo "busy $b";; esac
done
for f in asm/*.contigs.fa; do [ -e "$f" ] && echo "asm $(basename "$f" .contigs.fa)"; done
EOS
}

push_one() {   # S r1list r2list
  local S=$1 f b t0 sz psz
  local files=() ; IFS=',' read -r -a A <<< "$2"; IFS=',' read -r -a B <<< "$3"
  for f in "${A[@]}" "${B[@]}"; do files+=("$(basename "$f")"); done
  for b in "${files[@]}"; do   # all local, all matching ENA's md5
    [ -s "$SRC/$S/$b" ] && [ -s "$SRC/$S/$b.md5" ] || { log "$S: $SRC/$S/$b or its .md5 missing; skipped"; SKIP[$S]=1; return 1; }
  done
  [ -n "$DRY" ] && { log "DRY: would push $S: ${files[*]} ($(du -cb "${files[@]/#/$SRC/$S/}" | tail -1 | cut -f1) bytes)"; return 0; }
  P "mkdir $GB/reads/$S.part 2>/dev/null && touch $GB/reads/$S.part/FM_PUSH || [ -e $GB/reads/$S.part/FM_PUSH ]" ||
    { log "$S: taken by the fetcher meanwhile"; return 1; }
  t0=$(date +%s)
  if [ -z "${ASM[$S]:-}" ]; then
    up && timeout 7200 rsync -a -e "ssh -o BatchMode=yes" --timeout=600 "$G/assemblies/$S.contigs.fa" "poplar:$GB/asm/.$S.contigs.fa.part" < /dev/null &&
      P "mv $GB/asm/.$S.contigs.fa.part $GB/asm/$S.contigs.fa" || { log "$S: assembly transfer failed"; return 1; }
    log "assembly $S -> poplar"
  fi
  for b in "${files[@]}"; do
    [ "$(md5sum < "$SRC/$S/$b" | cut -d' ' -f1)" = "$(cut -d' ' -f1 "$SRC/$S/$b.md5")" ] ||
      { log "$S: $b does not match ENA's md5; skipped"; SKIP[$S]=1; return 1; }
    sz=$(stat -c %s "$SRC/$S/$b")
    psz=$(P "stat -c %s $GB/reads/$S.part/$b 2>/dev/null || echo 0") || return 1
    if [ "$psz" != "$sz" ]; then
      up && timeout 21600 rsync --append-verify -e "ssh -o BatchMode=yes" --timeout=600 "$SRC/$S/$b" "poplar:$GB/reads/$S.part/$b" < /dev/null ||
        { log "$S: rsync of $b failed; resumes next round"; return 1; }
      psz=$(P "stat -c %s $GB/reads/$S.part/$b 2>/dev/null || echo 0") || return 1
      [ "$psz" = "$sz" ] || { log "$S: $b is $psz bytes on poplar, $sz here; resumes next round"; return 1; }
    fi
  done
  P "cd $GB/reads && rm -rf $S && mv $S.part $S && touch $S/READY && rm -f $S/FM_PUSH &&
     echo \"[\$(date '+%F %T %Z')] READY $S \$(du -sb $S | cut -f1) bytes in $(( $(date +%s) - t0 )) s (pushed from FM by grow_poplar_push.sh)\" >> fetch.log" ||
    { log "$S: queueing on poplar failed"; return 1; }
  log "READY $S on poplar in $(( $(date +%s) - t0 )) s"
}

log "grow-poplar-push start (MAXQ $MAXQ, MIN_FREE_GB $MIN_FREE_GB, source $SRC)"
while :; do
  st=$(state) || { sleep "$INTERVAL"; continue; }
  declare -A BUSY=() MINE=() ASM=(); q=99; free=0
  while read -r k v; do
    case $k in q) q=$v;; free) free=$v;; busy) BUSY[$v]=1;; mine) MINE[$v]=1;; asm) ASM[$v]=1;; esac
  done <<< "$st"
  pick=""; mine=""
  while IFS=$'\t' read -r S r1 r2 rest; do
    [ -n "${SKIP[$S]:-}" ] || [ -n "${BUSY[$S]:-}" ] && continue
    [ -e "$G/runs/$S/$S.manifest.json" ] || [ -d "$G/runs/$S/.lock" ] && continue
    if [ -n "${MINE[$S]:-}" ]; then mine="$S"$'\t'"$r1"$'\t'"$r2"; break; fi
    [ -z "$pick" ] && pick="$S"$'\t'"$r1"$'\t'"$r2"
  done < <(tail -n +2 "$G/meta/samples_poplar.tsv")
  pick=${mine:-$pick}
  if [ -z "$pick" ]; then log "nothing left to push"; [ -n "$DRY" ] && exit 0; sleep 3600; continue; fi
  if [ -z "$mine" ] && { [ "$q" -ge "$MAXQ" ] || [ "$free" -lt "$MIN_FREE_GB" ]; }; then
    [ -n "$DRY" ] && { log "DRY: gate closed (q $q, free $free GB); next would be ${pick%%$'\t'*}"; exit 0; }
    sleep "$INTERVAL"; continue
  fi
  IFS=$'\t' read -r S r1 r2 <<< "$pick"
  push_one "$S" "$r1" "$r2" || sleep 60
  [ -n "$DRY" ] && exit 0
done
