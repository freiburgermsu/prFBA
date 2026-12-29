#!/usr/bin/env bash
# DIAMOND FM/FF probe (PLAN.md). Runs DIAMOND 2.1.11 with CheckM2's command on a query built by build_query.py.
#   bash probe.sh arm MACHINE TAG QUERY_NAME [EXTRA DIAMOND ARGS...]     MACHINE = fm | ff; one arm
#   bash probe.sh anchors                                                 build queries, H1, H2, step-1 logs
# Work folders: FM $WFM (on /mnt/hot), FF ~/runs/diamond_ff_2026-12-29. Every arm: nice 10, 8 threads (THREADS),
# a MemAvailable guard (MINGB, default 40), outputs and logs in WFM/arms/TAG (FF arms copied back). Query files are
# unpublished MAG proteins: they stay in the work folders and are deleted at the end of the investigation.
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
E=/home/freiburger/Documents/salterns_rollout_local/envs/checkm2
DB=/home/freiburger/Documents/salterns_rollout_local/refdata/checkm2/CheckM2_database/uniref100.KO.1.dmnd
WFM=/mnt/hot/magp_diamond_ff_2026-12-29
WFF=runs/diamond_ff_2026-12-29                       # relative to FF's home
FF_E=fm_mirror/home/Documents/salterns_rollout_local/envs/checkm2
FF_DB=fm_mirror/home/Documents/salterns_rollout_local/refdata/checkm2/CheckM2_database/uniref100.KO.1.dmnd
THREADS=${THREADS:-8}; MINGB=${MINGB:-40}
GATE=/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_rf/R2_restored_D_shore.rf_merged/recruit/qc/checkm2/out
log() { echo "[probe $(date '+%F %T %Z')] $*" | tee -a "$WFM/probe.log"; }
args() { echo "blastp --outfmt 6 --max-target-seqs 1 --query $1 -o $2 --threads $THREADS --db $3 --query-cover 80 --subject-cover 80 --id 30 --evalue 1e-05 --block-size 2.0 --tmpdir $4"; }

arm() {
  local m=$1 tag=$2 q=$3; shift 3
  local d=$WFM/arms/$tag; mkdir -p "$d"
  if [ "$m" = fm ]; then
    until [ "$(awk '/MemAvailable/ {print int($2/1048576)}' /proc/meminfo)" -ge "$MINGB" ]; do sleep 30; done
    local t=$d/tmp; mkdir -p "$t"
    log "arm $tag on FM: query $q ${*:-}"
    ( cd "$d" && /usr/bin/time -v nice -n 10 ${PRE:-} "$E/bin/diamond" $(args "$WFM/q/$q.faa" "$d/out.tsv" "$DB" "$t") "$@" ) > "$d/stderr.txt" 2>&1
    echo "rc=$?" >> "$d/stderr.txt"; rm -rf "$t"
  else
    log "arm $tag on FF: query $q ${*:-}"
    ssh FF "until [ \$(awk '/MemAvailable/ {print int(\$2/1048576)}' /proc/meminfo) -ge $MINGB ]; do sleep 30; done
      d=\$HOME/$WFF/arms/$tag; mkdir -p \$d/tmp; cd \$d
      /usr/bin/time -v nice -n 10 ${PRE:-} \$HOME/$FF_E/bin/diamond $(args "\$HOME/$WFF/q/$q.faa" "\$d/out.tsv" "\$HOME/$FF_DB" "\$d/tmp") $* > \$d/stderr.txt 2>&1
      echo rc=\$? >> \$d/stderr.txt; rm -rf \$d/tmp"
    scp -q "FF:$WFF/arms/$tag/*" "$d/" && ssh FF "rm -rf $WFF/arms/$tag"
  fi
  log "arm $tag done: $(tail -1 "$d/stderr.txt"), $(wc -l < "$d/out.tsv") lines, sha256 $(sha256sum "$d/out.tsv" | cut -c1-16)"
}

anchors() {
  mkdir -p "$WFM/q" "$WFM/arms"; ssh FF "mkdir -p $WFF/q $WFF/arms"
  log "queries from $GATE/protein_files"
  "$E/bin/python" "$HERE/build_query.py" "$GATE/protein_files" listdir "$WFM/q/gate_listdir.faa" | tee -a "$WFM/probe.log"
  "$E/bin/python" "$HERE/build_query.py" "$GATE/protein_files" sorted "$WFM/q/gate_sorted.faa" | tee -a "$WFM/probe.log"
  scp -q "$WFM/q/gate_sorted.faa" "FF:$WFF/q/" && ssh FF "sha256sum $WFF/q/gate_sorted.faa" | cut -c1-16 | sed 's/^/FF copy sha256 /' | tee -a "$WFM/probe.log"
  arm fm H1_fm_listdir gate_listdir
  log "H1: FM listdir vs stock .rf_merged DIAMOND_RESULTS.tsv: $(cmp -s "$WFM/arms/H1_fm_listdir/out.tsv" "$GATE/diamond_output/DIAMOND_RESULTS.tsv" && echo byte-equal || echo DIFFERENT)"
  arm fm H2_fm_sorted gate_sorted
  arm ff H2_ff_sorted gate_sorted
  log "H2: FM sorted vs FF sorted: $(diff "$WFM/arms/H2_fm_sorted/out.tsv" "$WFM/arms/H2_ff_sorted/out.tsv" | grep -c '^[<>]') differing lines (diff < and >)"
  arm fm S1v_fm_sorted gate_sorted --verbose --log
  arm ff S1v_ff_sorted gate_sorted --verbose --log
  log "verbose runs equal to the anchor runs: FM $(cmp -s "$WFM/arms/S1v_fm_sorted/out.tsv" "$WFM/arms/H2_fm_sorted/out.tsv" && echo yes || echo NO), FF $(cmp -s "$WFM/arms/S1v_ff_sorted/out.tsv" "$WFM/arms/H2_ff_sorted/out.tsv" && echo yes || echo NO)"
  log "anchors done"
}

case "${1:-}" in
  arm) shift; arm "$@" ;;
  anchors) mkdir -p "$WFM"; anchors ;;
  *) echo "usage: probe.sh anchors | arm fm|ff TAG QUERY [ARGS]" >&2; exit 2 ;;
esac
