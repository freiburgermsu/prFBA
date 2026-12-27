#!/usr/bin/env bash
# Staging rebuild of a depth-100 deployment with function strings (2026-12-24, PrGR):
#   selection key role, content = consensus vote keyed on roles, BV-BRC records only,
#   E3 pricing in the function namespace (--content-pricing e3, --pfunc kn),
#   species-count domain filter (--domain-filter species).
# Code: the fv-domain worktree ~/Documents/prFBA-fvdom (uncommitted). Nothing here uploads,
# nothing writes into a project folder, the shared genome cache, the shared function-record
# store, its index or its catalogue:
#   * outputs           $STAGE/$DEP/synthetic_genomes_fv_bvbrc_d100/        (must be new/empty)
#   * genome cache      $SYN.genome_cache_overlay/ (symlinks to prFBA/bvbrc_cache/kbase_genome_cache;
#                       a genome fetched by the build is written here only, by os.replace)
#   * record index      $STAGE/store/fv_index.sqlite (a copy of fvbuild/core/fv_index.sqlite)
#   * fetched records   $STAGE/store/fetched/
#   * clade catalogue   $STAGE/store/e3_clade_catalogue_fv.json (a copy, brought up to date here)
# Usage: run_fv_stage.sh DEP MODE      DEP = codif | emilykin, MODE = dryrun | smoke | full
#   dryrun: list the function records the build needs and the store lacks ($STAGE/$DEP/missing.txt)
#   smoke : the first $LIMIT ASVs into $STAGE/$DEP/smoke/
#   full  : every ASV, then deployment_stats.py and write_mapping_provenance.py
set -u
DEP=${1:?DEP}; MODE=${2:?MODE}
PY=/home/freiburger/Documents/py_venv/bin/python
TREE=/home/freiburger/Documents/prFBA-fvdom
STAGE=/home/freiburger/prfba_funcvote/deploy_fv/staging
SHARED_CACHE=/home/freiburger/Documents/prFBA/bvbrc_cache/kbase_genome_cache
RECORDS=/home/freiburger/prfba_funcvote/function_cache/fv1/records
FETCHED=$STAGE/store/fetched
INDEX=$STAGE/store/fv_index.sqlite
CAT=$STAGE/store/e3_clade_catalogue_fv.json
DMAP=/home/freiburger/prfba_funcvote/deploy_fv/domain_map.json
PROCS=${PROCS:-8}; IOW=${IOW:-4}; LIMIT=${LIMIT:-60}
DOMF=${DOMF:-species}   # DOMF=none: the dry run of the role selection WITHOUT the filter (for the comparison)
case "$DEP" in
  codif)    PROJ=/home/freiburger/Documents/codiffusion_bioreactor;;
  emilykin) PROJ=/home/freiburger/Documents/EmilyKin;;
  *) echo "unknown DEP $DEP"; exit 2;;
esac
HITS=$PROJ/bvbrc_alignment_hits_d100/asv_top20_alignment_hits.json
case "$DEP" in
  codif)    FASTA=$PROJ/new_data/dna-sequences_codif_all.fasta; TAXCSV=$PROJ/new_data/taxonomy_codif_all.csv;;
  emilykin) FASTA=$PROJ/asvs.fasta; TAXCSV=$PROJ/bvbrc_embedding_hits/inputs/taxonomy.csv;;
esac
UNION=$PROJ/synthetic_genomes_bvbrc_d100   # read only: the production build's provenance texts
case "$MODE" in
  dryrun|full|provenance) SYN=$STAGE/$DEP/synthetic_genomes_fv_bvbrc_d100;;
  smoke) SYN=$STAGE/$DEP/smoke/synthetic_genomes_fv_bvbrc_d100;;
  *) echo "unknown MODE $MODE"; exit 2;;
esac
OVERLAY=$STAGE/$DEP/synthetic_genomes_fv_bvbrc_d100.genome_cache_overlay
SEL=$SYN/asv_reference_selection_d100.json
log() { echo "$(date '+%H:%M:%S') [$DEP $MODE] $*"; }
cd "$TREE" || exit 2
log "tree $TREE @ $(git rev-parse --short HEAD) ($(git status --porcelain -- '*.py' '*.sh' | wc -l) uncommitted .py/.sh)"

# the shared caches must not change: stamp them now, compare at the end
STAMP=$(mktemp "$STAGE/$DEP/.stamp.XXXXXX")
shared_check() {
  local n
  n=$(find "$SHARED_CACHE" -maxdepth 1 -newer "$STAMP" -print 2>/dev/null | head -5)
  [ -z "$n" ] || { log "[FAIL] the shared genome cache changed: $n"; return 1; }
  n=$(find "$RECORDS" -maxdepth 1 -newer "$STAMP" -print 2>/dev/null | head -5)
  [ -z "$n" ] || { log "[FAIL] the shared record store changed: $n"; return 1; }
  for f in /home/freiburger/prfba_funcvote/fvbuild/core/fv_index.sqlite \
           /home/freiburger/prfba_funcvote/function_cache/e3_clade_catalogue_fv.json; do
    [ "$f" -nt "$STAMP" ] && { log "[FAIL] $f changed"; return 1; }
  done
  log "shared caches unchanged"
}

overlay_setup() {
  if [ ! -d "$OVERLAY" ]; then
    mkdir -p "$OVERLAY" || return 2
    printf 'PrGR function-string staging overlay of %s, created %s\n' "$SHARED_CACHE" "$(date -Is)" \
      > "$OVERLAY/.prfba_vote_overlay"
  fi
  [ -f "$OVERLAY/.prfba_vote_overlay" ] || { log "[abort] $OVERLAY has no marker"; return 2; }
  cp -as --update=none "$SHARED_CACHE/." "$OVERLAY/" || return 2
  log "overlay $OVERLAY: $(find "$OVERLAY" -maxdepth 1 -type l | wc -l) symlinks, $(find "$OVERLAY" -maxdepth 1 -type f ! -name '.*' | wc -l) local files"
}

FDIRS=(--content-function-dir "$RECORDS")
[ -n "$(ls -A "$FETCHED" 2>/dev/null)" ] && FDIRS+=(--content-function-dir "$FETCHED")
ARGS=(--hits "$HITS" --selection-key role --content vote --content-key role --content-sources bvbrc
      --content-pricing e3 --pfunc kn --domain-filter "$DOMF"
      "${FDIRS[@]}" --content-function-index "$INDEX" --content-catalogue "$CAT"
      --genome-cache-dir "$OVERLAY")
[ "$DOMF" = species ] && ARGS+=(--domain-map "$DMAP")
[ "$DOMF" = species ] || [ "$MODE" = dryrun ] || { echo "DOMF=$DOMF only for the dry run"; exit 2; }
SFX=""; [ "$DOMF" = species ] || SFX="_$DOMF"

rc=0
case "$MODE" in
  dryrun)
    mkdir -p "$STAGE/$DEP/dryrun_out$SFX"
    $PY build_synthetic_genomes_parallel.py "${ARGS[@]}" --out-dir "$STAGE/$DEP/dryrun_out$SFX" \
        --selection-out "$STAGE/$DEP/dryrun_out$SFX/sel.json" \
        --content-function-dry-run "$STAGE/$DEP/missing$SFX.txt"
    rc=$?
    log "dry run (domain filter $DOMF) exit $rc; missing: $(wc -l < "$STAGE/$DEP/missing$SFX.txt" 2>/dev/null || echo '?')"
    ;;
  smoke|full)
    overlay_setup || exit 2
    lim=(); [ "$MODE" = smoke ] && lim=(--limit "$LIMIT")
    if [ -e "$SYN" ] && [ -n "$(ls -A "$SYN")" ]; then log "[abort] $SYN is not empty"; exit 2; fi
    mkdir -p "$SYN"
    $PY deployment_d100/build_d100.py "${ARGS[@]}" "${lim[@]}" --out-dir "$SYN" --selection-out "$SEL" \
        --procs "$PROCS" --io-workers "$IOW"
    rc=$?
    log "build exit $rc"
    if [ $rc -eq 0 ]; then
      $PY /home/freiburger/prfba_funcvote/fvbuild/integrate/check_build.py "$SYN"; c=$?
      log "check_build exit $c"; [ $c -eq 0 ] || rc=$c
    fi
    if [ $rc -eq 0 ] && [ "$MODE" = full ]; then
      $PY deployment_d100/deployment_stats.py --selection "$SEL" --hits "$HITS" \
          --provenance-dir "$SYN/provenance" --out "$SYN/deployment_stats_d100.json" --force; c=$?
      log "deployment_stats exit $c"; [ $c -eq 0 ] || rc=$c
    fi
    ;;
  provenance)
    [ -s "$SYN/synthetic_genome_manifest.json" ] || { log "[abort] no build in $SYN"; exit 2; }
    dsname=$($PY -c "import json,sys; print(json.load(open(sys.argv[1]))['dataset']['name'])" "$UNION/mapping_provenance.json")
    amethod=$($PY -c "import json,sys; print(json.load(open(sys.argv[1]))['stages']['1_alignment']['method'])" "$UNION/mapping_provenance.json")
    dsname="$dsname, function-string (role) selection and consensus-vote gene content, species-count domain filter, STAGING (not uploaded)"
    bcmd="bash ~/prfba_funcvote/deploy_fv/staging/run_fv_stage.sh $DEP full: $PY deployment_d100/build_d100.py ${ARGS[*]} --out-dir $SYN --selection-out $SEL --procs $PROCS --io-workers $IOW (PrGR staging build from the fv-domain worktree $TREE @ $(git rev-parse --short HEAD), uncommitted changes; private genome-cache overlay of symlinks to $SHARED_CACHE, which is never written)"
    $PY write_mapping_provenance.py --hits "$HITS" --selection "$SEL" --genome-dir "$SYN" \
        --asv-fasta "$FASTA" --taxonomy-csv "$TAXCSV" --genome-cache-dir "$OVERLAY" \
        --record-depth 100 --alignment-script align_hits.py --dataset-name "$dsname" \
        --alignment-method "$amethod" --build-command "$bcmd" \
        --build-log /home/freiburger/prfba_funcvote/deploy_fv/log/build_$DEP.log
    rc=$?
    log "write_mapping_provenance exit $rc"
    ;;
esac
shared_check || rc=1
rm -f "$STAMP"
log "DONE rc=$rc"
exit $rc
