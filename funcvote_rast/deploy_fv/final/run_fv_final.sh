#!/usr/bin/env bash
# FINAL rebuild of a depth-100 deployment with function strings (PrGR, 2026-12-24), from the
# COMMITTED and PUSHED fv-domain branch (a4fc044) in ~/Documents/prFBA-fvdom. Andrew approved the
# staged set and its upload at about 9:10 PM CST on 2026-12-24.
#   selection key role, content = consensus vote keyed on roles, BV-BRC records only,
#   E3 pricing in the function namespace (--content-pricing e3, --pfunc kn),
#   species-count domain filter (--domain-filter species).
# Same inputs as the staged build in ../staging, so every per-ASV file must come out identical:
#   * function records  fv1/records + staging/store/fetched, index + catalogue in staging/store
#   * genome cache      a private overlay COPIED from the staged one (symlinks to the shared cache
#                       plus the genome dicts the staged build fetched), so nothing is fetched
#   * outputs           $FINAL/$DEP/synthetic_genomes_fv_bvbrc_d100/   (must be new/empty)
# Nothing here uploads or writes into a project folder, the shared genome cache or the shared
# record store. Refuses to run when the tree is not clean at the pushed commit.
# Usage: run_fv_final.sh DEP      DEP = codif | emilykin
set -u
DEP=${1:?DEP}
PY=/home/freiburger/Documents/py_venv/bin/python
TREE=/home/freiburger/Documents/prFBA-fvdom
WANT=a4fc044cdbf8de200c2914fa2708d6407a001028
STAGE=/home/freiburger/prfba_funcvote/deploy_fv/staging
FINAL=/home/freiburger/prfba_funcvote/deploy_fv/final
SHARED_CACHE=/home/freiburger/Documents/prFBA/bvbrc_cache/kbase_genome_cache
RECORDS=/home/freiburger/prfba_funcvote/function_cache/fv1/records
FETCHED=$STAGE/store/fetched
INDEX=$STAGE/store/fv_index.sqlite
CAT=$STAGE/store/e3_clade_catalogue_fv.json
DMAP=/home/freiburger/prfba_funcvote/deploy_fv/domain_map.json
PROCS=${PROCS:-8}; IOW=${IOW:-4}
case "$DEP" in
  codif)    PROJ=/home/freiburger/Documents/codiffusion_bioreactor
            FASTA=$PROJ/new_data/dna-sequences_codif_all.fasta; TAXCSV=$PROJ/new_data/taxonomy_codif_all.csv;;
  emilykin) PROJ=/home/freiburger/Documents/EmilyKin
            FASTA=$PROJ/asvs.fasta; TAXCSV=$PROJ/bvbrc_embedding_hits/inputs/taxonomy.csv;;
  *) echo "unknown DEP $DEP"; exit 2;;
esac
HITS=$PROJ/bvbrc_alignment_hits_d100/asv_top20_alignment_hits.json
UNION=$PROJ/synthetic_genomes_bvbrc_d100   # read only: the production build's provenance texts
SYN=$FINAL/$DEP/synthetic_genomes_fv_bvbrc_d100
OVERLAY=$SYN.genome_cache_overlay
SOVERLAY=$STAGE/$DEP/synthetic_genomes_fv_bvbrc_d100.genome_cache_overlay
SEL=$SYN/asv_reference_selection_d100.json
BLOG=$FINAL/log/build_$DEP.log
log() { echo "$(date '+%H:%M:%S') [$DEP final] $*"; }
cd "$TREE" || exit 2

clean_check() {
  local head dirty
  head=$(git rev-parse HEAD)
  dirty=$(git status --porcelain --untracked-files=normal | grep -v '^!!' | head -5)
  [ "$head" = "$WANT" ] || { log "[abort] tree at $head, want $WANT"; return 1; }
  [ -z "$dirty" ] || { log "[abort] tree not clean: $dirty"; return 1; }
  git branch -r --contains "$WANT" | grep -q origin/fv-domain || { log "[abort] $WANT not on origin/fv-domain"; return 1; }
  log "tree clean at $(git rev-parse --short HEAD), on origin/fv-domain"
}
clean_check || exit 2

STAMP=$(mktemp "$FINAL/$DEP/.stamp.XXXXXX")
shared_check() {
  local n f
  n=$(find "$SHARED_CACHE" -maxdepth 1 -newer "$STAMP" -print 2>/dev/null | head -5)
  [ -z "$n" ] || { log "[FAIL] the shared genome cache changed: $n"; return 1; }
  n=$(find "$RECORDS" "$FETCHED" -maxdepth 1 -newer "$STAMP" -print 2>/dev/null | head -5)
  [ -z "$n" ] || { log "[FAIL] a record store changed: $n"; return 1; }
  for f in "$INDEX" "$CAT" /home/freiburger/prfba_funcvote/fvbuild/core/fv_index.sqlite \
           /home/freiburger/prfba_funcvote/function_cache/e3_clade_catalogue_fv.json "$DMAP"; do
    [ "$f" -nt "$STAMP" ] && { log "[FAIL] $f changed"; return 1; }
  done
  n=$(find "$OVERLAY" -maxdepth 1 -newer "$STAMP" ! -name '.*' -print 2>/dev/null | head -5)
  [ -z "$n" ] || { log "[note] the overlay received files (genomes fetched): $n"; }
  log "shared caches and inputs unchanged"
}

if [ -e "$SYN" ] && [ -n "$(ls -A "$SYN")" ]; then log "[abort] $SYN is not empty"; exit 2; fi
[ -f "$SOVERLAY/.prfba_vote_overlay" ] || { log "[abort] no staged overlay $SOVERLAY"; exit 2; }
if [ ! -d "$OVERLAY" ]; then
  cp -a "$SOVERLAY" "$OVERLAY" || exit 2
  printf 'PrGR function-string FINAL overlay of %s, copied %s from %s\n' "$SHARED_CACHE" "$(date -Is)" "$SOVERLAY" \
    >> "$OVERLAY/.prfba_vote_overlay"
fi
cp -as --update=none "$SHARED_CACHE/." "$OVERLAY/" || exit 2
log "overlay $OVERLAY: $(find "$OVERLAY" -maxdepth 1 -type l | wc -l) symlinks, $(find "$OVERLAY" -maxdepth 1 -type f ! -name '.*' | wc -l) local files"
mkdir -p "$SYN"

ARGS=(--hits "$HITS" --selection-key role --content vote --content-key role --content-sources bvbrc
      --content-pricing e3 --pfunc kn --domain-filter species --domain-map "$DMAP"
      --content-function-dir "$RECORDS" --content-function-dir "$FETCHED"
      --content-function-index "$INDEX" --content-catalogue "$CAT"
      --genome-cache-dir "$OVERLAY")
rc=0
$PY deployment_d100/build_d100.py "${ARGS[@]}" --out-dir "$SYN" --selection-out "$SEL" \
    --procs "$PROCS" --io-workers "$IOW" >> "$BLOG" 2>&1
rc=$?
log "build exit $rc"
if [ $rc -eq 0 ]; then
  $PY /home/freiburger/prfba_funcvote/fvbuild/integrate/check_build.py "$SYN"; rc=$?
  log "check_build exit $rc"
fi
if [ $rc -eq 0 ]; then
  $PY deployment_d100/deployment_stats.py --selection "$SEL" --hits "$HITS" \
      --provenance-dir "$SYN/provenance" --out "$SYN/deployment_stats_d100.json" --force; rc=$?
  log "deployment_stats exit $rc"
fi
if [ $rc -eq 0 ]; then
  clean_check || rc=2
fi
if [ $rc -eq 0 ]; then
  dsname=$($PY -c "import json,sys; print(json.load(open(sys.argv[1]))['dataset']['name'])" "$UNION/mapping_provenance.json")
  amethod=$($PY -c "import json,sys; print(json.load(open(sys.argv[1]))['stages']['1_alignment']['method'])" "$UNION/mapping_provenance.json")
  dsname="$dsname, function-string (role) selection and consensus-vote gene content, species-count domain filter"
  bcmd="bash ~/prfba_funcvote/deploy_fv/final/run_fv_final.sh $DEP: $PY deployment_d100/build_d100.py ${ARGS[*]} --out-dir $SYN --selection-out $SEL --procs $PROCS --io-workers $IOW (PrGR build from the fv-domain branch at $(git rev-parse --short HEAD), committed and pushed; private genome-cache overlay of symlinks to $SHARED_CACHE plus genome dicts fetched for the staged build; the shared cache is never written)"
  $PY write_mapping_provenance.py --hits "$HITS" --selection "$SEL" --genome-dir "$SYN" \
      --asv-fasta "$FASTA" --taxonomy-csv "$TAXCSV" --genome-cache-dir "$OVERLAY" \
      --record-depth 100 --alignment-script align_hits.py --dataset-name "$dsname" \
      --alignment-method "$amethod" --build-command "$bcmd" --build-log "$BLOG"
  rc=$?
  log "write_mapping_provenance exit $rc"
fi
if [ $rc -eq 0 ]; then
  $PY - "$SYN/mapping_provenance.json" "$WANT" <<'EOF' || rc=3
import json, sys
g = json.load(open(sys.argv[1]))["pipeline"]["git"]
ok = g.get("clean") is True and str(g.get("commit", "")).startswith(sys.argv[2][:7])
print(f"provenance git: commit {g.get('commit')} clean {g.get('clean')} -> {'ok' if ok else 'BAD'}")
sys.exit(0 if ok else 1)
EOF
  log "provenance git check rc=$rc"
fi
shared_check || rc=1
rm -f "$STAMP"
log "DONE rc=$rc"
exit $rc
