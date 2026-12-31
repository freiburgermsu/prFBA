#!/usr/bin/env bash
# d100_pipeline.sh -- the depth-100 real-amplicon deployment pipeline, shared by
# run_codif_d100.sh (deployment A) and run_emilykin_d100.sh (deployment B). Not run directly.
#
# Required env: NAME FASTA TAXCSV OUT SYN     Optional: STAGE=all|align|build (default all),
#   WORKERS=12 (align pool), PROCS=8 (merge pool), IOW=8 (fetch threads), MIN_AVAIL_GB=32,
#   GENOME_CACHE_DIR (default prFBA/bvbrc_cache/kbase_genome_cache; a smoke test points it at scratch),
#   PFUNC=e3|kn (default e3, the builders' default; kn for a vote on a function-string key, which
#   --pfunc does not price): the build stage's --pfunc. With e3, E3
#   prices every selection size (--pfunc-min-n 1, released 2026-12-17), except that a genome
#   built from a single source genome follows E3_N1 below (default: p = 1, no E3); PFUNC=kn keeps
#   k/n (a union build) or the vote's initial p (a vote build).
#   E3_N1=off|on (default off = the builders' --e3-n1 default since 2026-12-30, Andrew's
#   decision 5): off gives a genome built from ONE source genome p = 1 on every feature instead
#   of E3 (PFUNC=e3, or CONTENT_PRICING=e3 on a function-string key); on = E3 at n = 1 too, the
#   rule of the builds of 2026-12-17 to 2026-12-30 (run_codif_vote_d100.sh /
#   run_emilykin_vote_d100.sh pin it).
#   CONTENT_KEY=role|string|pgfam (CONTENT=vote only; default $CONTENT_KEY_VOTE_DEFAULT =
#   build_synthetic_genomes.CONTENT_KEY_VOTE_DEFAULT, role since 2026-12-30): the vote's
#   --content-key. CONTENT_KEY=pgfam (with E3_N1=on) is the PGFam vote rule of 2026-12-18
#   (run_codif_vote_d100.sh / run_emilykin_vote_d100.sh pin both); it reproduces the rule, not
#   those builds: their 2026-11-13 SELECTION_IN is refused by the merged.dmp lineage check, and a
#   post-fix selection and catalog give other genomes. CONTENT_PRICING=e3|q (function-string keys; default e3, the
#   builders' default for them; q for pgfam, which --pfunc prices): the vote's --content-pricing.
#   FUNCTION_DIRS (':'-separated), FUNCTION_INDEX, CONTENT_CATALOGUE: the function-string store and
#   its clade catalog (--content-function-dir / -index, --content-catalogue). All three unset
#   (and no PRGR_FUNCTION_*): the store installed in this tree's bvbrc_cache/function_strings
#   (the builders' default, so nothing is passed), or, in a tree without one (a git worktree),
#   the store installed in $SHARED_TREE's, passed explicitly, as CACHE_ROOT falls back for the
#   PGFam inputs (review 2026-12-30: the builders' own fallback is the scratch store, whose
#   catalog predates merged.dmp and is refused). Any one of the six set: nothing is filled in
#   here, and the builders' defaults (function_strings.default_paths) give the rest.
#   CONTENT_KEY, CONTENT_PRICING and PFUNC resolve here exactly as
#   build_synthetic_genomes.resolve_content_defaults resolves them, and are passed to the
#   builder explicitly.
#   CONTENT=union|vote (default $CONTENT_DEFAULT = build_synthetic_genomes.CONTENT_DEFAULT, vote since
#   2026-12-20): the build stage's --content. A vote build needs a union build's selection, so a
#   from-scratch deployment is two launches: CONTENT=union (STAGE=all: align + the union build;
#   run_codif_d100.sh / run_emilykin_d100.sh set it), then CONTENT=vote STAGE=build with SELECTION_IN
#   (run_codif_vote_d100.sh / run_emilykin_vote_d100.sh).
#     union  the tie-set build stage below (tieset -> prefetch -> build_d100.py --tieset --hits).
#     vote   the consensus-vote gene content. It is built from the UNION build's selection audit
#            (SELECTION_IN), so the two differ in gene content only: no selection runs, hence no
#            tie-set cache and no prefetch (build_d100.py refuses --tieset with --content vote).
#            Required env: SELECTION_IN (the union build's asv_reference_selection_d100.json) and
#            STAGE=build; UNION (the union build directory) supplies the provenance texts.
#            CONTENT=vote is accepted ONLY into a NEW, empty SYN ending in _d100 (pfunc_guard),
#            e.g. SYN=.../synthetic_genomes_vote_bvbrc_d100.
#            The shared genome cache is NEVER written: the build runs against a private overlay
#            ($OVERLAY, default $SYN.genome_cache_overlay) of symlinks to $GENOME_CACHE_DIR, so a
#            newly fetched carrier or donor genome is os.replace()d into the overlay alone. The
#            shared PGFam cache and clade catalogue are streamed read-only (absolute paths), and
#            what the vote fetches from BV-BRC lands in $SYN/pfunc/pgfam_fetched.json.
#            After the build: deployment_stats.py (the union's audit) and write_mapping_provenance.py.
#            Guards of the vote build stage (review 2026-12-17), each refusing with rc=2 before
#            anything is written:
#              * OVERLAY must end in .genome_cache_overlay, must not be, contain or lie inside
#                GENOME_CACHE_DIR, CACHE_ROOT, SYN, OUT or UNION, and an existing OVERLAY must
#                hold the marker file .prfba_vote_overlay that overlay_setup writes when it
#                creates one (so an old union build or the hits directory is never planted with
#                symlinks);
#              * the code must be committed and pushed: no uncommitted or untracked *.py/*.sh in
#                this tree (the pathspec write_mapping_provenance.py's 'clean' uses) and HEAD on
#                a remote-tracking branch, unless ALLOW_DIRTY=1 (smoke tests only: KBase cites
#                the build's commit, and the vote uploader refuses a dirty build);
#              * the enclosing cgroup must have a memory cap (memory.max not 'max', i.e. launched
#                with systemd-run -p MemoryMax=...), unless ALLOW_UNCAPPED=1; the memory gate
#                then waits for MemAvailable >= cap + FM_FREE_FLOOR_GB (default 20, FM's floor)
#                (or MIN_AVAIL_GB if larger), so the build cannot push FM under 20 GB free;
#              * one vote build at a time: the stage takes the lock $VOTE_LOCK (default
#                /tmp/prfba-vote-d100.lock) before the memory gate; a second vote build waits.
#            CHECK_ONLY=1 runs these checks, logs the derived memory gate and exits (rc 0 if the
#            launch would be accepted) without writing anything. MEMMAX_FILE overrides the
#            cgroup memory.max file read (tests).
#            NOT resumable: a killed vote build leaves a partial, non-empty SYN that both this
#            script and build_d100.py refuse. Recover with `mv "$SYN" "$SYN.failed-<date>"` (never
#            rm -rf next to the shipped union build) and relaunch; the overlay is kept and reused
#            (its fetched genome files stay valid). See README section 12.
#   Every build is BV-BRC PATRIC annotation only (since 2026-11-13; no option to include RefSeq),
#   so NO setting reproduces the shipped synthetic_genomes_d100 deployments (2026-10-29/30): they
#   merged PATRIC and the imported RefSeq CDSs and are reproducible only from git at or before
#   3ce12d0. Re-running the pipeline makes a NEW BV-BRC-only build: the build stage REFUSES to
#   start (any PFUNC) when $SYN exists and is not empty (it would overwrite a shipped build in
#   place), so give a NEW SYN, which must still end in _d100, e.g. SYN=.../synthetic_genomes_bvbrc_d100.
#   The selection audit and the stats go into $SYN (asv_reference_selection_d100.json,
#   deployment_stats_d100.json), never $OUT, so the shipped audit that the shipped manifest
#   points at is not rewritten. run_codif_d100.sh / run_emilykin_d100.sh export the BV-BRC-only
#   SYN (synthetic_genomes_bvbrc_d100, built 2026-11-13); it exists, so their build/all stages
#   are refused: for another build call this script directly with a new SYN.
#
# Stages (CONTENT=union: each resumable, reruns only what is missing; CONTENT=vote runs only the
# build stage, which is NOT resumable -- see above):
#   1 align     align_hits.py --force-backend cuda --k2 100 --prefilter-k 500 --gpu-cand 200
#               --workers 12 --save-shortlist -> $OUT/asv_top20_alignment_hits.json (key `top20`
#               holds up to 100 hits; the name is the pipeline's fixed schema). A crash after
#               stage 1/2 resumes from the saved shortlist (--shortlist-in $OUT).
#   2 tieset    tieset_gene_cache.py: NEW small PGFam cache $OUT/gene_families_tieset.json,
#               streamed read-only from the shared bvbrc_cache/genome_gene_families.json; the
#               tie set is computed from the hits after the build's lineage repair (retired
#               taxon ids, merged.dmp), whose report goes into the side file
#               $OUT/gene_families_tieset.json.tieset.json (key lineage_repair)
#   3 prefetch  prefetch_gene_families.py --cache <that small cache> (BV-BRC read-only GETs)
#   4 build     build_d100.py == build_synthetic_genomes_parallel.py + BV-BRC User-Agent fix + atomic genome-cache writes +
#               tie-set guard + gc.freeze, --pfunc $PFUNC -> $SYN (synthetic genomes, BV-BRC PATRIC annotation only)
#               + $SEL (the selection audit: $SYN/asv_reference_selection_d100.json)
#               (shipped exact-tie union, P3 gene tie-break on: the parallel builder's defaults)
#   5 stats     deployment_stats.py -> $SYN/deployment_stats_d100.json
# Nothing outside $OUT and $SYN is written except NEW per-genome files in
# bvbrc_cache/kbase_genome_cache (the build's additive genome cache). A CONTENT=vote build writes
# nothing outside $SYN and $OVERLAY, and nothing in bvbrc_cache's PGFam cache, clade catalogs or
# genome cache (see above). A function-string (role/string) vote opens the store's SQLite index
# (fv_index.sqlite, WAL mode) read-write, as function_strings.FunctionStore does: SQLite creates
# the transient fv_index.sqlite-wal / -shm beside it while the build runs, and a record the index
# does not hold yet (or whose file changed) is added to it (the index is a cache over records/,
# which stays read-only).
#
# The NCBI taxdump: nodes.dmp, names.dmp AND merged.dmp of ONE dump (merged.dmp maps the taxon ids
# NCBI retired to their current ids; without it a genome filed under a retired id gets an empty
# lineage, counts as its own species and is missed by E3 and the domain filter -- the fault fixed
# 2026-12-28, ncbi_taxdump.py). Every build stage (both CONTENT values, both PFUNC values) finds it
# with ncbi_taxdump.taxdump_paths() of this tree ($PRFBA/ncbi_taxdump.py): PRGR_TAXDUMP_DIR when
# set, else $PRFBA's root (else the live tree). That is where the tie set (tieset_gene_cache.py,
# CONTENT=union: the same lineage repair as the selection, before the tie set), the selection
# (build_d100.py -> select_references: the lineage repair of stored hits with a retired taxon id,
# the domain filter), E3 (an anchor genome that the clade catalogue does not hold is resolved
# with taxopy; several GB of RAM, about a minute, loaded only if such an anchor occurs: at
# --pfunc-min-n 1 every answered ASV is in scope, measured 2026-12-17 on the two d100 audits:
# codiffusion 0 such anchors, EmilyKin 2), deployment_stats.py (the cross-phylum census, stamped
# into its stats JSON) and write_mapping_provenance.py (the current anchor taxon id) all read it,
# so they read ONE dump. taxdump_guard runs at the start of the build stage for every PFUNC: it
# links the three files from $SHARED_TREE into a worktree root that lacks them, and refuses (rc 2)
# any trio that would mix this tree's own files with the shared tree's: own nodes.dmp/names.dmp
# with a missing merged.dmp, or all three present with one of them a link into $SHARED_TREE (or
# resolving into it) and another not the shared tree's file. Three files of this tree's own (no
# link into $SHARED_TREE) are taken as one dump and not checked further, and three links to the
# shared tree's files pass: nothing is linked then. It does not look at PRGR_TAXDUMP_DIR: with
# that set, the build stages read that directory instead of $PRFBA's root. The align stage
# needs no link: align_hits.py reads the trio at edlib_biopython_hits' absolute paths (the
# shared tree's; PRGR_TAXDUMP_DIR does not change them), checks it before it aligns and stamps
# it into $OUT/method_selection.json.
set -uo pipefail
# git status/log below only read; never take the optional index lock in the repos they inspect
export GIT_OPTIONAL_LOCKS=0
PY=/home/freiburger/Documents/py_venv/bin/python
# this script's own tree, so a git worktree runs its own code (as deployment_d100/build_d100.py
# does); in the live tree this is /home/freiburger/Documents/prFBA, as before
PRFBA=$(dirname "$(dirname "$(realpath "${BASH_SOURCE[0]}")")")
D=$PRFBA/deployment_d100
SHARED_TREE=/home/freiburger/Documents/prFBA     # holds the shared caches and the NCBI taxdump
CACHE_ROOT=${CACHE_ROOT:-$PRFBA/bvbrc_cache}
[ -d "$CACHE_ROOT" ] || CACHE_ROOT=$SHARED_TREE/bvbrc_cache   # a worktree has no cache of its own
cd "$PRFBA" || exit 2
: "${NAME:?}" "${FASTA:?}" "${TAXCSV:?}" "${OUT:?}" "${SYN:?}"
STAGE=${STAGE:-all}; WORKERS=${WORKERS:-12}; PROCS=${PROCS:-8}; IOW=${IOW:-8}; MIN_AVAIL_GB=${MIN_AVAIL_GB:-32}
GENOME_CACHE_DIR=${GENOME_CACHE_DIR:-$CACHE_ROOT/kbase_genome_cache}
PGFAM_CACHE=${PGFAM_CACHE:-$CACHE_ROOT/genome_gene_families.json}
# the PGFam clade catalogue of both the union and the vote build: CATALOGUE, else
# PRGR_PGFAM_CATALOGUE (read by pfunc_estimator.py too), else the catalogue rebuilt with merged.dmp
# beside the old one when it exists (pfunc_estimator.rebuilt_catalogue_path: the builders refuse
# the 2026-11-13 e3_clade_catalogue.json, built before the fix; review 2026-12-30), else that old
# file (refused by the builders' preflight with the command that rebuilds it). The START line
# logs which one and why.
CATALOGUE_REBUILT=$CACHE_ROOT/e3_clade_catalogue.ncbi-merged-v1.json
if [ -n "${CATALOGUE:-}" ]; then CATALOGUE_FROM=CATALOGUE
elif [ -n "${PRGR_PGFAM_CATALOGUE:-}" ]; then CATALOGUE=$PRGR_PGFAM_CATALOGUE; CATALOGUE_FROM=PRGR_PGFAM_CATALOGUE
elif [ -s "$CATALOGUE_REBUILT" ]; then CATALOGUE=$CATALOGUE_REBUILT; CATALOGUE_FROM="default: rebuilt with merged.dmp"
else CATALOGUE=$CACHE_ROOT/e3_clade_catalogue.json; CATALOGUE_FROM="default: no rebuilt catalogue at $CATALOGUE_REBUILT"
fi
CONTENT_DEFAULT=vote         # build_synthetic_genomes.CONTENT_DEFAULT (tests assert they agree)
CONTENT=${CONTENT:-$CONTENT_DEFAULT}
CONTENT_KEY_VOTE_DEFAULT=role   # build_synthetic_genomes.CONTENT_KEY_VOTE_DEFAULT (tests assert they agree)
# build_synthetic_genomes.resolve_content_defaults, in shell: a value given is never changed
if [ "$CONTENT" = vote ]; then CONTENT_KEY=${CONTENT_KEY:-$CONTENT_KEY_VOTE_DEFAULT}; else CONTENT_KEY=${CONTENT_KEY:-pgfam}; fi
if [ "$CONTENT_KEY" = pgfam ]; then
  CONTENT_PRICING=${CONTENT_PRICING:-q}; PFUNC=${PFUNC:-e3}
else
  CONTENT_PRICING=${CONTENT_PRICING:-e3}
  if [ "$CONTENT" = vote ]; then PFUNC=${PFUNC:-kn}; else PFUNC=${PFUNC:-e3}; fi
fi
E3_N1_DEFAULT=off   # build_synthetic_genomes add_pfunc_args --e3-n1 default (tests assert they agree)
E3_N1=${E3_N1:-$E3_N1_DEFAULT}
FUNCTION_DIRS=${FUNCTION_DIRS:-}; FUNCTION_INDEX=${FUNCTION_INDEX:-}; CONTENT_CATALOGUE=${CONTENT_CATALOGUE:-}
FUNCTION_FROM="builders' defaults"
# a tree without its own installed store (a git worktree) reads the shared tree's, all three parts
# together, and only when none of them was given (see FUNCTION_DIRS above)
SHARED_FUNCTIONS=$SHARED_TREE/bvbrc_cache/function_strings
if [ "$CONTENT_KEY" != pgfam ] && [ ! -d "$PRFBA/bvbrc_cache/function_strings/records" ] \
   && [ -d "$SHARED_FUNCTIONS/records" ] \
   && [ -z "$FUNCTION_DIRS$FUNCTION_INDEX$CONTENT_CATALOGUE" ] \
   && [ -z "${PRGR_FUNCTION_DIRS:-}${PRGR_FUNCTION_INDEX:-}${PRGR_FUNCTION_CATALOGUE:-}" ]; then
  FUNCTION_DIRS=$SHARED_FUNCTIONS/records; FUNCTION_INDEX=$SHARED_FUNCTIONS/fv_index.sqlite
  CONTENT_CATALOGUE=$SHARED_FUNCTIONS/e3_clade_catalogue_fv.json
  FUNCTION_FROM="the shared tree's installed store ($PRFBA has none)"
fi
SELECTION_IN=${SELECTION_IN:-}   # CONTENT=vote: the union build's selection audit
UNION=${UNION:-}                 # CONTENT=vote: the union build directory (provenance texts)
OVERLAY=${OVERLAY:-$SYN.genome_cache_overlay}   # CONTENT=vote: the private genome-cache overlay
OVERLAY_MARKER=.prfba_vote_overlay               # written by overlay_setup into an overlay it creates
ALLOW_DIRTY=${ALLOW_DIRTY:-0}; ALLOW_UNCAPPED=${ALLOW_UNCAPPED:-0}; CHECK_ONLY=${CHECK_ONLY:-0}
FM_FREE_FLOOR_GB=${FM_FREE_FLOOR_GB:-20}         # keep FM >= 20 GB free (~/Documents/CLAUDE.md)
VOTE_LOCK=${VOTE_LOCK:-/tmp/prfba-vote-d100.lock}
MEMMAX_FILE=${MEMMAX_FILE:-}                     # default: this cgroup's memory.max
HITS=$OUT/asv_top20_alignment_hits.json
GC=$OUT/gene_families_tieset.json
# every build is a new one: keep the shipped deployment's audit and stats in $OUT untouched
SEL=$SYN/asv_reference_selection_d100.json; STATS=$SYN/deployment_stats_d100.json

log() { echo "[$(date -Is)] [$NAME] $*"; }
for p in "$OUT" "$SYN"; do
  case "$p" in *_d100) ;; *) log "[abort] output path $p does not end in _d100 (refusing to touch 20-hit outputs)"; exit 2;; esac
done
mempeak() {  # the enclosing cgroup's peak memory so far (the systemd unit when launched by launch_dep100.sh)
  local cg; cg=$(cut -d: -f3 /proc/self/cgroup 2>/dev/null)
  if [ -r "/sys/fs/cgroup$cg/memory.peak" ]; then
    log "cgroup $cg memory.peak=$(( $(cat /sys/fs/cgroup$cg/memory.peak) / 1048576 )) MiB current=$(( $(cat /sys/fs/cgroup$cg/memory.current) / 1048576 )) MiB"
  fi
}
wait_mem() {  # cooperative: do not start a heavy stage while the machine is short of memory
  local n=0 avail
  while :; do
    avail=$(awk '/^MemAvailable:/{print int($2/1048576)}' /proc/meminfo)
    [ "$avail" -ge "$MIN_AVAIL_GB" ] && { log "MemAvailable=${avail} GB (>= ${MIN_AVAIL_GB}) -> start $1"; return 0; }
    [ $((n % 10)) -eq 0 ] && log "waiting: MemAvailable=${avail} GB < ${MIN_AVAIL_GB} GB before $1"
    n=$((n + 1)); sleep 60
  done
}
step() { local t0=$SECONDS; log "+ $*"; "$@"; local rc=$?; log "rc=$rc ($((SECONDS - t0)) s)"; mempeak; return $rc; }

align() {
  if [ -s "$HITS" ] && $PY -c "import json,sys; sys.exit(0 if 'run_stats' in json.load(open('$OUT/method_selection.json')) else 1)" 2>/dev/null; then
    log "align: complete hits already in $OUT -> skip"; return 0
  fi
  mkdir -p "$OUT"
  local resume=()
  if [ -s "$OUT/shortlist_meta.json" ] && [ -s "$OUT/edlib_top500_shortlist.npz" ]; then
    resume=(--shortlist-in "$OUT"); log "align: resuming from the saved shortlist in $OUT"
  fi
  wait_mem align
  step $PY align_hits.py --force-backend cuda --k2 100 --prefilter-k 500 --gpu-cand 200 \
       --workers "$WORKERS" --save-shortlist "${resume[@]}" \
       --fasta "$FASTA" --taxonomy-csv "$TAXCSV" --outdir "$OUT" || return $?
  # every record must hold up to 100 hits, ranks 1..n
  step $PY -c "
import json, collections, sys
d = json.load(open('$HITS'))
L = collections.Counter(len(r['top20']) for r in d.values())
ok = all([h['rank'] for h in r['top20']] == list(range(1, len(r['top20']) + 1)) for r in d.values())
print('[check] records', len(d), '| hits/record', dict(sorted(L.items())), '| ranks contiguous', ok)
sys.exit(0 if ok and max(L) <= 100 and max(L) == 100 else 3)"
}

pfunc_guard() {  # before any stage: a build never writes into an existing (e.g. shipped) build
  case "$PFUNC" in kn|e3) ;; *) log "[abort] PFUNC=$PFUNC (must be kn or e3)"; return 2;; esac
  case "$CONTENT_KEY" in pgfam|role|string) ;; *) log "[abort] CONTENT_KEY=$CONTENT_KEY (must be role, string or pgfam)"; return 2;; esac
  case "$CONTENT_PRICING" in q|e3) ;; *) log "[abort] CONTENT_PRICING=$CONTENT_PRICING (must be e3 or q)"; return 2;; esac
  case "$E3_N1" in off|on) ;; *) log "[abort] E3_N1=$E3_N1 (must be off or on)"; return 2;; esac
  case "$CONTENT" in
    union)
      if [ "$CONTENT_KEY" != pgfam ] || [ "$CONTENT_PRICING" != q ]; then
        log "[abort] CONTENT_KEY=$CONTENT_KEY / CONTENT_PRICING=$CONTENT_PRICING need CONTENT=vote: a union build has no vote to key or to price"; return 2
      fi
      ;;
    vote)
      # the vote arm never selects, so it needs the union build's audit and no tie-set cache
      case "$STAGE" in
        build) ;;
        *) log "[abort] CONTENT=vote with STAGE=$STAGE: a vote build re-uses the union build's alignment and selection, so only STAGE=build is allowed (it must never re-align into \$OUT)"; return 2;;
      esac
      if [ -z "$SELECTION_IN" ] || [ ! -s "$SELECTION_IN" ]; then
        log "[abort] CONTENT=vote needs SELECTION_IN=<the union build's asv_reference_selection_d100.json> (got '${SELECTION_IN:-}'): the vote genomes must come from the SAME selection as the union build, so that the two differ in gene content only"
        return 2
      fi
      # the PGFam vote reads the PGFam cache and (PFUNC=e3) the PGFam clade catalog; a
      # function-string vote reads the function-string store, which the builder checks
      # (content_preflight) before anything is written, and the catalog only with PFUNC=e3,
      # which it refuses
      if [ "$CONTENT_KEY" = pgfam ]; then
        for f in "$PGFAM_CACHE" "$CATALOGUE"; do
          [ -s "$f" ] || { log "[abort] CONTENT=vote: shared E3/vote input $f is missing or empty (CACHE_ROOT=$CACHE_ROOT)"; return 2; }
        done
      fi
      local d
      for d in ${FUNCTION_DIRS//:/ }; do
        [ -d "$d" ] || { log "[abort] FUNCTION_DIRS: $d is not a directory"; return 2; }
      done
      for f in ${FUNCTION_INDEX:+"$FUNCTION_INDEX"} ${CONTENT_CATALOGUE:+"$CONTENT_CATALOGUE"}; do
        [ -s "$f" ] || { log "[abort] FUNCTION_INDEX / CONTENT_CATALOGUE: $f is missing or empty"; return 2; }
      done
      case "$OVERLAY" in
        /*) ;;
        *) log "[abort] OVERLAY=$OVERLAY must be an absolute path"; return 2;;
      esac
      if [ "$(realpath -m "$OVERLAY")" = "$(realpath -m "$GENOME_CACHE_DIR")" ]; then
        log "[abort] OVERLAY=$OVERLAY is the shared genome cache: a vote build never writes into it"; return 2
      fi
      overlay_guard || return $?
      ;;
    *) log "[abort] CONTENT=$CONTENT (must be union or vote)"; return 2;;
  esac
  if [ -d "$SYN" ] && [ -n "$(ls -A "$SYN" 2>/dev/null)" ]; then
    log "[abort] SYN=$SYN exists and is not empty (PFUNC=$PFUNC CONTENT=$CONTENT). Every build is now BV-BRC PATRIC annotation only and cannot reproduce a build made at or before prFBA 3ce12d0 (the shipped synthetic_genomes_d100 merged PATRIC and RefSeq features); a build there would overwrite it in place. Give a NEW SYN ending in _d100, e.g. ${SYN%_d100}_bvbrc_d100"
    return 2
  fi
  return 0
}

under() {  # under A B: realpath A equals realpath B or lies inside it
  local a b
  a=$(realpath -m "$1"); b=$(realpath -m "$2")
  case "$a/" in "$b"/*) return 0;; esac
  return 1
}

overlay_guard() {  # CONTENT=vote: the overlay is a private directory of its own, nothing else
  local p
  case "$(realpath -m "$OVERLAY")" in
    *.genome_cache_overlay) ;;
    *) log "[abort] OVERLAY=$OVERLAY must end in .genome_cache_overlay (default \$SYN.genome_cache_overlay)"; return 2;;
  esac
  for p in "$GENOME_CACHE_DIR" "$CACHE_ROOT"; do
    if under "$OVERLAY" "$p" || under "$p" "$OVERLAY"; then
      log "[abort] OVERLAY=$OVERLAY is, contains or lies inside the shared cache $p: a vote build never writes there"; return 2
    fi
  done
  for p in "$SYN" "$OUT" ${UNION:+"$UNION"}; do
    if under "$OVERLAY" "$p" || under "$p" "$OVERLAY"; then
      log "[abort] OVERLAY=$OVERLAY is, contains or lies inside $p (SYN/OUT/UNION): it must be a directory of its own"; return 2
    fi
  done
  if [ -e "$OVERLAY" ] || [ -L "$OVERLAY" ]; then
    if [ -L "$OVERLAY" ] || [ ! -d "$OVERLAY" ]; then
      log "[abort] OVERLAY=$OVERLAY exists and is not a plain directory"; return 2
    fi
    if [ ! -f "$OVERLAY/$OVERLAY_MARKER" ]; then
      log "[abort] OVERLAY=$OVERLAY exists but has no $OVERLAY_MARKER marker: it was not made by this script's overlay_setup (an old build or another directory would be planted with symlinks); give a new OVERLAY"; return 2
    fi
  fi
  return 0
}

commit_guard() {  # CONTENT=vote: KBase cites the build's commit, so build from committed, pushed code
  local dirty
  if ! git -C "$PRFBA" rev-parse --git-dir >/dev/null 2>&1; then
    [ "$ALLOW_DIRTY" = 1 ] && { log "[warn] $PRFBA is not a git checkout (ALLOW_DIRTY=1)"; return 0; }
    log "[abort] $PRFBA is not a git checkout: the build could not record its commit (ALLOW_DIRTY=1 for a smoke test)"; return 2
  fi
  # the pathspec write_mapping_provenance._git_info uses for pipeline.git.clean
  dirty=$(git -C "$PRFBA" status --porcelain -- '*.py' '*.sh' 2>/dev/null)
  if [ -n "$dirty" ]; then
    if [ "$ALLOW_DIRTY" = 1 ]; then
      log "[warn] $(echo "$dirty" | wc -l) uncommitted *.py/*.sh in $PRFBA (ALLOW_DIRTY=1: smoke test; never upload this build)"
    else
      log "[abort] $(echo "$dirty" | wc -l) uncommitted or untracked *.py/*.sh in $PRFBA: the build would record commit $(git -C "$PRFBA" rev-parse --short HEAD) with clean=false, and KBase would cite it as the code of every genome. Commit (or remove) them and push first (ALLOW_DIRTY=1 for a smoke test):"
      echo "$dirty" | head -30 | while read -r l; do log "[abort]   $l"; done
      return 2
    fi
  fi
  if [ -z "$(git -C "$PRFBA" branch -r --contains HEAD 2>/dev/null)" ]; then
    if [ "$ALLOW_DIRTY" = 1 ]; then
      log "[warn] HEAD $(git -C "$PRFBA" rev-parse --short HEAD) is on no remote-tracking branch (ALLOW_DIRTY=1)"
    else
      log "[abort] HEAD $(git -C "$PRFBA" rev-parse --short HEAD) is on no remote-tracking branch of $PRFBA (not pushed): push it first, so the commit KBase cites exists outside this machine (ALLOW_DIRTY=1 for a smoke test)"
      return 2
    fi
  fi
  return 0
}

cap_guard() {  # CONTENT=vote: a memory cap, and a memory gate that keeps FM's floor
  local f cap capgb need
  f=${MEMMAX_FILE:-/sys/fs/cgroup$(cut -d: -f3 /proc/self/cgroup 2>/dev/null)/memory.max}
  cap=$(cat "$f" 2>/dev/null || echo unreadable)
  case "$cap" in
    ''|*[!0-9]*)
      if [ "$ALLOW_UNCAPPED" = 1 ]; then
        log "[warn] no memory cap ($f = $cap; ALLOW_UNCAPPED=1): memory gate MIN_AVAIL_GB=$MIN_AVAIL_GB"; return 0
      fi
      log "[abort] no memory cap on this process's cgroup ($f = $cap): launch with systemd-run --user -p MemoryMax=<cap> -p MemorySwapMax=0 (run_*_vote_d100.sh give the command), or ALLOW_UNCAPPED=1"
      return 2;;
  esac
  capgb=$(( (cap + 1073741823) / 1073741824 ))
  need=$(( capgb + FM_FREE_FLOOR_GB ))
  [ "$need" -gt "$MIN_AVAIL_GB" ] && MIN_AVAIL_GB=$need
  log "memory cap ${capgb} GiB ($f) -> memory gate MIN_AVAIL_GB=$MIN_AVAIL_GB (cap + ${FM_FREE_FLOOR_GB} GB floor, or the given MIN_AVAIL_GB if larger)"
  return 0
}

vote_lock() {  # one vote build at a time (fd 9 stays open, so the lock is held to the end)
  exec 9>>"$VOTE_LOCK" || { log "[abort] cannot open the lock file $VOTE_LOCK"; return 2; }
  if ! flock -n 9; then
    [ "$CHECK_ONLY" = 1 ] && { log "[abort] $VOTE_LOCK is held: another consensus-vote build is running"; return 2; }
    log "waiting for $VOTE_LOCK: another consensus-vote build is running (vote builds run one at a time)"
    flock 9 || { log "[abort] flock $VOTE_LOCK failed"; return 2; }
  fi
  log "lock $VOTE_LOCK held"
  return 0
}

same_file() {  # same_file A B: both exist and are one file (one real path, or equal size and mtime)
  [ -e "$1" ] && [ -e "$2" ] || return 1
  [ "$(realpath -e "$1")" = "$(realpath -e "$2")" ] && return 0
  [ "$(stat -Lc '%s %Y' "$1")" = "$(stat -Lc '%s %Y' "$2")" ]
}

taxdump_guard() {  # every build stage: the NCBI taxdump trio of ONE dump in this tree's root
  local n have=() miss=() real preal sreal linked=()
  for n in nodes.dmp names.dmp merged.dmp; do
    if [ -s "$PRFBA/$n" ]; then have+=("$n"); else miss+=("$n"); fi
  done
  local why="the tie set (tieset_gene_cache.py, union builds), the selection (lineage repair of retired taxon ids, domain filter), E3, deployment_stats.py and write_mapping_provenance.py read nodes.dmp, names.dmp and merged.dmp of ONE NCBI dump from this tree's root (ncbi_taxdump.taxdump_paths; PRGR_TAXDUMP_DIR, when set, replaces the root for all of them)"
  if [ ${#miss[@]} -eq 0 ]; then                        # all three present: nothing to link
    [ "$PRFBA" = "$SHARED_TREE" ] && return 0
    # a file that links into $SHARED_TREE (or resolves into it, or to the shared tree's file,
    # or is a hard link of it: the same device and inode) takes the shared tree's dump: then the
    # other two must be the shared tree's files too. A file that is no link, or a link that stays
    # inside this tree, is this tree's own, even when this tree sits inside $SHARED_TREE.
    preal=$(realpath -e "$PRFBA"); sreal=$(realpath -m "$SHARED_TREE")
    for n in "${have[@]}"; do
      real=$(realpath -e "$PRFBA/$n")
      if [ "$(stat -Lc '%d:%i' "$PRFBA/$n")" = "$(stat -Lc '%d:%i' "$SHARED_TREE/$n" 2>/dev/null)" ]; then
        linked+=("$n"); continue
      fi
      [ "$real" = "$preal/$n" ] && continue
      case "$real" in "$preal"/*) continue;; esac       # a link inside this tree: its own file
      case "$real" in "$sreal"/*) linked+=("$n"); continue;; esac
      [ "$real" = "$(realpath -e "$SHARED_TREE/$n" 2>/dev/null)" ] && { linked+=("$n"); continue; }
      [ -L "$PRFBA/$n" ] && case "$(readlink "$PRFBA/$n")" in "$SHARED_TREE"/*) linked+=("$n");; esac
    done
    [ ${#linked[@]} -eq 0 ] && return 0                 # this tree's own dump: nothing linked
    for n in "${have[@]}"; do
      if ! same_file "$PRFBA/$n" "$SHARED_TREE/$n"; then
        log "[abort] $PRFBA/$n is not $SHARED_TREE/$n, while $PRFBA holds the shared tree's ${linked[*]} (links into $SHARED_TREE): reading them together would pair two NCBI dumps. Put nodes.dmp, names.dmp and merged.dmp of the SAME dump in $PRFBA (or remove the three to link all of them from $SHARED_TREE): $why"
        return 2
      fi
    done
    return 0                                            # all three the shared tree's: nothing linked
  fi
  if [ "$PRFBA" = "$SHARED_TREE" ]; then
    log "[abort] $PRFBA lacks ${miss[*]}: $why (the shared tree holds the dump itself; nothing to link from)"
    return 2
  fi
  for n in "${have[@]}"; do   # never pair this tree's own dump files with the shared tree's
    if ! same_file "$PRFBA/$n" "$SHARED_TREE/$n"; then
      log "[abort] $PRFBA/$n is not $SHARED_TREE/$n, and ${miss[*]} missing: linking them from $SHARED_TREE would pair two NCBI dumps. Put nodes.dmp, names.dmp and merged.dmp of the SAME dump in $PRFBA (or remove $PRFBA/$n to link all three): $why"
      return 2
    fi
  done
  for n in "${miss[@]}"; do
    [ -s "$SHARED_TREE/$n" ] || { log "[abort] $PRFBA/$n is missing and $SHARED_TREE/$n is not there to link: $why"; return 2; }
  done
  for n in "${miss[@]}"; do
    ln -sfn "$SHARED_TREE/$n" "$PRFBA/$n" || { log "[abort] cannot link $PRFBA/$n -> $SHARED_TREE/$n"; return 2; }
    log "taxdump: linked $PRFBA/$n -> $SHARED_TREE/$n (read-only)"
  done
  log "taxdump: $why"
  return 0
}

overlay_setup() {  # a private genome cache: symlinks to the shared files, new fetches here only
  local before after
  if [ ! -d "$OVERLAY" ]; then
    mkdir -p "$OVERLAY" || return 2
    printf 'prFBA consensus-vote genome-cache overlay of %s for %s, created %s by %s\n' \
      "$GENOME_CACHE_DIR" "$SYN" "$(date -Is)" "$D/d100_pipeline.sh" > "$OVERLAY/$OVERLAY_MARKER" || return 2
  fi
  before=$(ls -U "$OVERLAY" 2>/dev/null | wc -l)
  # -s symlink, --update=none never clobber: genomes already fetched into the overlay stay put
  step cp -as --update=none "$GENOME_CACHE_DIR/." "$OVERLAY/" || return $?
  after=$(ls -U "$OVERLAY" 2>/dev/null | wc -l)
  log "overlay $OVERLAY: $after entries ($(find "$OVERLAY" -maxdepth 1 -type l | wc -l) symlinks to $GENOME_CACHE_DIR, $(find "$OVERLAY" -maxdepth 1 -type f ! -name '.*' | wc -l) local files; was $before)"
  [ "$after" -gt 0 ] || { log "[abort] overlay $OVERLAY is empty"; return 2; }
  return 0
}

shared_cache_check() {  # nothing of the shared cache may change during a vote build
  local stamp=$1 n
  n=$(find "$GENOME_CACHE_DIR" -maxdepth 1 -newer "$stamp" -print 2>/dev/null | head -20)
  if [ -n "$n" ]; then
    log "[warn] files in the shared genome cache changed during this run (another job may be writing there):"
    echo "$n" | while read -r f; do log "[warn]   $f"; done
  else
    log "shared genome cache $GENOME_CACHE_DIR unchanged during this run (no entry newer than the build start)"
  fi
}

build_vote() {
  pfunc_guard || return $?
  taxdump_guard || return $?
  [ -s "$HITS" ] || { log "[abort] build: no hits at $HITS (deployment_stats.py and write_mapping_provenance.py read them)"; return 2; }
  commit_guard || return $?
  cap_guard || return $?
  vote_lock || return $?
  if [ "$CHECK_ONLY" = 1 ]; then
    log "CHECK_ONLY=1: every vote-build guard passed (memory gate MIN_AVAIL_GB=$MIN_AVAIL_GB); no SYN, overlay or build written"
    return 0
  fi
  overlay_setup || return $?
  wait_mem build
  mkdir -p "$SYN"
  # the mtime reference for shared_cache_check; NOT inside $SYN, which the builder requires empty
  local stamp; stamp=$(mktemp) || return 2
  # texts for write_mapping_provenance.py: the union build's own, so the two provenance files
  # describe the same alignment and selection (the dataset name gains the gene-content clause)
  local dsname="" amethod="" extra=()
  if [ -n "$UNION" ] && [ -s "$UNION/mapping_provenance.json" ]; then
    dsname=$($PY -c "import json,sys; d=json.load(open(sys.argv[1])); print(d['dataset']['name'])" "$UNION/mapping_provenance.json" 2>/dev/null)
    amethod=$($PY -c "import json,sys; d=json.load(open(sys.argv[1])); print(d['stages']['1_alignment']['method'])" "$UNION/mapping_provenance.json" 2>/dev/null)
  fi
  local clause="consensus-vote gene content"
  [ "$CONTENT_KEY" = pgfam ] || clause="function-string ($CONTENT_KEY) consensus-vote gene content"
  [ -n "$dsname" ] && dsname="$dsname, $clause"
  [ -n "$dsname" ] && extra+=(--dataset-name "$dsname")
  [ -n "$amethod" ] && extra+=(--alignment-method "$amethod")
  local fargs=() d
  for d in ${FUNCTION_DIRS//:/ }; do fargs+=(--content-function-dir "$d"); done
  [ -n "$FUNCTION_INDEX" ] && fargs+=(--content-function-index "$FUNCTION_INDEX")
  [ -n "$CONTENT_CATALOGUE" ] && fargs+=(--content-catalogue "$CONTENT_CATALOGUE")
  local bcmd="CONTENT=vote STAGE=build bash deployment_d100/d100_pipeline.sh ($NAME): $PY $D/build_d100.py --selection $SELECTION_IN --content vote --content-key $CONTENT_KEY --content-pricing $CONTENT_PRICING ${fargs[*]} --pfunc $PFUNC --e3-n1 $E3_N1 --pfunc-pgfam-cache $PGFAM_CACHE --pfunc-catalogue $CATALOGUE --genome-cache-dir $OVERLAY --out-dir $SYN --procs $PROCS --io-workers $IOW (gene content = the consensus vote on the union build's selection; private genome-cache overlay of symlinks to $GENOME_CACHE_DIR, which is never written; prFBA $(git -C "$PRFBA" rev-parse --short HEAD))"
  step $PY $D/build_d100.py --selection "$SELECTION_IN" \
       --content vote --content-key "$CONTENT_KEY" --content-pricing "$CONTENT_PRICING" \
       "${fargs[@]}" --pfunc "$PFUNC" --e3-n1 "$E3_N1" \
       --pfunc-pgfam-cache "$PGFAM_CACHE" --pfunc-catalogue "$CATALOGUE" \
       --genome-cache-dir "$OVERLAY" \
       --out-dir "$SYN" --procs "$PROCS" --io-workers "$IOW" || { shared_cache_check "$stamp"; rm -f "$stamp"; return 1; }
  shared_cache_check "$stamp"
  rm -f "$stamp"
  step $PY $D/deployment_stats.py --selection "$SELECTION_IN" --hits "$HITS" \
       --provenance-dir "$SYN/provenance" --out "$STATS" --force || return $?
  step $PY $PRFBA/write_mapping_provenance.py --hits "$HITS" --selection "$SELECTION_IN" \
       --genome-dir "$SYN" --asv-fasta "$FASTA" --taxonomy-csv "$TAXCSV" \
       --gene-cache "$PGFAM_CACHE" --genome-cache-dir "$OVERLAY" \
       --record-depth 100 --alignment-script align_hits.py "${extra[@]}" \
       --build-command "$bcmd"
}

build() {
  pfunc_guard || return $?
  [ "$CONTENT" = vote ] && { build_vote; return $?; }
  taxdump_guard || return $?
  [ -s "$HITS" ] || { log "[abort] build: no hits at $HITS (run the align stage first)"; return 2; }
  if [ ! -s "$GC" ] || [ "$HITS" -nt "$GC" ]; then
    step $PY $D/tieset_gene_cache.py --hits "$HITS" --out "$GC" --force || return $?
  else
    log "tieset: $GC is newer than the hits -> reuse"
  fi
  step $PY prefetch_gene_families.py --hits "$HITS" --cache "$GC" --workers "$IOW" || return $?
  wait_mem build
  mkdir -p "$(dirname "$SEL")"
  # the shared E3 inputs are named, as in the vote build, so CATALOGUE (or PRGR_PGFAM_CATALOGUE)
  # reaches this stage too and a worktree reads the shared cache
  step $PY $D/build_d100.py --tieset "$GC.tieset.json" --hits "$HITS" --gene-cache "$GC" \
       --genome-cache-dir "$GENOME_CACHE_DIR" --pfunc "$PFUNC" --e3-n1 "$E3_N1" --content "$CONTENT" \
       --pfunc-pgfam-cache "$PGFAM_CACHE" --pfunc-catalogue "$CATALOGUE" \
       --out-dir "$SYN" --selection-out "$SEL" --procs "$PROCS" --io-workers "$IOW" || return $?
  step $PY $D/deployment_stats.py --selection "$SEL" --hits "$HITS" --provenance-dir "$SYN/provenance" \
       --out "$STATS" --force
}

log "START stage=$STAGE FASTA=$FASTA OUT=$OUT SYN=$SYN pfunc=$PFUNC e3_n1=$E3_N1 content=$CONTENT content_key=$CONTENT_KEY content_pricing=$CONTENT_PRICING genome_cache=$GENOME_CACHE_DIR workers=$WORKERS procs=$PROCS io=$IOW host=$(hostname) prFBA=$PRFBA@$(git -C $PRFBA rev-parse --short HEAD)"
[ "$CONTENT" = union ] && log "START union: pgfam_cache=$PGFAM_CACHE catalogue=$CATALOGUE ($CATALOGUE_FROM)"
if [ "$CONTENT" = vote ]; then
  log "START vote: selection_in=$SELECTION_IN union=${UNION:-<unset>} overlay=$OVERLAY pgfam_cache=$PGFAM_CACHE catalogue=$CATALOGUE ($CATALOGUE_FROM)"
  [ "$CONTENT_KEY" = pgfam ] || log "START vote: function store = $FUNCTION_FROM: dirs=${FUNCTION_DIRS:-<default>} index=${FUNCTION_INDEX:-<default>} catalogue=${CONTENT_CATALOGUE:-<default>}"
  # the align stage must never run for a vote build: it would rewrite the union build's hits
  case "$STAGE" in
    build) ;;
    *) log "[abort] CONTENT=vote with STAGE=$STAGE: only STAGE=build is allowed (a vote build re-uses the union build's alignment and selection). CONTENT defaults to vote since 2026-12-20: for the alignment and the union build pass CONTENT=union (run_codif_d100.sh / run_emilykin_d100.sh do), then run the vote build with CONTENT=vote STAGE=build SELECTION_IN=<that build's asv_reference_selection_d100.json>"; log "END stage=$STAGE rc=2"; exit 2;;
  esac
fi
log "merge module: codiffusion_bioreactor/bvbrc_to_kbase_genome.py @ $(git -C /home/freiburger/Documents/codiffusion_bioreactor log -1 --format=%h -- bvbrc_to_kbase_genome.py) (dirty: $(git -C /home/freiburger/Documents/codiffusion_bioreactor status --porcelain -- bvbrc_to_kbase_genome.py | wc -l))"
rc=0
case "$STAGE" in build|all) pfunc_guard || { log "END stage=$STAGE rc=2"; exit 2; } ;; esac
case "$STAGE" in
  align) align; rc=$? ;;
  build) build; rc=$? ;;
  all)   align && build; rc=$? ;;
  *) log "[abort] unknown STAGE=$STAGE"; rc=2 ;;
esac
log "END stage=$STAGE rc=$rc"
exit $rc
