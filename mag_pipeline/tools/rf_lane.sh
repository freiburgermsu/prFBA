#!/usr/bin/env bash
# One merged refine-first run (mag_pipeline.rfmerge.build) from step 6 to the clearinghouse, with today's code
# (prFBA mag_pipeline, 2026-12-26). Andrew 2026-12-26 10:44 PM CST via taxfold: add the 265 refine-first genomes,
# computing again only what changes.
#   [REUSE_FROM=<production run>] [REUSE_ACCEPT_CODE="<module> ..."] [CODE=<code snapshot>/prFBA] rf_lane.sh <run dir>
#   (CODE: the prFBA tree the stages import, default the live one; tools/code_snapshot.sh makes a frozen one.
#   REUSE_ACCEPT_CODE: the build modules step 7 may link across although they differ from REUSE_FROM's build,
#   fragments --reuse-accept-code; without it a differing module refuses the reuse.
#   REFDB_GIDS / TARGETS_LIST: pin the reference set, fragments --refdb-gids FILE (E1) and cluster --targets-list
#   FILE (step 8), e.g. production's fragments/e1/targets.tsv gids and clusters/work/targets.tsv: REFDB grows
#   whenever a refine run fetches a reference, and one added genome changes the split index of both maps.
#   CLUSTER_EXTRA: more cluster arguments, e.g. --allow-partial-step7, which a REFDB_GIDS step 7 needs.)
#   The converter bvbrc_to_kbase_genome is imported from its live path (build_synthetic_genomes._MERGE_DIR), and
#   snapshots made before 2026-12-28 link the top-level prFBA modules (build_synthetic_genomes.py,
#   pfunc_estimator.py, ...) to the live tree (code_snapshot.sh copies them since): so the sha256 of the converter
#   and of those modules (PINNED) is taken at the start and checked before and after every step; a change stops the
#   lane (rc 6), since its outputs would mix two code versions.
#   1. pipeline run --until recruit-qc --no-reads: step 6's contig stage and recruit-qc (gate must read 'applied');
#      then the raw reads: run.json's, or the md5-checked FM copy READS_ON_FM lists (the R1/SF2 samples, below);
#   2. step 6's reads on FM's GPU, as production (/mnt/hot/magp_reads_gpu_fm/fm_route.sh), one read job on the card
#      at a time ($HOT/.gpu.lock) and only once it has GPU_FREE_MB free (default 5000; waits up to GPU_WAIT_S,
#      default 6 h, logged as step gpu_wait): recruit-reads-job,
#      tools/reads_job_remote.py --backend gpu with CODE's read classifier (mag_read_lca.py; READS_CODE overrides),
#      recruit-import-reads (today's recruit: credit tiers), then the
#      gate and the same verification (backend gpu, pairs = the job's unbinned pairs, recruit DB hash unchanged).
#      The classifier must be the one recruit-reads-job hashed into job.json (reads_job_remote refuses another), and
#      that is CODE's: production's step 6 (12-08) ran with mag_read_lca 8b914955 (snapshot reads_route_2026-12-05
#      holds it), today's tree with 93f3067b, so the control's read calls test whether today's classifier
#      reproduces production's (first attempt 2026-12-27 00:38 refused: job made by CODE, classifier from the 12-05
#      snapshot);
#   3. fragments/ placed on $HOT/<run>/, clusters/ on $STEP8_OUT/<run>/ (symlinks, as production's; STEP8_OUT
#      defaults to $HOT); greedy/, pool/ and clearinghouse/ follow clusters/ (runs.place_beside_clusters), and the
#      step-6 read work and the clearinghouse search copy go beside them. With REUSE_FROM, $HOT defaults to
#      <the filesystem of REUSE_FROM's fragments>/magp_rf, so step 7 can hard-link its unchanged genomes;
#   4. pipeline run --until clearinghouse (cluster maps the reads too); with REUSE_FROM, step 7 runs with
#      --reuse-from REUSE_FROM (fragments.py, Reuse: hits searched again, unchanged genomes linked);
#   5. the clearinghouse contig search: production's saved tables (SAVED/<sample>) when this run's queries are the
#      same set (clearinghouse import-hits' checks), else the export's contigs/run_skani.sh on poplar (~5 min,
#      8 threads, nice 10), imported with the same checks; then summarize.
#   Steps 7 and 8 refuse rather than wait when memory is short (their guards keep 20 GB free), so a lane holds one of
#   HEAVY_SLOTS (default 3) slot locks in $LOCKDIR (default /mnt/hot/magp_rf/.locks) from step 7 to the end of step 8
#   and starts only once MemAvailable >= HEAVY_NEED_GB (default 76: step 8's 54 GB peak + the 20 GB floor + margin);
#   the wait is a timing row (heavy_wait). With REUSE_FROM, step 7 is followed by the spot check (step7_headers
#   spot, SPOT_N linked genomes, default 20, rebuilt in scratch and compared byte for byte; Andrew 2026-12-28 1:15 AM
#   CST via taxfold): a mismatch stops the lane. References fetched by any stage go to REF_FETCH (default
#   mag_pipeline/cache/ref_contigs_fetched, exported as MAGP_REF_CONTIGS_FETCH), never into the shared cache, so the
#   reference set stays the pinned one (Andrew 2026-12-28).
#   LANE_PART (default all) splits a lane between two machines (Andrew 2026-12-28: give FF part of the 37 lanes;
#   tools/rf_ff.sh). ff: steps 1-4 (step 6 to the local clearinghouse stage), then exit 0 with "FF part done" (no
#   DONE line): FF cannot reach poplar. finish (on FM, once the FF part's outputs are copied back to the same paths):
#   no step 6-9 stage runs; the pinned code must be the FF part's (its "pinned:" line), every pipeline stage must be
#   recorded done (pipeline run --dry-run), the spot check runs again on FM (spot_fm.json), then step 5, du, DONE.
#   The split of 2026-12-28 (the first FF check failed only on CheckM2 numbers, which depend on the file system's
#   listing order: analysis/refine_first_merge/FF_CHECK_RESULT.md) keeps every CheckM2 stage (recruit-qc, cluster-pool)
#   on FM: fm6 (FM): steps 1-2 (step 6 with its gate, the reads), then exit 0 with "FM step-6 part done"; ffmid (FF):
#   refuses unless steps 6 are recorded done (pipeline dry run up to recruit-qc) and the reads were imported, then
#   steps 3-4 up to greedy (step 7, spot check, step 8, greedy), exit 0 with "FF part done (LANE_PART=ffmid";
#   finish8 (FM, once the FF part's outputs are copied back): same pinned code, every stage up to greedy recorded done,
#   then pool and the local clearinghouse stage here (post8), every stage recorded done, spot check again, step 5.
# Every step's wall time, peak RSS and FM's load average at its start and end go to <run>/logs/rf_lane.timing.tsv;
# disk use at the end to rf_lane.du.tsv (new_kb: blocks not shared with REUSE_FROM's files, du counting each
# hard-linked inode once). Touch <run>/STOP to stop before the next step. Exit 0 only when every step finished.
set -uo pipefail
RUN=$(realpath "$1")
NAME=$(basename "$RUN")
THREADS=${THREADS:-8}
REUSE_FROM=${REUSE_FROM:-}
REUSE_ACCEPT_CODE=${REUSE_ACCEPT_CODE:-}
REFDB_GIDS=${REFDB_GIDS:-}; TARGETS_LIST=${TARGETS_LIST:-}; CLUSTER_EXTRA=${CLUSTER_EXTRA:-}
[ -n "$REFDB_GIDS" ] && REFDB_GIDS=$(realpath "$REFDB_GIDS")
[ -n "$TARGETS_LIST" ] && TARGETS_LIST=$(realpath "$TARGETS_LIST")
CONVERTER=${CONVERTER:-$HOME/Documents/codiffusion_bioreactor/bvbrc_to_kbase_genome.py}
[ -n "$REUSE_FROM" ] && REUSE_FROM=$(realpath "$REUSE_FROM")
if [ -z "${HOT:-}" ]; then
  if [ -n "$REUSE_FROM" ]; then HOT=$(df --output=target "$(readlink -f "$REUSE_FROM/fragments")" | tail -1)/magp_rf
  else HOT=/mnt/hot/magp_rf; fi
fi
# step 8 and later may live on another disk than step 7 (whose linked genomes must stay on production's): e.g. a
# sample whose production step 7 is on /mnt/cold, with STEP8_OUT=/mnt/hot/magp_rf
STEP8_OUT=${STEP8_OUT:-$HOT}
# one card lock for every lane, whatever disk its outputs are on
GPU_LOCK=${GPU_LOCK:-/mnt/hot/magp_rf/.gpu.lock}
SAVED=${SAVED:-/mnt/hot/magp_greedyB/hits_saved}
PRFBA=$HOME/Documents/prFBA
CODE=${CODE:-$PRFBA}
SNAP_READS=${READS_CODE:-$CODE}
PY=$HOME/Documents/py_venv/bin/python
MM2=$HOME/Documents/EmilyKin/meta/mag_gene_ab/tools/minimap2-2.28_x64-linux/minimap2
REF_FETCH=${REF_FETCH:-$PRFBA/mag_pipeline/cache/ref_contigs_fetched}
HEAVY_SLOTS=${HEAVY_SLOTS:-3}; HEAVY_NEED_GB=${HEAVY_NEED_GB:-76}; LOCKDIR=${LOCKDIR:-/mnt/hot/magp_rf/.locks}
SPOT_N=${SPOT_N:-20}
LANE_PART=${LANE_PART:-all}
case "$LANE_PART" in all|ff|finish|fm6|ffmid|finish8) ;;
  *) echo "LANE_PART must be all, ff, finish, fm6, ffmid or finish8: $LANE_PART" >&2; exit 2 ;; esac
export MAGP_GTDB_SKANI_DB=$PRFBA/skani_db/skani_gtdb_r226-v0.3 GIT_OPTIONAL_LOCKS=0
export MAGP_REF_CONTIGS_FETCH=$REF_FETCH
PINNED=("$CONVERTER")
for f in mag_skani_hits.py select_references.py build_synthetic_genomes.py prefetch_gene_families.py mag_read_lca.py \
         pfunc_estimator.py; do PINNED+=("$(readlink -f "$CODE/$f")"); done
PIN_SHA=$(sha256sum "${PINNED[@]}")
L=$RUN/logs; W=$STEP8_OUT/$NAME/reads_route
mkdir -p "$L" "$W"
TIMING=$L/rf_lane.timing.tsv
[ -e "$TIMING" ] || printf 'step\tstart\tend\twall_s\tmaxrss_kb\trc\tload_start\tload_end\n' > "$TIMING"
log() { echo "[rf_lane $NAME $(date '+%F %T %Z')] $*" | tee -a "$L/rf_lane.log"; }
conv_check() {   # conv_check <when>: stop (rc 6) when a PINNED file is no longer the one the lane started with
  local now; now=$(sha256sum "${PINNED[@]}")
  [ "$now" = "$PIN_SHA" ] || { log "FAILED: pinned code changed $1: $(diff <(echo "$PIN_SHA") <(echo "$now") | grep '^>' | tr '\n' ' ')"; exit 6; }; }
load() { cut -d' ' -f1-3 /proc/loadavg | tr ' ' '/'; }
step() {   # step <name> cmd...
  local name=$1; shift
  [ -e "$RUN/STOP" ] && { log "STOP file: stopping before $name"; exit 4; }
  conv_check "before $name"
  log "$name: $*"
  local s0 l0; s0=$(date '+%F %T %Z'); l0=$(load)
  /usr/bin/time -o "$L/.time.$name" -f "%e\t%M" "$@" >> "$L/rf_lane.$name.log" 2>&1
  local rc=$?
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$s0" "$(date '+%F %T %Z')" "$(tail -1 "$L/.time.$name")" "$rc" \
    "$l0" "$(load)" >> "$TIMING"
  conv_check "during $name"
  [ $rc -eq 0 ] || { log "FAILED $name rc=$rc (see $L/rf_lane.$name.log)"; exit $rc; }
}
gpu_wait() {     # hold $GPU_LOCK (fd 9) and wait for GPU_FREE_MB free on the card; the wait is a timing row
  local need=${GPU_FREE_MB:-5000} cap=${GPU_WAIT_S:-21600} t0 s0 l0 f
  s0=$(date '+%F %T %Z'); l0=$(load); t0=$(date +%s)
  mkdir -p "$(dirname "$GPU_LOCK")"; exec 9>"$GPU_LOCK"; flock 9
  while :; do
    f=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits | head -1 | tr -d ' ')
    [ "${f:-0}" -ge "$need" ] && break
    [ $(( $(date +%s) - t0 )) -gt "$cap" ] && { log "FAILED: the GPU has ${f} MiB free after ${cap} s (need $need)"; exit 7; }
    [ -e "$RUN/STOP" ] && { log "STOP file: stopping while waiting for the GPU"; exit 4; }
    sleep 60
  done
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' gpu_wait "$s0" "$(date '+%F %T %Z')" "$(( $(date +%s) - t0 ))" "" 0 \
    "$l0" "$(load)" >> "$TIMING"
  log "gpu: ${f} MiB free (need $need), after $(( $(date +%s) - t0 )) s"; }
heavy_acquire() {   # hold one of HEAVY_SLOTS slot locks (fd 8) and wait for HEAVY_NEED_GB available; a timing row
  local t0 s0 l0 i got=0 avail cap=${HEAVY_WAIT_S:-86400}
  s0=$(date '+%F %T %Z'); l0=$(load); t0=$(date +%s); mkdir -p "$LOCKDIR"
  while :; do
    for i in $(seq 1 "$HEAVY_SLOTS"); do
      exec 8>"$LOCKDIR/heavy.$i"
      if flock -n 8; then got=$i; break; fi
      exec 8>&-
    done
    if [ "$got" -gt 0 ]; then
      avail=$(awk '/MemAvailable/ {print int($2/1048576)}' /proc/meminfo)
      [ "$avail" -ge "$HEAVY_NEED_GB" ] && break
      exec 8>&-; got=0                       # give the slot back while memory is short
    fi
    [ $(( $(date +%s) - t0 )) -gt "$cap" ] && { log "FAILED: no heavy slot with ${HEAVY_NEED_GB} GB after ${cap} s"; exit 7; }
    [ -e "$RUN/STOP" ] && { log "STOP file: stopping while waiting for a heavy slot"; exit 4; }
    sleep 60
  done
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' heavy_wait "$s0" "$(date '+%F %T %Z')" "$(( $(date +%s) - t0 ))" "" 0 \
    "$l0" "$(load)" >> "$TIMING"
  log "heavy slot $got of $HEAVY_SLOTS, ${avail} GB available, after $(( $(date +%s) - t0 )) s"; }
gate() { $PY -m mag_pipeline pipeline gate-check --run-dir "$RUN" > "$L/gate_$1.log" 2>&1 || return 1
  awk '/"state": *"/ && !f {f=1; print}' "$L/gate_$1.log" | grep -Eq '"state": *"applied"'; }
cd "$CODE" || exit 1
PIN_LINE=$(echo "$PIN_SHA" | awk '{printf "%s %s; ", substr($1,1,12), $2}')
PREV_PIN=$(grep -o 'pinned: .*' "$L/rf_lane.log" 2>/dev/null | tail -1 | sed 's/^pinned: //')
log "code $CODE; HOT $HOT; STEP8_OUT $STEP8_OUT; REUSE_FROM ${REUSE_FROM:-none}; accept ${REUSE_ACCEPT_CODE:-none}"
log "REFDB_GIDS ${REFDB_GIDS:-none}; TARGETS_LIST ${TARGETS_LIST:-none}; REF_FETCH $REF_FETCH; heavy slots $HEAVY_SLOTS (need ${HEAVY_NEED_GB} GB); spot $SPOT_N; part $LANE_PART on $(hostname)"
log "pinned: $PIN_LINE"

all_done() {   # all_done UNTIL TAG: every stage up to UNTIL recorded done (pipeline dry run), else FAILED (rc 9)
  $PY -m mag_pipeline pipeline run --run-dir "$RUN" --rule combined --threads "$THREADS" --until "$1" \
    --dry-run > "$L/rf_lane.$2.log" 2>&1 || { log "FAILED: pipeline dry run (see $L/rf_lane.$2.log)"; exit 9; }
  local nd; nd=$(grep -cvE '^[a-z0-9-]+ +skip \(done\)' "$L/rf_lane.$2.log")
  [ "$nd" = 0 ] || { log "FAILED: $nd plan lines up to $1 are not 'skip (done)' (see $L/rf_lane.$2.log)"; exit 9; }
}
if [ "$LANE_PART" = finish ] || [ "$LANE_PART" = finish8 ]; then
  # the FF part's outputs, copied back: same pinned code, every stage recorded done, spot check again here
  [ "$PREV_PIN" = "$PIN_LINE" ] || { log "FAILED: pinned code differs from the FF part's (${PREV_PIN:-no pinned line})"; exit 6; }
  if [ "$LANE_PART" = finish8 ]; then
    grep -q 'FF part done (LANE_PART=ffmid' "$L/rf_lane.log" || { log "FAILED: no 'FF part done (LANE_PART=ffmid' line in the lane log"; exit 9; }
    all_done greedy finish8_plan        # nothing before the pool may run here (step 8 outside a heavy slot)
    log "finish8: steps 6 to greedy recorded done (pipeline dry run); pool and the local clearinghouse stage run on $(hostname)"
    step post8 $PY -m mag_pipeline pipeline run --run-dir "$RUN" --rule combined --threads "$THREADS" \
      --until clearinghouse
  else
    grep -q 'FF part done' "$L/rf_lane.log" || { log "FAILED: no 'FF part done' line in the lane log"; exit 9; }
  fi
  all_done clearinghouse finish_plan
  log "finish: every stage recorded done (pipeline dry run), pinned code the FF part's"
  if [ -n "$REUSE_FROM" ] && [ "$SPOT_N" -gt 0 ]; then
    step spot_fm $PY -m mag_pipeline.step7_headers spot --run-dir "$RUN" --n "$SPOT_N" --out "$L/spot_fm.json"
    log "spot check on $(hostname): $($PY -c "import json,sys; r=json.load(open(sys.argv[1])); print(r['n'], 'linked genomes rebuilt,', sum(x['status']=='equal' for x in r['keys']), 'byte-identical of', r['n_linked'], 'linked')" "$L/spot_fm.json")"
  fi
else

if [ "$LANE_PART" = ffmid ]; then
  # step 6 belongs to FM (its gate runs CheckM2): it must be recorded done, its reads imported on FM's GPU
  grep -q 'FM step-6 part done' "$L/rf_lane.log" || { log "FAILED: no 'FM step-6 part done' line in the lane log"; exit 9; }
  all_done recruit-qc ffmid_plan
  grep -q '"backend": "gpu"' "$RUN/recruit/summary.json" 2>/dev/null \
    || { log "FAILED: step 6's reads are not imported (recruit/summary.json backend gpu)"; exit 9; }
  log "ffmid: step 6 recorded done on FM (pipeline dry run up to recruit-qc, reads imported); steps 7 to greedy run on $(hostname)"
fi

# 1. step 6 contigs + recruit-qc
step recruit_contigs $PY -m mag_pipeline pipeline run --run-dir "$RUN" --rule combined --threads "$THREADS" \
  --until recruit-qc --no-reads
gate before || { log "FAILED: gate not applied after recruit-qc"; exit 1; }

# raw reads: run.json's, or, when those are missing, the FM copy that <rollout>/<sample>/READS_ON_FM lists. The 18
# R1/SF2 samples: their reads were copied from poplar to /mnt/hot/salterns_reads_poplar on 2026-12-16 (md5-checked)
# and run.json still names <rollout>/reads/<sample>/, which does not exist; production ran their step-6 read job on
# poplar and their step 8 with cluster --reads1/--reads2 on the FM copy (clusters/work/pool.json params). run.json
# is not changed (step 7 probes run.json's read files for the read length and must see what production's step 7
# saw). The copy is checked against READS_ON_FM's size and md5 first (step reads_md5); the paths then go to
# recruit-reads-job (job.json, which reads_job_remote.py reads) and to cluster (--reads1/--reads2).
read -r RJ1 RJ2 < <($PY -c "import json,sys; i=json.load(open(sys.argv[1]))['inputs']; print(i['reads1'], i['reads2'])" \
  "$RUN/run.json")
READS_JOB_ARGS=(); READS_CLUSTER=""
if [ -f "$RJ1" ] && [ -f "$RJ2" ]; then
  log "raw reads: run.json's ($RJ1, $RJ2)"
else
  RSAMPLE=$($PY -c "import json,sys; print(json.load(open(sys.argv[1]))['sample'])" "$RUN/run.json")
  MARK=$(dirname "$(dirname "$(dirname "$RJ1")")")/$RSAMPLE/READS_ON_FM
  [ -s "$MARK" ] || { log "FAILED: raw reads $RJ1 / $RJ2 missing, and no $MARK"; exit 8; }
  F1=$(awk 'NF == 3 && $3 ~ /\/map_1\.fq\.gz$/ {print $3}' "$MARK"); F2=$(awk 'NF == 3 && $3 ~ /\/map_2\.fq\.gz$/ {print $3}' "$MARK")
  [ -n "$F1" ] && [ -n "$F2" ] && [ "$(awk 'NF' "$MARK" | wc -l)" = 2 ] \
    || { log "FAILED: $MARK does not list one map_1.fq.gz and one map_2.fq.gz"; exit 8; }
  while read -r md5 size f; do
    [ -f "$f" ] && [ "$(stat -c %s "$f")" = "$size" ] \
      || { log "FAILED: $f is missing or not ${size} bytes ($MARK)"; exit 8; }
  done < <(awk 'NF' "$MARK")
  awk 'NF {print $1 "  " $3}' "$MARK" > "$L/reads_on_fm.md5"
  step reads_md5 md5sum -c --strict "$L/reads_on_fm.md5"
  READS_JOB_ARGS=(--reads1 "$F1" --reads2 "$F2"); READS_CLUSTER=" --reads1 $F1 --reads2 $F2"
  log "raw reads: run.json's are missing ($RJ1); the FM copy $MARK lists ($F1, $F2), size and md5 checked"
fi

# 2. step 6 reads on the GPU
if ! grep -q '"backend": "gpu"' "$RUN/recruit/summary.json" 2>/dev/null; then
  DBH=$($PY -c "import json,sys; print(json.load(open(sys.argv[1]))['hash'])" "$RUN/recruit/db/build_key.json")
  step reads_job $PY -m mag_pipeline recruit-reads-job --run-dir "$RUN" "${READS_JOB_ARGS[@]}"
  rsync -a --exclude '*.mmi' "$RUN/recruit/db/" "$W/db/"
  gpu_wait
  step reads_gpu env OMP_NUM_THREADS=2 nice -n 10 $PY "$SNAP_READS/mag_pipeline/tools/reads_job_remote.py" \
    --job "$RUN/recruit/reads/job" --db "$W/db" --out "$W/out" --code "$SNAP_READS" --minimap2 "$MM2" \
    --backend gpu --threads 2 --python "$PY"
  exec 9>&-                                  # the card is free for the other lane
  step reads_import $PY -m mag_pipeline recruit-import-reads --run-dir "$RUN" --calls "$W/out/reads_all"
  gate after || { log "FAILED: gate not applied after the read import"; exit 1; }
  $PY - "$RUN" "$DBH" <<'PY' >> "$L/rf_lane.log" 2>&1 || { log "FAILED: read import verification"; exit 3; }
import json, sys
run, dbh = sys.argv[1], sys.argv[2]
r = json.load(open(run + "/recruit/summary.json"))["reads"]
job = json.load(open(run + "/recruit/reads/job/job.json"))
now = json.load(open(run + "/recruit/db/build_key.json"))["hash"]
be, n = (r.get("classify") or {}).get("backend"), r.get("classified_pairs")
ok = be == "gpu" and n == job["unbinned_pairs"] and now == dbh
print(f"verify: backend {be}, classified {n} vs job {job['unbinned_pairs']}, db hash same {now == dbh}: {'OK' if ok else 'BAD'}")
sys.exit(0 if ok else 3)
PY
  # the read job's inputs and its copy of the recruit database (rsync above; the run keeps recruit/db, which the
  # check above hashed) are not needed once the calls are imported: ~1.2 GB per sample
  rm -f "$W/out/unbinned_1.fq.gz" "$W/out/unbinned_2.fq.gz"
  rm -rf "$W/db"
  log "reads imported and verified (removed the job's copy of the recruit database)"
fi

if [ "$LANE_PART" = fm6 ]; then
  log "FM step-6 part done (LANE_PART=fm6 on $(hostname)): step 6 and its reads; steps 7 to greedy follow on FF (LANE_PART=ffmid), the pool, the clearinghouse and DONE on FM (LANE_PART=finish8)"
  exit 0
fi

# 3. heavy outputs: step 7 on $HOT, step 8 (and, following it, greedy, pool, clearinghouse) on $STEP8_OUT
for d in fragments clusters; do
  base=$HOT; [ "$d" = clusters ] && base=$STEP8_OUT
  if [ ! -e "$RUN/$d" ]; then mkdir -p "$base/$NAME/$d" && ln -s "$base/$NAME/$d" "$RUN/$d"; fi
done

# 4. steps 7 to the clearinghouse
FA=""
if [ -n "$REUSE_FROM" ]; then
  FA="--reuse-from $REUSE_FROM"
  for m in $REUSE_ACCEPT_CODE; do FA="$FA --reuse-accept-code $m"; done
fi
[ -n "$REFDB_GIDS" ] && FA="${FA:+$FA }--refdb-gids $REFDB_GIDS"
FARGS=()
[ -n "$FA" ] && FARGS+=(--args "fragments=$FA")
# a REFDB_GIDS step 7 records itself as a pilot (summary refdb_subset_n), which cluster refuses unless
# --allow-partial-step7 (recorded in its summary): give it in CLUSTER_EXTRA when the gids list is a whole pinned REFDB
CA="${TARGETS_LIST:+--targets-list $TARGETS_LIST}${CLUSTER_EXTRA:+ $CLUSTER_EXTRA}$READS_CLUSTER"
[ -n "$CA" ] && FARGS+=(--args "cluster=${CA# }")
heavy_acquire
step fragments $PY -m mag_pipeline pipeline run --run-dir "$RUN" --rule combined --threads "$THREADS" \
  --until fragments "${FARGS[@]}"
if [ -n "$REUSE_FROM" ] && [ "$SPOT_N" -gt 0 ]; then
  step spot $PY -m mag_pipeline.step7_headers spot --run-dir "$RUN" --n "$SPOT_N" --out "$L/spot.json"
  log "spot check: $($PY -c "import json,sys; r=json.load(open(sys.argv[1])); print(r['n'], 'linked genomes rebuilt,', sum(x['status']=='equal' for x in r['keys']), 'byte-identical of', r['n_linked'], 'linked')" "$L/spot.json")"
fi
step cluster $PY -m mag_pipeline pipeline run --run-dir "$RUN" --rule combined --threads "$THREADS" \
  --until cluster "${FARGS[@]}"
exec 8>&-                                    # the heavy slot is free for the next lane
if [ "$LANE_PART" = ffmid ]; then
  step greedy $PY -m mag_pipeline pipeline run --run-dir "$RUN" --rule combined --threads "$THREADS" \
    --until greedy "${FARGS[@]}"
  [ -e "$RUN/pool" ] && { log "FAILED: pool/ exists after the FF part (the pool belongs to FM)"; exit 9; }
  log "FF part done (LANE_PART=ffmid on $(hostname)): steps 7 to greedy; the pool, the clearinghouse and DONE follow on FM (LANE_PART=finish8)"
  exit 0
fi
step post8 $PY -m mag_pipeline pipeline run --run-dir "$RUN" --rule combined --threads "$THREADS" \
  --until clearinghouse "${FARGS[@]}"
if [ "$LANE_PART" = ff ]; then
  log "FF part done (LANE_PART=ff on $(hostname)): step 6 to the local clearinghouse stage; the contig search, du and DONE follow on FM (LANE_PART=finish)"
  exit 0
fi
fi

# 5. the clearinghouse contig search
SAMPLE=$($PY -c "import json,sys; print(json.load(open(sys.argv[1]))['sample'])" "$RUN/run.json")
CH=$RUN/clearinghouse
if $PY -m mag_pipeline clearinghouse import-hits --run-dir "$RUN" --from "$SAVED/$SAMPLE" \
     >> "$L/rf_lane.ch_import_saved.log" 2>&1; then
  log "clearinghouse: production's saved tables qualify for this run's queries (imported from $SAVED/$SAMPLE)"
else
  log "clearinghouse: production's saved tables do not qualify ($(tail -1 "$L/rf_lane.ch_import_saved.log")): poplar"
  PD=/scratch1/afreiburger/magp_rf/$NAME/contigs
  log "poplar: $(ssh poplar 'uptime' 2>&1)"
  ssh poplar "mkdir -p $PD && rm -f $PD/run.log $PD/hits_*" || { log "FAILED: poplar mkdir"; exit 5; }
  rsync -a "$CH/export.json" "$CH/contigs/queries.fa" "$CH/contigs/run_skani.sh" "poplar:$PD/" \
    || { log "FAILED: rsync to poplar"; exit 5; }
  s0=$(date '+%F %T %Z'); l0=$(load); t0=$(date +%s)
  ssh poplar "cd $PD && setsid nohup bash run_skani.sh > run.out 2>&1 < /dev/null &" || { log "FAILED: poplar start"; exit 5; }
  until ssh poplar "grep -q 'all done' $PD/run.log" 2>/dev/null; do
    [ $(( $(date +%s) - t0 )) -gt 7200 ] && { log "FAILED: poplar skani not done after 2 h ($PD)"; exit 5; }
    sleep 30
  done
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' ch_poplar_skani "$s0" "$(date '+%F %T %Z')" "$(( $(date +%s) - t0 ))" \
    "" 0 "$l0" "$(load)" >> "$TIMING"
  mkdir -p "$STEP8_OUT/$NAME/ch_search"
  rsync -a "poplar:$PD/" "$STEP8_OUT/$NAME/ch_search/" || { log "FAILED: rsync from poplar"; exit 5; }
  step ch_import $PY -m mag_pipeline clearinghouse import-hits --run-dir "$RUN" --from "$STEP8_OUT/$NAME/ch_search"
fi
step ch_summarize $PY -m mag_pipeline clearinghouse summarize --run-dir "$RUN"

# disk: apparent bytes, and the blocks not shared with REUSE_FROM's files (du counts a hard-linked inode once per
# call, so the second line of `du -sk <production's> <ours>` is what this run adds)
{ printf 'what\tbytes\tnew_kb\n'
  printf '%s\t%s\t%s\n' "$RUN" "$(du -sb "$RUN" 2>/dev/null | cut -f1)" "$(du -sk "$RUN" 2>/dev/null | cut -f1)"
  for d in $(ls -d "$HOT/$NAME"/* "$STEP8_OUT/$NAME"/* 2>/dev/null | sort -u); do
    b=$(du -sb "$d" 2>/dev/null | cut -f1); k=$(du -sk "$d" 2>/dev/null | cut -f1)
    p=$([ -n "$REUSE_FROM" ] && readlink -f "$REUSE_FROM/$(basename "$d")" 2>/dev/null)
    [ -n "$p" ] && [ -d "$p" ] && k=$(du -sk "$p" "$d" 2>/dev/null | sed -n 2p | cut -f1)
    printf '%s\t%s\t%s\n' "$d" "$b" "$k"
  done; } > "$L/rf_lane.du.tsv"
log "DONE"
