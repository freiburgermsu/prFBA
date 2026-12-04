#!/usr/bin/env bash
# Planted benchmark after the Batch B merge and the integration pass (orchestrator, 2026-12-03 CST;
# reference-DNA and genome-feature prefetch, fidelity gate in both scopes and polling memory
# checks added 2026-12-04 CST). Runs, in order, from a frozen code snapshot (PLANTED_ROOT), as
# ONE systemd user unit:
#   1. Fresh step 1 for the three samples whose stored step 1 was searched in skani's full-index
#      mode (> 50 bins in one call): R2A_C_D2 (52 bins), R2_C_D1 (60), R2_restored_C_black (53).
#      Their old run dir is kept as work/<S>/sample_run.indexed_2026-12-03; synth.skani_search
#      now searches in calls of <= 50 MAGs with hits in the canonical order (DESIGN 6).
#   2. Re-application of the current translate + select to the stored raw hits of the other ten
#      samples (run_planted sample-step1; no search), put in the canonical hit order first
#      (synth.canonical_record, as production step 1 orders them). Measured on true copies
#      (3:16-3:18 AM CST, 2026-12-04): in these ten samples (285 bins) the selected references
#      change for 0 bins, hits_mapped differs for 81 (80 reordered, 1 only by the match_type
#      alias of `reason` in unmapped_hits) and the selection's decisions log for 5 (tied hits
#      swap rank); the pointers record exactly these as recomputed_differs (selection 5,
#      hits_mapped 81; on the stored order it was 0 and 27). Of the 1,679 chimeras, re-derived
#      in the canonical order from their stored records, 0 change their selected references
#      and 26 their decisions log.
#   3. Reference DNA prefetch (run_planted prefetch-refs, 3 retries, 4 workers): the contigs of
#      every genome in the competitor panels of every chimera, both scopes, all 13 samples, into
#      mag_pipeline/cache/ref_contigs; report work/prefetch_refs.json. If a genome still has no
#      DNA afterwards it exits 2 and the chain stops before any stage: `evidence` would drop
#      that competitor from the panel (recorded as panel_missing_dna, which score_planted
#      refuses to score). Then full_run.sh fidelity-genomes: the genome features
#      (mag_pipeline/cache/genomes) every MAG of the fidelity mini runs is built from (the own
#      references of FIDELITY_SAMPLE's bins and of its picked chimeras), 3 attempts, report
#      work/<FIDELITY_SAMPLE>/fidelity_genomes.json; a genome still without them exits 2 and
#      stops the chain here, not at the fidelity gate hours later (a chimera built without them
#      is 'failed' in its mini run, 'built' in the batched evidence). Relaunch once BV-BRC
#      answers.
#   4. full_run.sh chimeras, search, gunc, evidence (all samples, both scopes; none exists yet
#      except the 18 + 18 pilot records of R2A_B_H2O, which are stale: plib.AUDIT_CODE hashes
#      contig_audit.py and qc.py, which the merge changed), score, fidelity, checkm2.
#      `fidelity` compares the batched evidence with audit_iteration on mini runs in BOTH
#      scopes (FIDELITY_SAMPLE, default R2_A_H2O: 8 chimeras, one per class x dose 0 / > 0) and
#      gates: unless every report.json and compare.json exists, covers those chimeras and shows
#      equal cells and decisions, the stage fails and the chain stops (score_planted
#      --check-fidelity names each report and flag). `checkm2` stages scope sample, which
#      decides, under score_sample's chosen point.
#   5. panel_gate.sh panel-evidence, panel-score, gate, beside.
# Memory: before each stage the chain waits (60 s polls, up to WAIT_MIN minutes) until FM has at
# least NEED_GB available. It exports NEED_FREE_WAIT_MIN=$WAIT_MIN, so these checks of the
# stages also poll every 60 s (NEED_FREE_POLL_S) for up to WAIT_MIN minutes instead of stopping
# at once: need_free per sample inside the gunc and evidence loops and at search, checkm2,
# panel-evidence and gate, and checkm2_subset's just before CheckM2. A stop (exit 3 on memory,
# or any failure) ends the unit; a relaunch resumes: steps 1-3 are quick when current, and
# every stage keeps its current outputs except `score` and the reports, which are rewritten
# (minutes), and `fidelity`, which redoes its 16 mini runs.
# Network and writes outside the work dir: prefetch-refs, fidelity-genomes and `evidence` fetch
# from BV-BRC (`evidence` only what is still missing), and the fresh step 1 and the fidelity
# mini runs fetch genome features (only what is still missing); between them they write the
# shared caches mag_pipeline/cache/genomes and mag_pipeline/cache/ref_contigs. CheckM2 runs use a
# temporary TMPDIR /tmp/ro_<hex> (qc._short_tmp, removed afterwards). Everything else goes to
# PLANTED_WORK; nothing to runs/.
#
#   SNAP=<snapshot prFBA> bash postmerge_chain.sh            # inside the unit (see launch below)
#   launch (snapshot from mag_pipeline/tools/code_snapshot.sh <tag>):
#     systemd-run --user --unit planted-postmerge --collect -p LimitNOFILE=1048576 \
#       -p MemoryMax=40G -p MemorySwapMax=0 -p CPUWeight=50 --nice=10 \
#       --setenv=SNAP=<snapshot prFBA> --setenv=PLANTED_THREADS=10 \
#       --working-directory=/home/freiburger/Documents/prFBA \
#       bash <snapshot prFBA>/mag_pipeline/validation/planted/run/postmerge_chain.sh
set -euo pipefail
SNAP=${SNAP:?set SNAP to the code snapshot prFBA directory}
export PLANTED_ROOT=$SNAP
export PLANTED_THREADS=${PLANTED_THREADS:-16}
export PLANTED_WORK=${PLANTED_WORK:-/home/freiburger/Documents/prFBA/mag_pipeline/validation/planted/work}
W=$PLANTED_WORK
T=$PLANTED_THREADS
PY=/home/freiburger/Documents/py_venv/bin/python
M=mag_pipeline.validation.planted
RUNDIR=$SNAP/mag_pipeline/validation/planted/run
PILOT_RUN=/home/freiburger/Documents/prFBA/mag_pipeline/runs/R2A_B_H2O     # read only
NEED_GB=${NEED_GB:-70}
WAIT_MIN=${WAIT_MIN:-180}
export NEED_FREE_WAIT_MIN=$WAIT_MIN     # the stages' own need_free checks poll as wait_mem does
FRESH="R2A_C_D2 R2_C_D1 R2_restored_C_black"
REAPPLY="R2A_A_D1 R2A_A_D2 R2A_B_D2 R2A_B_H2O R2A_C_D1 R2_A_H2O R2_B_D1 R2_B_H2O R2_C_D2 R2_C_H2O"
cd "$SNAP"
log() { echo "[planted-postmerge $(date '+%F %T %Z')] $*"; }
for v in NEED_GB WAIT_MIN; do           # a non-number would make wait_mem's test fail forever
    case "${!v}" in ''|*[!0-9]*) log "$v='${!v}' must be a whole number: stopping"; exit 2 ;; esac
done
if [ -n "${NEED_FREE_POLL_S:-}" ]; then # need_free's poll (s; default 60): checked now, not at
    case "$NEED_FREE_POLL_S" in         # the first stage, after steps 1-3
        *[!0-9]*) poll_ok=0 ;;
        *) poll_ok=$(( 10#$NEED_FREE_POLL_S >= 1 )) ;;
    esac
    if [ "$poll_ok" -ne 1 ]; then
        log "NEED_FREE_POLL_S='$NEED_FREE_POLL_S' must be a whole number >= 1 (seconds): stopping"
        exit 2
    fi
fi
wait_mem() {
    local a waited=0
    while :; do
        a=$(awk '/^MemAvailable:/ {print int($2/1048576)}' /proc/meminfo)
        [ "$a" -ge "$NEED_GB" ] && return 0
        if [ "$waited" -ge "$WAIT_MIN" ]; then
            log "only $a GB available after $WAIT_MIN min (< $NEED_GB): stopping before $1"
            exit 3
        fi
        [ "$waited" -eq 0 ] && log "$a GB available (< $NEED_GB): waiting before $1"
        sleep 60; waited=$((waited + 1))
    done
}
run_stage() {   # run_stage <script> <stage>
    wait_mem "$2"
    log "stage $2: start"
    /usr/bin/time -v bash "$RUNDIR/$1" "$2"
    log "stage $2: done"
}
log "start: code $SNAP, work $W, threads $T"
# 1. fresh step 1 (chunked skani) for the three indexed-mode samples
for S in $FRESH; do
    if [ -d "$W/$S/sample_run" ] && [ ! -e "$W/$S/sample_run.indexed_2026-12-03" ]; then
        mv "$W/$S/sample_run" "$W/$S/sample_run.indexed_2026-12-03"
        log "$S: indexed-mode run dir kept as sample_run.indexed_2026-12-03"
    fi
    if [ -f "$W/$S/sample_run/iter0/step1.json" ]; then
        log "$S: fresh step 1 already present (resumed chain)"
    fi
    wait_mem "step1 $S"
    log "$S: step 1"
    /usr/bin/time -v $PY -m $M.run_planted --work "$W" sample-step1 --sample "$S" --threads "$T"
done
# 2. re-apply the current translate + select to the other samples' stored hits
for S in $REAPPLY; do
    if [ "$S" = R2A_B_H2O ]; then
        $PY -m $M.run_planted --work "$W" sample-step1 --sample "$S" --from-run "$PILOT_RUN"
    else
        $PY -m $M.run_planted --work "$W" sample-step1 --sample "$S" --threads "$T"
    fi
done
# 3. reference DNA of every chimera panel (both scopes), fetched with retries before any stage
log "prefetch-refs: reference DNA of every chimera panel, both scopes (BV-BRC)"
/usr/bin/time -v $PY -m $M.run_planted --work "$W" prefetch-refs --samples $FRESH $REAPPLY \
    --out "$W/prefetch_refs.json" --retries 3 --workers 4 || {
    rc=$?
    log "prefetch-refs failed (exit $rc; 2 = genomes still without DNA, see" \
        "$W/prefetch_refs.json): stopping before the stages"
    exit "$rc"
}
# 3b. genome features the fidelity mini runs build their MAGs from (FIDELITY_SAMPLE's bins and
#     picked chimeras), fetched with retries before any stage (full_run.sh fidelity-genomes)
log "fidelity-genomes: genome features of the fidelity mini runs (BV-BRC)"
/usr/bin/time -v bash "$RUNDIR/full_run.sh" fidelity-genomes || {
    rc=$?
    log "fidelity-genomes failed (exit $rc; 2 = genomes still without features, see" \
        "$W/${FIDELITY_SAMPLE:-R2_A_H2O}/fidelity_genomes.json): stopping before the stages"
    exit "$rc"
}
# 4. real-chimera arm
for st in chimeras search gunc evidence score fidelity checkm2; do
    run_stage full_run.sh "$st"
done
# 5. panel arm
for st in panel-evidence panel-score gate beside; do
    run_stage panel_gate.sh "$st"
done
log "done"
