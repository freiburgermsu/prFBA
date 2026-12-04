#!/usr/bin/env bash
# Step 6 (recruit.py) for every finished refine run, as a transient systemd user unit on FM, so it
# survives SSH drops and container replacement. NOT launched by its author: the orchestrator runs it.
#
#   bash mag_pipeline/validation/recruit_holdout/run_recruit.sh                 # all finished runs
#   RUNS="mag_pipeline/runs/R2A_B_H2O" STAGES="contigs reads" bash .../run_recruit.sh
#   STAGES=qc QC_THREADS=16 UNIT=magp-recruit-qc bash .../run_recruit.sh       # CheckM2 + GUNC
#   journalctl --user -u magp-recruit -f ; tail -f <run>/recruit/stage_<stage>.log
#   systemctl --user stop magp-recruit                                         # resumable
#
# Stages per run dir (each resumable: the DB and classify outputs are reused when their key files
# match; a stage that fails is logged and the next run continues):
#   contigs  recruit --threads THREADS: DB build (mag_read_lca build, asm20 index) + unbinned
#            contigs classified (--backend cpu). Pilot R2A_B_H2O (2026-12-03, 4 threads, FM load
#            ~80/64): 50,455 contigs (130 Mbp) vs a 0.21 Gbp DB (28 MAGs + 85 references) in
#            69 s wall, peak RSS 2.8 GB; disk ~1.1 GB/run (db.fna 0.2 GB, db.asm20.mmi 0.67 GB,
#            pool.fa 0.13 GB). Expect 1-4 min and < 6 GB per sample (larger assemblies, e.g.
#            R2A_A_D1 with 103k contigs >= 1 kb, and larger panels scale both linearly).
#   reads    recruit --no-contigs --reads: unbinned-pair mask (campaign mask + assembly mappings,
#            read-only, streamed by row group), extraction of the unbinned pairs (temporary gz
#            FASTQ, ~200 MB per 1 M pairs, deleted after classify), classify --preset sr (minimap2
#            sr index built on the fly from db.fna), read_assignments.parquet (1 M-row chunks).
#            Pilot R2A_B_H2O (2026-12-03, 4 threads, first 100k of its 19.25 M unbinned pairs):
#            mask 6 s (27.1 M pairs, 51.6 M mapping rows); extraction ~126k pairs/s (1 M pairs in
#            7.9 s); index 12.5 s, then 8.0 s per 100k pairs (mag_read_lca's single-threaded
#            decision loop, ~12.5k pairs/s with 90% of the pairs unaligned; more aligned pairs
#            are slower); parquet ~130k rows/s; peak 1.9 GB. Expect for R2A_B_H2O ~4 min
#            extraction + ~26 min classify + ~3 min parquet; other samples scale with their
#            unbinned pairs (2.4-30 M; unassembled pairs alone 2.4-24 M). < 4 GB RAM; temporary
#            FASTQ up to ~6 GB; ~1.9 MB kept per 100k pairs (paf.gz + reads.tsv.gz + parquet;
#            R2A_B_H2O ~0.37 GB). A rerun with unchanged inputs reuses the result (done file).
#            A sample without <S>.unassembled.mask.npy in its campaign dir fails this stage only
#            (2026-12-03: R2_restored_H2O, whose campaign lean step stopped at 8:19 AM CST).
#   qc       recruit-qc --threads QC_THREADS: CheckM2 + GUNC on the MAGs that gained contigs, the
#            loop's qc.gate per MAG, bins_gated/. The loop's QC of 20-28 MAGs took 7-11 min at
#            16 threads (CheckM2 1-3 min, GUNC 4-8 min); GUNC's DIAMOND peaked ~8.5 GB. Expect
#            ~10 min and < 20 GB per sample.
# Totals for the 15 salterns samples (~360 M raw pairs; ~250-300 M unbinned pairs, of which 196 M
# are unassembled), sequential: contigs < 1 h; reads ~7-10 h at THREADS=4 (READ_JOBS=3 samples at
# a time: ~3-4 h, ~12 GB RAM, up to ~18 GB temporary FASTQ); qc ~2.5 h at 16 threads. Disk kept
# ~25-30 GB (contigs ~1.1 GB, reads ~0.4 GB, qc ~0.3 GB per sample).
# Guards (checked before the unit is launched AND again inside it, so a direct --inner run is held
# to them too): THREADS <= 8, QC_THREADS <= 16, 1 <= READ_JOBS <= 3, READ_JOBS x THREADS <= 16
# minimap2 threads in the reads stage, and MEM_MAX (whole GB, e.g. 24G) >= 4 GB x READ_JOBS + 8 GB
# when the reads stage runs, so the unit refuses instead of being OOM-killed (4 GB per read job is
# the stage's planning figure: 1.9 GB measured on 100k pairs, full samples extrapolated). Each stage
# waits (up to WAIT_MIN minutes) until MemAvailable >= KEEP_FREE_GB + EXPECT_GB; unit capped at
# MemoryMax (default 24G; 40G for qc), MemorySwapMax=0, nice 10. GPU work never: every classify
# call is --backend cpu.
set -euo pipefail
PRFBA=/home/freiburger/Documents/prFBA
PY=/home/freiburger/Documents/py_venv/bin/python
HERE=$PRFBA/mag_pipeline/validation/recruit_holdout
STAGES=${STAGES:-"contigs reads"}
THREADS=${THREADS:-4}
QC_THREADS=${QC_THREADS:-16}
READ_JOBS=${READ_JOBS:-1}
KEEP_FREE_GB=${KEEP_FREE_GB:-40}
WAIT_MIN=${WAIT_MIN:-120}
UNIT=${UNIT:-magp-recruit}
case " $STAGES " in *" qc "*) MEM_MAX=${MEM_MAX:-40G} ;; *) MEM_MAX=${MEM_MAX:-24G} ;; esac
if [ -z "${RUNS:-}" ]; then
    RUNS=""
    for d in "$PRFBA"/mag_pipeline/runs/*/; do
        [ -f "$d/final/selection.json" ] && RUNS="$RUNS ${d%/}"
    done
fi

guards() {     # resource caps; returns 2 (with a message) when one is violated
    local n
    for n in THREADS QC_THREADS READ_JOBS; do
        [[ "${!n}" =~ ^[0-9]+$ ]] || { echo "$n must be a whole number (got '${!n}')" >&2; return 2; }
    done
    if [ "$THREADS" -lt 1 ] || [ "$THREADS" -gt 8 ] || [ "$QC_THREADS" -lt 1 ] || [ "$QC_THREADS" -gt 16 ]; then
        echo "1 <= THREADS <= 8 and 1 <= QC_THREADS <= 16 on FM" >&2; return 2
    fi
    if [ "$READ_JOBS" -lt 1 ] || [ "$READ_JOBS" -gt 3 ]; then
        echo "1 <= READ_JOBS <= 3 on FM (got $READ_JOBS)" >&2; return 2
    fi
    case " $STAGES " in
        *" reads "*)
            if [ $((READ_JOBS * THREADS)) -gt 16 ]; then
                echo "READ_JOBS x THREADS = $((READ_JOBS * THREADS)) > 16 minimap2 threads" >&2; return 2
            fi
            [[ "$MEM_MAX" =~ ^[0-9]+G$ ]] || { echo "MEM_MAX must be whole GB like 24G (got '$MEM_MAX')" >&2; return 2; }
            if [ "${MEM_MAX%G}" -lt $((4 * READ_JOBS + 8)) ]; then
                echo "MEM_MAX $MEM_MAX < $((4 * READ_JOBS + 8))G needed by READ_JOBS=$READ_JOBS" >&2; return 2
            fi ;;
    esac
    return 0
}

expect_gb() { case "$1" in contigs) echo 6 ;; reads) echo $((4 * READ_JOBS)) ;; qc) echo 20 ;; esac; }

wait_mem() {   # $1 = GB needed on top of KEEP_FREE_GB
    local need=$(( KEEP_FREE_GB + $1 )) waited=0 avail
    while :; do
        avail=$(awk '/MemAvailable/ {printf "%d", $2/1048576}' /proc/meminfo)
        [ "$avail" -ge "$need" ] && return 0
        [ "$waited" -ge "$WAIT_MIN" ] && { echo "[$(date '+%F %T %Z')] only ${avail} GB available (< ${need}); giving up" >&2; return 1; }
        echo "[$(date '+%F %T %Z')] ${avail} GB available < ${need}; waiting 5 min" >&2
        sleep 300; waited=$((waited + 5))
    done
}

stage() {      # $1 = stage, $2 = run dir
    local s=$1 r=$2 log
    mkdir -p "$r/recruit"
    log="$r/recruit/stage_$s.log"
    wait_mem "$(expect_gb "$s")" || return 1
    echo "[$(date '+%F %T %Z')] $s $r" | tee -a "$log"
    case "$s" in
        contigs) /usr/bin/time -v "$PY" -m mag_pipeline recruit --run-dir "$r" --threads "$THREADS" >> "$log" 2>&1 ;;
        reads)   /usr/bin/time -v "$PY" -m mag_pipeline recruit --run-dir "$r" --no-contigs --reads --threads "$THREADS" >> "$log" 2>&1 ;;
        qc)      /usr/bin/time -v "$PY" -m mag_pipeline recruit-qc --run-dir "$r" --threads "$QC_THREADS" >> "$log" 2>&1 ;;
    esac
}

if [ "${1:-}" = "--inner" ]; then
    guards || exit 2
    cd "$PRFBA"
    fails=0
    for s in $STAGES; do
        if [ "$s" = reads ] && [ "$READ_JOBS" -gt 1 ]; then
            export -f stage wait_mem expect_gb
            export PY THREADS QC_THREADS KEEP_FREE_GB WAIT_MIN READ_JOBS
            failf=$(mktemp)
            printf '%s\n' $RUNS | xargs -P "$READ_JOBS" -I{} bash -c \
                'stage reads "$1" || echo "FAILED reads $1" | tee -a "$2"' _ {} "$failf" || true
            fails=$((fails + $(wc -l < "$failf"))); rm -f "$failf"
            continue
        fi
        for r in $RUNS; do
            stage "$s" "$r" || { echo "FAILED $s $r"; fails=$((fails + 1)); }
        done
    done
    echo "[$(date '+%F %T %Z')] done; $fails failed stage(s)"
    exit 0
fi

guards || exit 2
[ -n "${RUNS// }" ] || { echo "no finished refine run (final/selection.json) found" >&2; exit 1; }
echo "FM now: $(uptime)"; free -g | sed -n 1,2p
echo "runs:$RUNS"; echo "stages: $STAGES"
systemd-run --user --unit "$UNIT" --collect \
    -p LimitNOFILE=1048576 -p Nice=10 -p MemoryMax="$MEM_MAX" -p MemorySwapMax=0 \
    --working-directory "$PRFBA" \
    -E RUNS="$RUNS" -E STAGES="$STAGES" -E THREADS="$THREADS" -E QC_THREADS="$QC_THREADS" \
    -E READ_JOBS="$READ_JOBS" -E KEEP_FREE_GB="$KEEP_FREE_GB" -E WAIT_MIN="$WAIT_MIN" \
    -E MEM_MAX="$MEM_MAX" \
    nice -n 10 bash "$HERE/run_recruit.sh" --inner
echo "launched unit $UNIT; per-run logs: <run>/recruit/stage_<stage>.log"
