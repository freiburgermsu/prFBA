#!/usr/bin/env bash
# Panel arm of the planted benchmark and the QC-gate check (mag_pipeline DESIGN.md section 6).
# Written for the orchestrator, NOT launched by its author: launch the stages with
# run/launch_full.sh (systemd user units, nice, LimitNOFILE, MemoryMax).
#
#   run/panel_gate.sh panel            panel-arm MAGs (panel_arm make; kept when current)
#   run/panel_gate.sh panel-search     skani step 1 of every panel MAG (dose 0 included) and of
#                                      the intact sources and donors, <= 50 queries per call
#                                      (run_planted.MAX_SEARCH_QUERIES; 1,072 queries in
#                                      the full run = 22 calls)
#   run/panel_gate.sh panel-gunc       GUNC per panel MAG (pooled per source with a direct
#                                      check; PANEL_GUNC_MODE=direct runs gunc on the MAGs)
#   run/panel_gate.sh panel-refs       reference DNA of every unit's panel (BV-BRC, network)
#   run/panel_gate.sh panel-evidence   panels, minimap2, evidence rows (4 regimes)
#   run/panel_gate.sh panel-score      clean-truth scores + panel_summary.json
#   run/panel_gate.sh panel-all        the six stages above in order
#   run/panel_gate.sh gate             QC gate: stage before/after (always re-keyed), CheckM2,
#                                      qc.gate (GUNC clause from panel-gunc when present)
#   run/panel_gate.sh beside           the deciding real-chimera score (scope sample) again,
#                                      with the panel summary beside the criterion, into
#                                      $PANEL/run/beside (BESIDE_OUT overrides)
#
# Every stage is resumable: panel_arm make keeps a panel with the same settings and FASTA
# sha256; step-1 records, GUNC outputs, evidence units and PAF caches are keyed (README,
# "Panel arm"); gate_check restages when its key (panel.json sha256, selection, max_mags,
# FASTA sha256) changes and reuses CheckM2 only for the same key.
# Overrides (forwarded by launch_full.sh): PLANTED_WORK, PLANTED_THREADS, PANEL_SOURCES,
# PANEL_COMPLETENESS, PANEL_DOSES, PANEL_GUNC_MODE, PANEL_GUNC_CHECK, PANEL_GUNC_BATCH,
# PANEL_JOBS, GATE_MAX_MAGS, PLANTED_SAMPLES, BESIDE_OUT.
# Memory: need_free stops before a heavy step (exit 3) when less than its threshold is
# available. With NEED_FREE_WAIT_MIN set (postmerge_chain.sh sets it to its WAIT_MIN) it first
# polls, every NEED_FREE_POLL_S seconds (default 60), for up to that many minutes.
set -euo pipefail
cd "${PLANTED_ROOT:-/home/freiburger/Documents/prFBA}"
PY=/home/freiburger/Documents/py_venv/bin/python
M=mag_pipeline.validation.planted
W=${PLANTED_WORK:-/home/freiburger/Documents/prFBA/mag_pipeline/validation/planted/work}
T=${PLANTED_THREADS:-16}
PANEL="$W/panel"
N_SOURCES=${PANEL_SOURCES:-24}                 # x 3 completeness x (1 + 3 classes x 4 doses):
                                               # 936 MAGs, >= 69 planted contigs per class x
                                               # dose x completeness (README, "Full run")
COMPLETENESS=${PANEL_COMPLETENESS:-"0.5 0.6 0.7"}
DOSES=${PANEL_DOSES:-"0.05 0.10 0.20 0.30"}
GUNC_MODE=${PANEL_GUNC_MODE:-pooled}           # pooled (per-source pools) | direct (the MAGs)
GUNC_CHECK=${PANEL_GUNC_CHECK:-12}             # pooled: MAGs also run directly in the GUNC call
GUNC_BATCH=${PANEL_GUNC_BATCH:-240}            # direct: MAGs per GUNC call
JOBS=${PANEL_JOBS:-4}                          # evidence: alignment groups at a time
ET=$(( T / JOBS > 0 ? T / JOBS : 1 ))           # minimap2 threads per group
MAX_GATE=${GATE_MAX_MAGS:-240}                 # planted MAGs given CheckM2 before/after
SAMPLES=${PLANTED_SAMPLES:-"R2A_A_D1 R2A_A_D2 R2A_B_D2 R2A_B_H2O R2A_C_D1 R2A_C_D2 R2_A_H2O R2_B_D1 R2_B_H2O R2_C_D1 R2_C_D2 R2_C_H2O R2_restored_C_black"}
log() { echo "[planted $(date '+%F %T %Z')] $*" >&2; }
whole() { case "$1" in ''|*[!0-9]*) return 1 ;; esac; }    # digits only
need_free() {   # FM rule: keep >= 40 GB free; skip heavy steps when < $1 GB is available: exit 3
                # at once or, with NEED_FREE_WAIT_MIN set (postmerge_chain.sh sets it), after
                # polling every NEED_FREE_POLL_S s (default 60) for up to that many minutes
    local avail waited=0 limit="" poll=${NEED_FREE_POLL_S:-60}
    if [ -n "${NEED_FREE_WAIT_MIN:-}" ]; then
        if ! whole "$NEED_FREE_WAIT_MIN" || ! whole "$poll" || [ "$poll" -lt 1 ]; then
            log "NEED_FREE_WAIT_MIN='$NEED_FREE_WAIT_MIN' (minutes) and NEED_FREE_POLL_S='$poll'" \
                "(seconds, >= 1) must be whole numbers: stopping"
            exit 2
        fi
        limit=$((NEED_FREE_WAIT_MIN * 60))
    fi
    while :; do
        avail=$(free -g | awk '/^Mem:/{print $7}')
        if ! whole "$avail"; then
            log "cannot read the available memory ('$avail'): stopping"; exit 3
        fi
        if [ "$avail" -ge "$1" ]; then
            [ "$waited" -eq 0 ] || log "${avail} GB available after ${waited} s: continuing"
            return 0
        fi
        if [ -z "$limit" ] || [ "$waited" -ge "$limit" ]; then
            log "only ${avail} GB available (< $1 GB)${limit:+ after ${waited} s}: stopping"
            exit 3
        fi
        if [ "$waited" -eq 0 ]; then
            log "only ${avail} GB available (< $1 GB): waiting up to ${NEED_FREE_WAIT_MIN} min"
        fi
        sleep "$poll"
        waited=$((waited + poll))
    done
}
stage=${1:?stage: panel panel-search panel-gunc panel-refs panel-evidence panel-score panel-all gate beside}
case "$stage" in
  panel)
    # shellcheck disable=SC2086
    $PY -m $M.panel_arm make --out "$PANEL" --n-sources "$N_SOURCES" \
        --completeness $COMPLETENESS --doses $DOSES ;;
  panel-search)
    need_free 60
    $PY -m $M.panel_run search --panel "$PANEL" --threads "$T" ;;
  panel-gunc)
    need_free 60
    case "$GUNC_MODE" in
      pooled) $PY -m $M.panel_run gunc --panel "$PANEL" --mode pooled --check "$GUNC_CHECK" \
                  --threads "$T" ;;
      direct) $PY -m $M.panel_run gunc --panel "$PANEL" --mode direct \
                  --max-genomes "$GUNC_BATCH" --threads "$T" ;;
      *) echo "PANEL_GUNC_MODE must be pooled or direct" >&2; exit 2 ;;
    esac ;;
  panel-refs)
    $PY -m $M.panel_run refs --panel "$PANEL" --workers 4 ;;
  panel-evidence)
    need_free 50
    $PY -m $M.panel_run evidence --panel "$PANEL" --threads "$ET" --jobs "$JOBS" ;;
  panel-score)
    $PY -m $M.panel_run score --panel "$PANEL" ;;
  panel-all)
    for st in panel panel-search panel-gunc panel-refs panel-evidence panel-score; do
      "$0" "$st"
    done ;;
  gate)
    need_free 60
    $PY -m $M.gate_check stage --panel "$PANEL" --out "$W/gate" --max-mags "$MAX_GATE"
    $PY -m $M.gate_check checkm2 --out "$W/gate" --threads "$T"
    $PY -m $M.gate_check gate --out "$W/gate" ;;
  beside)
    S="$PANEL/run/score/panel_summary.json"
    if [ ! -f "$S" ]; then log "no $S (run panel-score first)"; exit 4; fi
    # shellcheck disable=SC2086
    $PY -m $M.score_planted --work "$W" --samples $SAMPLES --scope sample \
        --out "${BESIDE_OUT:-$PANEL/run/beside}" --panel-summary "$S" ;;
  *) echo "unknown stage $stage" >&2; exit 2 ;;
esac
