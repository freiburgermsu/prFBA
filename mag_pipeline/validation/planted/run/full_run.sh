#!/usr/bin/env bash
# Full run of the planted-contaminant benchmark, real-chimera arm (mag_pipeline DESIGN.md
# section 6), all samples with >= 2 HQ bins. Written for the orchestrator, NOT launched by its
# author: launch the stages with run/launch_full.sh (systemd user units, nice, LimitNOFILE).
#
#   run/full_run.sh <stage>     stage: step1 | chimeras | search | gunc | evidence | score |
#                                      scope | fidelity-genomes | fidelity | checkm2 | all
#
# Resuming: the Python steps skip work whose outputs exist and are current (sample_step1.json
# when run_planted.load_sample_step1 accepts it, i.e. derived in the canonical hit order;
# chimera FASTAs whose sha256 matches the manifest; step1/<cid>.json and gunc/<cid>/rescore.json
# made from the same FASTA sha256; evidence keyed by schema + scope + targets + FASTA sha + GUNC
# sha + step-1 selection + hit order + params + sha256 of contig_audit.py and qc.py; PAF caches
# keyed by target set + query sha + minimap2 preset/args, as production's; genome features
# already in the cache; a CheckM2 report made for the same staged genomes). Not resumed:
# `score` and the comparison of `scope` rewrite their outputs (minutes), and `fidelity` redoes
# its mini runs (for R2_A_H2O 8 chimeras x 2 scopes) on every run.
# `search` writes the step-1 records after each skani call (<= 50 chimeras, so
# skani never builds its ~36 GB full index), so a rerun searches only the remaining chimeras.
# `fidelity-genomes` puts in place the genome features (mag_pipeline/cache/genomes; BV-BRC, 3
# attempts) that the fidelity mini runs build their MAGs from, and exits 2 naming any genome
# still without them (score_planted --fidelity-genomes); `fidelity` runs it again first.
# `fidelity` runs the mini-run comparison (run_planted fidelity, then fidelity-compare) in BOTH
# panel scopes on the same chimeras, then gates on it (score_planted --check-fidelity): the stage
# fails, naming each report and flag, unless every report.json and compare.json exists, covers
# exactly those chimeras and shows equal cells and decisions. `checkm2` stages scope `sample`
# (it decides) under score_sample's chosen point (checkm2_subset refuses a criterion of another
# scope).
# Memory: need_free stops before a heavy step (exit 3) when less than its threshold is
# available. With NEED_FREE_WAIT_MIN set (postmerge_chain.sh sets it to its WAIT_MIN) it first
# polls, every NEED_FREE_POLL_S seconds (default 60), for up to that many minutes; so does
# checkm2_subset's own check (>= 60 GB) just before CheckM2.
# Overrides (forwarded by launch_full.sh): PLANTED_WORK, PLANTED_THREADS, PLANTED_SAMPLES,
# FIDELITY_SAMPLE, SCOPE_SAMPLES, CHECKM2_PER_CELL.
set -euo pipefail
# PLANTED_ROOT: the prFBA tree whose code runs (a frozen copy from mag_pipeline/tools/code_snapshot.sh
# keeps later edits of the live tree out of a long run); outputs still go to $PLANTED_WORK.
cd "${PLANTED_ROOT:-/home/freiburger/Documents/prFBA}"
PY=/home/freiburger/Documents/py_venv/bin/python
M=mag_pipeline.validation.planted
W=${PLANTED_WORK:-/home/freiburger/Documents/prFBA/mag_pipeline/validation/planted/work}
T=${PLANTED_THREADS:-16}
# 13 samples with >= 2 HQ bins (R2A_B_D1 has 1 HQ bin, R2_restored_H2O has 0)
SAMPLES=${PLANTED_SAMPLES:-"R2A_A_D1 R2A_A_D2 R2A_B_D2 R2A_B_H2O R2A_C_D1 R2A_C_D2 R2_A_H2O R2_B_D1 R2_B_H2O R2_C_D1 R2_C_D2 R2_C_H2O R2_restored_C_black"}
PILOT_RUN=/home/freiburger/Documents/prFBA/mag_pipeline/runs/R2A_B_H2O    # read only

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
log() { echo "[planted $(date '+%F %T %Z')] $*" >&2; }
step1_check() { # silent, status 0: run_planted accepts <S>'s sample_step1.json (current, derived in
                # the canonical hit order); else prints the reason on one line, status 1
  $PY - "$W" "$1" <<'EOF3'
import sys
from mag_pipeline.validation.planted import run_planted as RP
try:
    RP.load_sample_step1(sys.argv[1], sys.argv[2])
except (OSError, KeyError, TypeError, ValueError, RuntimeError) as err:
    print(" ".join(f"{type(err).__name__}: {err}".split())[:300])
    sys.exit(1)
EOF3
}
FS=${FIDELITY_SAMPLE:-R2_A_H2O}         # the sample of `fidelity-genomes` and `fidelity`
fidelity_picks() {  # CH=(FS's fidelity chimeras): one per class x dose 0 / > 0 in CRC32 order,
                    # topped up to 5; CH=() when FS has no chimera manifest yet
  local picked
  CH=()
  [ -f "$W/$FS/chimeras.json" ] || return 0
  picked=$($PY - "$W" "$FS" <<'EOF2'
import sys
from mag_pipeline.validation.planted import plib as P
man = P.load_manifest(sys.argv[1], sys.argv[2])
order = sorted(man["chimeras"], key=lambda c: (P.crc32(c), c))
by = {}
for cid in order:                       # one chimera per (class, dose 0 / dose > 0)
    e = man["chimeras"][cid]
    by.setdefault((e["relation"], e["dose_target"] > 0), cid)
pick = [by[k] for k in sorted(by)]
for cid in order:
    if len(pick) >= 5:
        break
    if cid not in pick:
        pick.append(cid)
print("\n".join(pick))
EOF2
)
  [ -z "$picked" ] || mapfile -t CH <<< "$picked"
}

STAGES="step1 chimeras search gunc evidence score scope fidelity-genomes fidelity checkm2 all"
stage=${1:?stage: $STAGES}
case "$stage" in
  step1)      # step 1 of every DAS Tool bin of each sample (skani + translate + select + build);
              # a sample_step1.json run_planted refuses (e.g. derived in the stored hit order) is
              # derived again (sample-step1 reuses the sample's stored search)
    for S in $SAMPLES; do
      if [ -f "$W/$S/sample_step1.json" ]; then
        if why=$(step1_check "$S"); then log "$S: step 1 present and current"; continue; fi
        log "$S: step 1 present but not current ($why): deriving it again"
      fi
      need_free 60
      if [ "$S" = R2A_B_H2O ] && [ -f "$PILOT_RUN/iter0/step1.json" ]; then
        $PY -m $M.run_planted --work "$W" sample-step1 --sample "$S" --from-run "$PILOT_RUN"
      else
        $PY -m $M.run_planted --work "$W" sample-step1 --sample "$S" --threads "$T"
      fi
    done ;;
  chimeras)   # chimera FASTAs, manifest, truth (deterministic; current FASTAs kept)
    $PY -m $M.make_chimeras --work "$W" --samples $SAMPLES ;;
  search)     # skani searches, <= 50 chimeras per call, for chimeras without a current record
    need_free 60
    $PY -m $M.run_planted --work "$W" search --samples $SAMPLES --threads "$T" ;;
  gunc)       # GUNC on each sample's HQ bins once, then per-chimera re-scoring (GUNC env)
    for S in $SAMPLES; do
      need_free 60
      $PY -m $M.run_planted --work "$W" gunc --sample "$S" --threads "$T"
    done ;;
  evidence)   # panels, minimap2 (production flags), evidence rows per chimera. Scope `sample`
              # (production's iteration-0 panel over every MAG of the sample) decides the default
              # rule (DESIGN 6 note, 2026-12-03); scope `chimera` is the cheaper comparison.
    for S in $SAMPLES; do
      need_free 50
      $PY -m $M.run_planted --work "$W" evidence --sample "$S" --scope sample --threads "$T"
      $PY -m $M.run_planted --work "$W" evidence --sample "$S" --scope chimera --threads "$T"
    done ;;
  score)      # deciding score (scope sample), the same without R2A_B_H2O (three audit
              # conditions were set on it), scope chimera, and the per-decision scope comparison
    $PY -m $M.score_planted --work "$W" --samples $SAMPLES --scope sample --out "$W/score_sample"
    WO=$(for S in $SAMPLES; do [ "$S" = R2A_B_H2O ] || printf '%s ' "$S"; done)
    $PY -m $M.score_planted --work "$W" --samples $WO --scope sample \
        --out "$W/score_sample_wo_R2A_B_H2O"
    $PY -m $M.score_planted --work "$W" --samples $SAMPLES --scope chimera --out "$W/score"
    $PY -m $M.score_planted --work "$W" --samples $SAMPLES --compare-scopes \
        --out "$W/scope_compare" ;;
  scope)      # sample-scope (production iter-0 panel) evidence + decision deltas vs scope chimera
    SS=${SCOPE_SAMPLES:-R2_A_H2O}
    for S in $SS; do
      need_free 50
      $PY -m $M.run_planted --work "$W" evidence --sample "$S" --scope sample --threads "$T"
    done
    $PY -m $M.score_planted --work "$W" --samples $SS --compare-scopes --out "$W/scope_compare" ;;
  fidelity-genomes)  # genome features (cache/genomes; BV-BRC, 3 attempts) that the fidelity mini
                     # runs of FS's picked chimeras build their MAGs from; exit 2 naming any still
                     # missing (report work/<FS>/fidelity_genomes.json); nothing yet without FS's
                     # manifest (`fidelity` runs this again first)
    fidelity_picks
    if [ "${#CH[@]}" -eq 0 ]; then
      if [ -f "$W/$FS/chimeras.json" ]; then
        log "fidelity-genomes: no chimera picked for $FS"; exit 1
      fi
      log "fidelity-genomes: $FS has no chimera manifest yet: nothing to fetch now"
      exit 0
    fi
    $PY -m $M.score_planted --work "$W" --fidelity-genomes --samples "$FS" --chimeras "${CH[@]}" ;;
  fidelity)   # batched evidence vs audit_iteration on mini runs (one chimera per class x dose
              # 0 / > 0 of a 2nd sample, at least 5) in both scopes (sample decides), then the
              # gate: the stage fails unless every report.json and compare.json exists, covers
              # exactly these chimeras and shows equal cells and decisions (DESIGN 6)
    fidelity_picks
    if [ "${#CH[@]}" -eq 0 ]; then log "fidelity: no chimera picked for $FS"; exit 1; fi
    $PY -m $M.score_planted --work "$W" --fidelity-genomes --samples "$FS" --chimeras "${CH[@]}"
    for SC in chimera sample; do
      $PY -m $M.run_planted --work "$W" fidelity --sample "$FS" --chimeras "${CH[@]}" \
          --scope "$SC" --threads 8
      $PY -m $M.run_planted --work "$W" fidelity-compare --sample "$FS" --chimeras "${CH[@]}" \
          --scope "$SC"
    done
    $PY -m $M.score_planted --work "$W" --check-fidelity --samples "$FS" --chimeras "${CH[@]}" ;;
  checkm2)    # CheckM2 before/after removal on a CRC32 subset of chimeras (after `score`), in
              # scope sample, which decides: its evidence replayed under score_sample's chosen
              # point (checkm2_subset refuses a criterion of another scope); stage re-checks its
              # key every time (seconds) and restages when stale; checkm2 waits for >= 60 GB
              # as need_free does
    need_free 60
    O="$W/checkm2_subset"
    $PY -m $M.checkm2_subset stage --work "$W" --samples $SAMPLES --scope sample \
        --out "$O" --per-cell "${CHECKM2_PER_CELL:-3}" --criterion "$W/score_sample/criterion.json"
    $PY -m $M.checkm2_subset checkm2 --out "$O" --threads "$T"
    $PY -m $M.checkm2_subset report --out "$O" ;;
  all)
    for st in step1 chimeras search gunc evidence score; do "$0" "$st"; done ;;
  *) echo "unknown stage $stage" >&2; exit 2 ;;
esac
