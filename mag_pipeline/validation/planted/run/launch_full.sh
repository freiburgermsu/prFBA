#!/usr/bin/env bash
# Launch one stage of the planted benchmark as a transient systemd user unit (the orchestrator
# runs this; the stages must run in order: step1 chimeras search gunc evidence score, then
# scope, fidelity and checkm2 (after score; fidelity-genomes, which fidelity runs first, can go
# any time after search: BV-BRC fetches); the panel arm (panel_gate.sh: panel panel-search
# panel-gunc panel-refs panel-evidence panel-score, or panel-all) and gate (after panel-gunc,
# for its GUNC clause) are independent of them; beside needs panel-score and the real-chimera
# score stage).
#
#   run/launch_full.sh <stage>          e.g. run/launch_full.sh search
#   journalctl --user -u planted-<stage>-<stamp> -f      (follow)
#
# A transient unit does not inherit this shell's environment: the overrides below are passed
# with --setenv when they are set here (PLANTED_DRY_RUN=1 prints the command instead).
# Memory ceilings per stage (MemoryMax) are at least 2x the estimated peaks in README.md.
set -euo pipefail
HERE=/home/freiburger/Documents/prFBA/mag_pipeline/validation/planted/run
stage=${1:?stage: step1 chimeras search gunc evidence score scope fidelity-genomes fidelity checkm2 all panel panel-search panel-gunc panel-refs panel-evidence panel-score panel-all gate beside}
case "$stage" in
  step1) mem=30G ;; chimeras) mem=6G ;; search) mem=36G ;; gunc) mem=20G ;;
  evidence) mem=24G ;; score) mem=8G ;; scope) mem=24G ;; fidelity) mem=24G ;;
  fidelity-genomes) mem=4G ;;
  checkm2) mem=30G ;; all) mem=36G ;; panel) mem=8G ;; gate) mem=40G ;;
  panel-search) mem=30G ;; panel-gunc) mem=32G ;; panel-refs) mem=4G ;;
  panel-evidence) mem=32G ;; panel-score) mem=16G ;; panel-all) mem=32G ;; beside) mem=8G ;;
  *) echo "unknown stage $stage" >&2; exit 2 ;;
esac
script=full_run.sh
case "$stage" in panel|panel-*|gate|beside) script=panel_gate.sh ;; esac
unit="planted-${stage}-$(date +%Y%m%d-%H%M%S)"
envs=(--setenv=PLANTED_THREADS="${PLANTED_THREADS:-16}"
      --setenv=PLANTED_WORK="${PLANTED_WORK:-/home/freiburger/Documents/prFBA/mag_pipeline/validation/planted/work}")
for name in PLANTED_SAMPLES FIDELITY_SAMPLE SCOPE_SAMPLES CHECKM2_PER_CELL PANEL_SOURCES \
            GATE_MAX_MAGS PANEL_COMPLETENESS PANEL_DOSES PANEL_GUNC_MODE PANEL_GUNC_CHECK \
            PANEL_GUNC_BATCH PANEL_JOBS BESIDE_OUT NEED_FREE_WAIT_MIN NEED_FREE_POLL_S; do
  if [ -n "${!name+x}" ]; then envs+=("--setenv=${name}=${!name}"); fi
done
cmd=(systemd-run --user --unit "$unit" --collect
     -p LimitNOFILE=1048576 -p MemoryMax="$mem"
     "${envs[@]}"
     --working-directory=/home/freiburger/Documents/prFBA
     /usr/bin/nice -n 10 "$HERE/$script" "$stage")
if [ -n "${PLANTED_DRY_RUN:-}" ]; then
  printf '%q ' "${cmd[@]}"; echo
  exit 0
fi
"${cmd[@]}"
echo "launched $unit (journalctl --user -u $unit -f)"
