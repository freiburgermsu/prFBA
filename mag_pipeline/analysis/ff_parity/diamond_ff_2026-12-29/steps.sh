#!/usr/bin/env bash
# DIAMOND FM/FF probe, step 5 (PLAN.md addendum): the arms C1-C3, F1-F2, R1-R5, P1-P2, then the comparisons.
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); P="bash $HERE/probe.sh arm"
E=/home/freiburger/Documents/salterns_rollout_local/envs/checkm2; WFM=/mnt/hot/magp_diamond_ff_2026-12-29; WFF=runs/diamond_ff_2026-12-29
RF=/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_rf
SH_FM="env L3SHIM_BYTES=33554432 LD_PRELOAD=$WFM/l3shim.so"
SH_FF="env L3SHIM_BYTES=16777216 LD_PRELOAD=/home/andrew/$WFF/l3shim.so"
log() { echo "[steps $(date '+%F %T %Z')] $*" | tee -a "$WFM/probe.log"; }
same() { cmp -s "$WFM/arms/$1/out.tsv" "$WFM/arms/$2/out.tsv" && echo byte-equal || echo "DIFFERENT ($(diff "$WFM/arms/$1/out.tsv" "$WFM/arms/$2/out.tsv" | grep -c '^[<>]') lines)"; }
algo() { grep -h -E '^Algorithm|^L3 cache' "$WFM/arms/$1/diamond.log" 2>/dev/null | tr '\n' ' '; }
"$E/bin/python" "$HERE/build_query.py" "$RF/R2_C_H2O.rf_merged/recruit/qc/checkm2/out/protein_files" sorted "$WFM/q/r2ch_sorted.faa" | tee -a "$WFM/probe.log"
"$E/bin/python" "$HERE/build_query.py" "$RF/R2A_C_D2.rf_merged/pool/qc/checkm2/out/protein_files" sorted "$WFM/q/pool_sorted250.faa" 250 | tee -a "$WFM/probe.log"
scp -q "$WFM/q/r2ch_sorted.faa" "$WFM/q/pool_sorted250.faa" "FF:$WFF/q/"
PRE="$SH_FF" $P ff C1_ff_L3_16 gate_sorted --verbose --log
PRE="$SH_FM" $P fm C2_fm_L3_32 gate_sorted --verbose --log
$P ff F1_ff_algo0 gate_sorted --algo 0
$P fm F2_fm_algo0 gate_sorted --algo 0
$P fm C3_fm_algo1 gate_sorted --algo 1
log "C1 (FF, L3 16 MB) vs FM: $(same C1_ff_L3_16 H2_fm_sorted); $(algo C1_ff_L3_16)"
log "C2 (FM, L3 32 MB) vs FF: $(same C2_fm_L3_32 H2_ff_sorted); $(algo C2_fm_L3_32)"
log "F1 (FF, --algo 0) vs FM: $(same F1_ff_algo0 H2_fm_sorted)"
log "F2 (FM, --algo 0) vs FM: $(same F2_fm_algo0 H2_fm_sorted)"
log "C3 (FM, --algo 1) vs FF: $(same C3_fm_algo1 H2_ff_sorted)"
$P fm R1_fm r2ch_sorted --verbose --log
$P ff R2_ff r2ch_sorted --verbose --log
PRE="$SH_FF" $P ff R3_ff_L3_16 r2ch_sorted --verbose --log
$P fm R4_fm_algo0 r2ch_sorted --algo 0
$P ff R5_ff_algo0 r2ch_sorted --algo 0
log "R1 FM: $(algo R1_fm); R2 FF: $(algo R2_ff); R1 vs R2: $(same R1_fm R2_ff)"
log "R3 (FF, L3 16 MB) vs R1: $(same R3_ff_L3_16 R1_fm); $(algo R3_ff_L3_16)"
log "R4 vs R5 (--algo 0 both): $(same R4_fm_algo0 R5_ff_algo0); R4 vs R1: $(same R4_fm_algo0 R1_fm)"
$P fm P1_fm pool_sorted250 --verbose --log
$P ff P2_ff pool_sorted250 --verbose --log
log "P1 FM: $(algo P1_fm); P2 FF: $(algo P2_ff); P1 vs P2: $(same P1_fm P2_ff)"
log "steps done"
