#!/usr/bin/env bash
# DIAMOND FM/FF probe, addendum 2: R6-R8 (R2A_C_D2's step-6 query) and E1/E2 (CheckM2 end to end with the L3 pin).
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); P="bash $HERE/probe.sh arm"
E=/home/freiburger/Documents/salterns_rollout_local/envs/checkm2; WFM=/mnt/hot/magp_diamond_ff_2026-12-29; WFF=runs/diamond_ff_2026-12-29
RF=/home/freiburger/Documents/prFBA/mag_pipeline/runs/salterns_rf; PAR=$HERE/../checkm2_sort_2026-12-28
FFH=/home/andrew                                          # FF's home, as seen inside ff_bwrap.sh too
SH_FF="env L3SHIM_BYTES=16777216 LD_PRELOAD=$FFH/$WFF/l3shim.so"
RECIPE="TF_ENABLE_ONEDNN_OPTS=0 ONEDNN_MAX_CPU_ISA=AVX2"
log() { echo "[steps2 $(date '+%F %T %Z')] $*" | tee -a "$WFM/probe.log"; }
same() { cmp -s "$WFM/arms/$1/out.tsv" "$WFM/arms/$2/out.tsv" && echo byte-equal || echo "DIFFERENT ($(diff "$WFM/arms/$1/out.tsv" "$WFM/arms/$2/out.tsv" | grep -c '^[<>]') lines)"; }
algo() { grep -h -E '^Algorithm|^L3 cache|Hash_table_size' "$WFM/arms/$1/diamond.log" 2>/dev/null | sed 's/Building query seed set... //' | tr '\n' ' '; }
"$E/bin/python" "$HERE/build_query.py" "$RF/R2A_C_D2.rf_merged/recruit/qc/checkm2/out/protein_files" sorted "$WFM/q/r2acd2_sorted.faa" | tee -a "$WFM/probe.log"
scp -q "$WFM/q/r2acd2_sorted.faa" "FF:$WFF/q/"
$P fm R6_fm r2acd2_sorted --verbose --log
$P ff R7_ff r2acd2_sorted --verbose --log
PRE="$SH_FF" $P ff R8_ff_L3_16 r2acd2_sorted --verbose --log
log "R6 FM: $(algo R6_fm); R7 FF: $(algo R7_ff); R6 vs R7: $(same R6_fm R7_ff)"
log "R8 (FF, L3 16 MB) vs R6: $(same R8_ff_L3_16 R6_fm); $(algo R8_ff_L3_16)"
# E1/E2: CheckM2 end to end (run_arm.sh: the pipeline's command, 8 threads), gate sample step-6 inputs
IN=$RF/R2_restored_D_shore.rf_merged/recruit/qc/input
ssh FF "mkdir -p $WFF/e2e $WFF/gate_input $WFF/e2e_out" && scp -q "$PAR/run_arm.sh" "$PAR/checkm2_sorted.py" "FF:$WFF/e2e/" && scp -q "$IN"/*.fa "FF:$WFF/gate_input/"
log "E1 on FF: inputs $(ssh FF "cd $WFF/gate_input && cat *.fa | sha256sum" | cut -c1-16) vs FM $(cd "$IN" && cat *.fa | sha256sum | cut -c1-16)"
ssh FF "until [ \$(awk '/MemAvailable/ {print int(\$2/1048576)}' /proc/meminfo) -ge 40 ]; do sleep 30; done
  ~/fm_mirror/ff_bwrap.sh bash $FFH/$WFF/e2e/run_arm.sh E1_ff sorted $FFH/$WFF/gate_input $FFH/$WFF/e2e_out $RECIPE L3SHIM_BYTES=16777216 LD_PRELOAD=$FFH/$WFF/l3shim.so"
mkdir -p "$WFM/e2e/E1_ff"; scp -q "FF:$WFF/e2e_out/E1_ff/arm.txt" "FF:$WFF/e2e_out/E1_ff/checkm2.log" "FF:$WFF/e2e_out/E1_ff/out/quality_report.tsv" "FF:$WFF/e2e_out/E1_ff/out/diamond_output/DIAMOND_RESULTS.tsv" "$WFM/e2e/E1_ff/"
until [ "$(awk '/MemAvailable/ {print int($2/1048576)}' /proc/meminfo)" -ge 40 ]; do sleep 30; done
bash "$PAR/run_arm.sh" E2_fm sorted "$IN" "$WFM/e2e_out" $RECIPE L3SHIM_BYTES=16777216 LD_PRELOAD=$WFM/l3shim.so
mkdir -p "$WFM/e2e/E2_fm"; cp "$WFM/e2e_out/E2_fm/arm.txt" "$WFM/e2e_out/E2_fm/checkm2.log" "$WFM/e2e_out/E2_fm/out/quality_report.tsv" "$WFM/e2e_out/E2_fm/out/diamond_output/DIAMOND_RESULTS.tsv" "$WFM/e2e/E2_fm/"
rows() { tail -n +2 "$1" | sort; }
S1=$PAR/reports/step6_S1.quality_report.tsv.gz
for a in E1_ff E2_fm; do
  r=$(diff <(rows "$WFM/e2e/$a/quality_report.tsv") <(zcat "$S1" | tail -n +2 | sort) > /dev/null && echo "same rows as S1" || echo "rows DIFFER from S1 ($(diff <(rows "$WFM/e2e/$a/quality_report.tsv") <(zcat "$S1" | tail -n +2 | sort) | grep -c '^<') rows)")
  d=$(cmp -s "$WFM/e2e/$a/DIAMOND_RESULTS.tsv" "$WFM/arms/H2_fm_sorted/out.tsv" && echo "DIAMOND byte-equal to H2_fm_sorted" || echo "DIAMOND DIFFERS from H2_fm_sorted")
  log "$a: $r; $d; $(grep -o 'end=.*' "$WFM/e2e/$a/arm.txt")"
done
log "steps2 done"
