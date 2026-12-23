#!/usr/bin/env bash
# One binner run on a fresh sample (copy of rebin_multi/scripts/run_binner.sh; changed: the root, and the bin table is written to .part and renamed only when the binner returned 0): production flags except the length floor (and a fixed seed).
# usage: run_binner.sh S KIND ARM MINLEN THREADS [SEED]
#   KIND mb (MetaBAT2 2.12.1) | mx (MaxBin2 2.2.7) | cc (CONCOCT 1.1.0); ARM e.g. R, U, F, R05, U05
#   inputs: PILOT/sets/ARM.fa, mb/ARM.depth.txt, mx/ARM/abund_list.txt, cc/ARM.split.fa + cc/ARM.cov.tsv
#   output: PILOT/KIND/out_ARM_MINLEN[_sSEED]/ and PILOT/c2b/KIND MINLEN _ARM[_sSEED].tsv (contig<TAB>bin)
set -uo pipefail
S=$1; KIND=$2; ARM=$3; M=$4; TH=$5; SEED=${6:-1}
P=/home/freiburger/magp_refine_first/multi/$S
ENVS=/home/freiburger/Documents/salterns_rollout_local/envs
PY=/home/freiburger/Documents/py_venv/bin/python
LIB=/home/freiburger/Documents/salterns_rollout_local/rollout/scripts/btlib.py
TAG=${ARM}_${M}; [ "$SEED" != 1 ] && TAG=${TAG}_s$SEED
O=$P/$KIND/out_$TAG; rm -rf $O; mkdir -p $O $P/c2b
C2B=$P/c2b/${KIND}${M}_${ARM}$([ "$SEED" != 1 ] && echo _s$SEED).tsv
FINAL=$C2B; rm -f $FINAL; C2B=$FINAL.part
export OMP_NUM_THREADS=$TH MKL_NUM_THREADS=$TH OPENBLAS_NUM_THREADS=$TH NUMEXPR_NUM_THREADS=$TH
export TMPDIR=/home/freiburger/magp_refine_first/multi/$S/t_$KIND$TAG; mkdir -p $TMPDIR
t0=$(date +%s)
case $KIND in
  mb)
    $ENVS/bt_metabat2/bin/metabat2 --inFile $P/sets/$ARM.fa --abdFile $P/mb/$ARM.depth.txt --outFile $O/bin \
      --numThreads $TH --minContig $M --maxEdges 500 --seed $SEED -l > $O/metabat2.log 2>&1; rc=$?
    # -l writes label lists bin.N (no sequences); prefix bins with the run tag
    for f in $O/bin.[0-9]*; do b=$(basename $f); sed "s/\$/\tmb${M}_${ARM}.$b/" $f; done | awk 'NF==2' > $C2B
    ;;
  mx)
    export PATH=$ENVS/bt_maxbin2/bin:$PATH
    run_MaxBin.pl -contig $P/sets/$ARM.fa -out $O/mb -abund_list $P/mx/$ARM/abund_list.txt -thread $TH \
      -prob_threshold 0.8 -markerset 40 -min_contig_length $M > $O/maxbin2.log 2>&1; rc=$?
    if ls $O/mb.*.fasta > /dev/null 2>&1; then
      $PY -I $LIB c2b-maxbin2 $O $O/c2b.tsv >> $O/maxbin2.log 2>&1
      sed "s/\tmaxbin2\./\tmx${M}_${ARM}./" $O/c2b.tsv > $C2B
      rm -f $O/mb.*.fasta $O/mb.*.out $O/mb.*.seed      # bins are rebuilt from c2b; keep logs, summary, noclass list
    else
      : > $C2B
    fi
    ;;
  cc)
    export PATH=$ENVS/bt_concoct/bin:$PATH
    # OpenBLAS single-threaded inside CONCOCT's OpenMP loop: at >= 70 PCA dims (500 bp floor) OpenBLAS otherwise detects
    # the OpenMP loop and serialises (1,600 warnings; 17 VBGMM iterations in 94 min at 6 threads). The 1 kb / 2.5 kb runs
    # (23-58 dims) never threaded OpenBLAS (no warnings), so this changes no earlier run. stdbuf: iteration lines unbuffered.
    OPENBLAS_NUM_THREADS=1 stdbuf -oL concoct --composition_file $P/cc/$ARM.split.fa -l $M -b $O/ --coverage_file $P/cc/$ARM.cov.tsv -t $TH -k 4 \
      -c 400 -i 500 --total_percentage_pca 90 --seed $SEED > $O/concoct.log 2>&1; rc=$?
    merge_cutup_clustering.py $O/clustering_gt$M.csv > $O/clustering_merged.csv 2>> $O/concoct.log
    tail -n +2 $O/clustering_merged.csv | awk -F, -v t=cc${M}_${ARM} '{print $1"\t"t".cc."$2}' > $C2B
    rm -f $O/original_data_gt$M.csv $O/PCA_transformed_data_gt$M.csv
    ;;
esac
echo "$S $KIND $TAG rc=$rc wall=$(( $(date +%s)-t0 ))s contigs_binned=$(wc -l < $C2B) bins=$(cut -f2 $C2B | sort -u | wc -l)"
rm -rf $TMPDIR
[ "$rc" -eq 0 ] && mv $C2B $FINAL
exit $rc
