#!/usr/bin/env bash
# L0.5 depth for one library: (1) BBDuk keeps the read pairs that share a 21-mer with a 500-999 bp scaffold
# (bbdukOld.sh: the streaming BBDukS of BBTools 39.81 aborts on these paired files with a PairStreamer list-size assertion)
# (rskip=2: every other reference 21-mer stored, so any exact 22-mer still hits; bowtie2 --sensitive needs an exact 22-mer seed, so no pair that bowtie2 could place on a short scaffold is lost;
# mate rescue is kept because pairs travel together); (2) bowtie2 2.5.5 (rollout command, default --sensitive
# end-to-end) to the >= 500 bp scaffold set; (3) jgi_summarize (rollout flags, --minContigLength 500) and CONCOCT's
# coverage table over the short scaffolds; BAM and filtered reads deleted. MODE=full skips the filter (concordance).
# usage: map_lib.sh S LIB THREADS [full]
set -euo pipefail
S=$1; LIB=$2; TH=$3; MODE=${4:-filt}
P=/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/$S/map
E=/home/freiburger/Documents/salterns_rollout_local/envs
READS=/home/freiburger/Documents/salterns_rollout_local/rollout/reads/$LIB
export PATH=$E/bt_map/bin:$PATH
T=$P/tmp_${LIB}_$MODE; rm -rf $T; mkdir -p $T $P/depth_$MODE
t0=$(date +%s)
if [ "$MODE" = full ]; then
  R1=$READS/map_1.fq.gz; R2=$READS/map_2.fq.gz
else
  $E/bbtools/bin/bbdukOld.sh -Xmx8g prealloc=t t=$TH in=$READS/map_1.fq.gz in2=$READS/map_2.fq.gz ref=$P/short.fa k=21 rskip=2 hdist=0 \
    rcomp=t outm=$T/f_1.fq.gz outm2=$T/f_2.fq.gz stats=$T/bbduk.stats ow=t > $P/depth_$MODE/$LIB.bbduk.log 2>&1
  R1=$T/f_1.fq.gz; R2=$T/f_2.fq.gz
fi
t1=$(date +%s)
bowtie2 -x $P/idx/ge500 -1 $R1 -2 $R2 --threads $TH 2> $P/depth_$MODE/$LIB.bowtie2.log \
  | samtools view -F 0x04 -u - | samtools sort -@ 1 -m 2G -T $T/sort -o $T/$LIB.bam -
samtools index $T/$LIB.bam
t2=$(date +%s)
$E/bt_metabat2/bin/jgi_summarize_bam_contig_depths --outputDepth $P/depth_$MODE/$LIB.d500.txt --minContigLength 500 \
  --minContigDepth 1 $T/$LIB.bam > $P/depth_$MODE/$LIB.jgi.log 2>&1
$E/bt_concoct/bin/python $E/bt_concoct/bin/concoct_coverage_table.py $P/short.bed $T/$LIB.bam > $P/depth_$MODE/$LIB.cc_short.tsv
rm -rf $T
echo "$S $LIB $MODE filter=$((t1-t0))s map=$((t2-t1))s total=$(( $(date +%s)-t0 ))s"
