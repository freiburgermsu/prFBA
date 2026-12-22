#!/usr/bin/env bash
# R2_C_D2 re-assembly, stage 2 (PREDECLARE.md section 8): binner inputs for the MEGAHIT contigs, laid out like a
# re-binning sample (multi/R2_C_D2_reasm/, pool "M") so run_binner.sh and the scoring scripts apply unchanged.
#   sets/M.fa           MEGAHIT contigs >= 1 kb, header = first token
#   novelty/m_vs_spades.paf  minimap2 2.28 -x asm10 -c against every SPAdes scaffold of the sample
#   bowtie2 (rollout command: default --sensitive, -F 0x04, sorted) of the 12 site libraries; jgi d1000 per library;
#   mb/M.depth.txt (btlib merge-depth), mx/M/abund_<lib>.txt (btlib abund), cc/M.split.fa + cc/M.cov.tsv
#   (cut_up_fasta -c 10000 -o 0 --merge_last; concoct_coverage_table), as the rollout's depth task
#   pool/pool_map.tsv.gz: primary placement of each mapped step-6 pool read (bowtie2 of reasm/R2_C_D2/pool_{1,2})
# BAMs are deleted once depth and coverage are written. All CPU (bowtie2 stays on CPU for binning depth).
# usage: reasm_stage2.sh THREADS_PER_LIB PARALLEL_LIBS
set -euo pipefail
TH=$1; PAR=$2
S=R2_C_D2
R=/mnt/hot/prfba_taxfold_runs/explore_ab/reasm/$S
W=/mnt/hot/prfba_taxfold_runs/explore_ab/multi/${S}_reasm
E=$HOME/Documents/salterns_rollout_local/envs
ROLL=$HOME/Documents/salterns_rollout_local/rollout
PY=$HOME/Documents/py_venv/bin/python
LIB=$ROLL/scripts/btlib.py
MM2=$HOME/Documents/EmilyKin/meta/mag_gene_ab/tools/minimap2-2.28_x64-linux/minimap2
export PATH=$E/bt_map/bin:$PATH
mkdir -p $W/{sets,mb,mx/M,cc,c2b,das,logs,bam,depth,idx,novelty,pool}
log(){ echo "$(date '+%F %T %Z') $*"; }

log "contigs"
awk '/^>/{print $1; next}{print}' $R/megahit/${S}_reasm.contigs.fa > $W/sets/M.fa
grep '^>' $W/sets/M.fa | cut -c2- > $W/sets/M.ids
log "novelty map"
[ -s $W/novelty/m_vs_spades.paf ] || $MM2 -x asm10 -c -t $TH $ROLL/$S/asm/spades/scaffolds.fasta $W/sets/M.fa \
  > $W/novelty/m_vs_spades.paf 2> $W/logs/minimap2.log
log "index"
[ -s $W/idx/M.1.bt2 ] || bowtie2-build --threads $TH --seed 1 $W/sets/M.fa $W/idx/M > $W/logs/bt2build.log 2>&1

LIBS=$(for l in $(cat $ROLL/$S/depth/abund_list.txt); do basename $l .txt | sed 's/^abund_//'; done)
maplib(){
  local lb=$1
  [ -s $W/depth/$lb.d1000.txt ] && return 0
  bowtie2 -x $W/idx/M -1 $ROLL/reads/$lb/map_1.fq.gz -2 $ROLL/reads/$lb/map_2.fq.gz --threads $TH 2> $W/bam/$lb.bowtie2.log \
    | samtools view -F 0x04 -u - | samtools sort -@ 1 -m 2G -T $W/bam/$lb.tmp -o $W/bam/$lb.part.bam -
  mv $W/bam/$lb.part.bam $W/bam/$lb.bam; samtools index $W/bam/$lb.bam
  OMP_NUM_THREADS=1 $E/bt_metabat2/bin/jgi_summarize_bam_contig_depths --outputDepth $W/depth/$lb.d1000.part \
    --minContigLength 1000 --minContigDepth 1 $W/bam/$lb.bam > $W/depth/$lb.d1000.log 2>&1
  mv $W/depth/$lb.d1000.part $W/depth/$lb.d1000.txt
  log "mapped $lb: $(tail -1 $W/bam/$lb.bowtie2.log)"
}
log "map libraries: $(echo $LIBS | wc -w) at $PAR x $TH threads"
n=0
for lb in $LIBS; do
  maplib $lb & n=$((n+1))
  if [ $n -ge $PAR ]; then wait -n; n=$((n-1)); fi
done
wait

log "merge depth, abund, CONCOCT coverage"
$PY -I $LIB merge-depth $W/sets/M.fa $W/mb/M.depth.txt $(for lb in $LIBS; do echo $W/depth/$lb.d1000.txt; done) > $W/logs/merge.log 2>&1
: > $W/mx/M/abund_list.txt
for lb in $LIBS; do $PY -I $LIB abund $W/depth/$lb.d1000.txt $W/mx/M/abund_$lb.txt; echo $W/mx/M/abund_$lb.txt >> $W/mx/M/abund_list.txt; done
( export PATH=$E/bt_concoct/bin:$PATH; cut_up_fasta.py $W/sets/M.fa -c 10000 -o 0 --merge_last -b $W/cc/M.bed > $W/cc/M.split.fa \
  && concoct_coverage_table.py $W/cc/M.bed $(for lb in $LIBS; do echo $W/bam/$lb.bam; done) > $W/cc/M.cov.tsv )

log "pool reads"
if [ ! -s $W/pool/pool_map.tsv.gz ]; then
  bowtie2 -x $W/idx/M -1 $R/pool_1.fq.gz -2 $R/pool_2.fq.gz --threads $((TH*PAR)) 2> $W/pool/bowtie2.log \
    | samtools view -F 0x904 - | cut -f1,3 | sort -u -S 2G -T $W/pool | gzip -1 > $W/pool/pool_map.tsv.gz
fi
log "pool: $(tail -1 $W/pool/bowtie2.log)"
rm -f $W/bam/*.bam $W/bam/*.bai
echo "{\"sample\": \"${S}_reasm\", \"libs\": \"$(echo $LIBS)\", \"contigs\": $(wc -l < $W/sets/M.ids)}" > $W/prep_info.json
log "stage 2 done"
