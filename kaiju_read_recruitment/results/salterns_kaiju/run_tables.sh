#!/bin/bash
# Per-sample kaiju2table (phylum, family, genus, species) + per-taxid read counts for the 39 salterns Kaiju outputs.
# One zcat per sample, fanned out through named pipes to 4 kaiju2table processes and an awk taxid counter (~5 cores,
# nice 10). A sample is done when tables/<s>.ok exists. Status: tables_status.log. Launched by the prFBA Kaiju session
# 2026-12-05.
set -u
T=/scratch1/afreiburger/salterns_kaiju_uniref90
K=/scratch1/afreiburger/tools/kaiju_build/kaiju-1.10.4/bin
TX=/scratch1/afreiburger/kbdl_readsurvey/work_uniref90_build/taxonomy
say() { echo "$(date "+%F %T %Z") $*" >> $T/tables_status.log; }
cd $T; mkdir -p tables tmp
say "start"
for g in out/*.kaiju.out.gz; do
  s=$(basename $g .kaiju.out.gz)
  [ -e tables/$s.ok ] && continue
  d=tmp/$s; rm -rf $d; mkdir -p $d
  for r in phylum family genus species; do
    mkfifo $d/f_$r
    nice -n 10 $K/kaiju2table -t $TX/nodes.dmp -n $TX/names.dmp -r $r -o $d/$r.tsv $d/f_$r 2> $d/$r.err &
  done
  mkfifo $d/f_tc
  nice -n 10 awk -F'\t' '{if($1=="C") c[$3]++; else u++} END{print "0\t" u+0; for(t in c) print t "\t" c[t]}' < $d/f_tc > $d/taxcounts.tsv &
  nice -n 10 zcat $g | tee $d/f_phylum $d/f_family $d/f_genus $d/f_tc > $d/f_species
  wait
  n=$(cut -d' ' -f1 out/$s.done)
  tc=$(awk -F'\t' '{x+=$2} END{print x+0}' $d/taxcounts.tsv)
  ok=1; [ "$n" = "$tc" ] || ok=0
  for r in phylum family genus species; do
    [ -s $d/$r.tsv ] || ok=0
    t=$(awk -F'\t' 'NR>1{x+=$3} END{print x+0}' $d/$r.tsv); [ "$t" = "$n" ] || ok=0
  done
  if [ $ok = 1 ]; then
    for r in phylum family genus species; do awk -F'\t' -v OFS='\t' -v s=$s 'NR>1{$1=s} {print}' $d/$r.tsv > tables/$s.$r.tsv; done
    sort -k2,2nr $d/taxcounts.tsv > tables/$s.taxcounts.tsv
    touch tables/$s.ok; rm -rf $d; say "$s ok: $n reads"
  else
    say "$s CHECK FAILED (done=$n taxcounts=$tc); kept $d"
  fi
done
say "ALL_DONE $(ls tables/*.ok | wc -l) samples"
