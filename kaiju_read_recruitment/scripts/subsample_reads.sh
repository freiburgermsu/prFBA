#!/bin/bash
# Bernoulli-subsample ~N reads from one nanopore FASTQ (seeded, single pass).
# usage: subsample_reads.sh IN.fastq.gz TOTAL_READS N SEED OUT.fastq
set -euo pipefail
IN=$1; TOTAL=$2; N=$3; SEED=$4; OUT=$5
P=$(awk -v n=$N -v t=$TOTAL 'BEGIN{printf "%.8f", n/t}')
zcat "$IN" | awk -v p=$P -v seed=$SEED 'BEGIN{srand(seed)} NR%4==1{keep=(rand()<p)} keep' > "$OUT.tmp"
mv "$OUT.tmp" "$OUT"
echo "kept $(( $(wc -l < "$OUT") / 4 )) reads (p=$P) from $IN"
