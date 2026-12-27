#!/bin/bash
cd ${RASTTK_ROOT:?}/data
U=${KMER_URL:?}   # kmer.tgz, the k-mer data of KBase's RASTtk container
for i in 1 2 3 4 5 6; do nice curl -fL -sS -C - -o kmer.tgz "$U" && break; echo "retry $i $(date)"; sleep 20; done
s=$(stat -c %s kmer.tgz); echo "size $s (expect 28396484873) $(date)"
[ "$s" = 28396484873 ] || exit 1
nice tar -tvzf kmer.tgz > kmer.listing.txt; echo "listing rc=$? $(date)"
