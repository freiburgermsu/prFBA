#!/bin/bash
# On poplar: pool.sh <contigs|proteins> <ids file> <containers> <in dir> <out dir>
# N single-thread RASTtk containers share one id list. Finished ids are skipped, so running it again resumes. touch <out dir>/STOP to end after the current genomes.
# Four program files are mounted from run/patched, so that a killed program, a full temp folder or a missing name fails the genome instead of leaving blanks (see run/patched/make.sh).
# --cgroup-manager=cgroupfs: podman then does not need the account's systemd user manager.
W=${RASTTK_ROOT:?}; P=$W/run/patched; D=/kb/deployment; K=${RASTTK_SCRATCH:?}/rasttk_kmer; MODE=$1; IDS=$(readlink -f $2); N=$3; IN=$(readlink -f $4); OUT=$5
case $MODE in contigs) WF=workflow_full.json;; proteins) WF=workflow_proteins.json;; *) exit 2;; esac
[ "$N" -ge 1 ] && [ "$N" -le 128 ] || exit 2
mkdir -p $OUT/log; OUT=$(readlink -f $OUT); exec 9>$OUT/pool.lock; flock -n 9 || { echo "a pool already runs on $OUT"; exit 1; }
rm -rf $OUT/claim $OUT/*.tmp; mkdir -p $OUT/claim
for w in $(seq $N); do
  ( T=$(mktemp -d $RASTTK_SCRATCH/rasttk_tmp.XXXXXX)
    $W/bin/pod --cgroup-manager=cgroupfs run --rm --network none --entrypoint /bin/bash -e MODE=$MODE -e WID=$w -e OMP_NUM_THREADS=1 -e PERL_HASH_SEED=0 -e PERL_PERTURB_KEYS=0 --label rasttk_pool=1 \
      -v $W/data/x/kmer:/data/kmer:ro -v $K/V2Data:/data/kmer/V2Data:ro -v $K/Release70/Merged:/data/kmer/Release70/Merged:ro -v $W/cfg:/run_cfg:ro -v $W/bin:/run_bin:ro \
      -v $W/cfg/GenomeAnnotationImpl.patched.pm:/kb/deployment/lib/Bio/KBase/GenomeAnnotation/GenomeAnnotationImpl.pm:ro -v $IDS:/ids.txt:ro -v $IN:/in:ro -v $OUT:/out -v $T:/kb/module/work/tmp \
      -v $P/kmer_search.pl:$D/plbin/kmer_search.pl:ro -v $P/km_pick_best_hit_in_peg.pl:$D/plbin/km_pick_best_hit_in_peg.pl:ro -v $P/GenomeTypeObject.pm:$D/lib/GenomeTypeObject.pm:ro -v $P/Kmers.pm:$D/lib/Kmers.pm:ro \
      docker.io/kbase/rast_base:1.9.1 /run_bin/in_worker.sh /run_cfg/$WF /ids.txt > $OUT/log/w$w.log 2>&1
    echo "container $w exit $?" >> $OUT/log/w$w.log; rm -rf $T ) 9>&- &
done; wait
