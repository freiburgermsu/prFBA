#!/bin/bash
# On poplar: run_local.sh <contigs|proteins> <gid> [gid...]   (one container, one thread of work, no network)
# Four program files are mounted from run/patched, so that a killed program, a full temp folder or a missing name fails the genome instead of leaving blanks (see run/patched/make.sh).
# --cgroup-manager=cgroupfs: podman then does not need the account's systemd user manager.
W=${RASTTK_ROOT:?}; P=$W/run/patched; D=/kb/deployment; K=${RASTTK_SCRATCH:?}/rasttk_kmer; MODE=$1; shift
case $MODE in contigs) WF=workflow_full.json;; proteins) WF=workflow_proteins.json;; *) exit 2;; esac
[ -d $K/V2Data ] && FAST="-v $K/V2Data:/data/kmer/V2Data:ro -v $K/Release70/Merged:/data/kmer/Release70/Merged:ro"
T=$(mktemp -d $RASTTK_SCRATCH/rasttk_tmp.XXXXXX); mkdir -p $W/out
exec 2>&1
$W/bin/pod --cgroup-manager=cgroupfs run --rm --network none --entrypoint /bin/bash -e MODE=$MODE -e OMP_NUM_THREADS=1 -e PERL_HASH_SEED=0 -e PERL_PERTURB_KEYS=0 \
  -v $W/data/x/kmer:/data/kmer:ro $FAST -v $W/cfg:/run_cfg:ro -v $W/cfg/GenomeAnnotationImpl.patched.pm:/kb/deployment/lib/Bio/KBase/GenomeAnnotation/GenomeAnnotationImpl.pm:ro -v $W/in:/in:ro -v $W/out:/out -v $T:/kb/module/work/tmp \
  -v $P/kmer_search.pl:$D/plbin/kmer_search.pl:ro -v $P/km_pick_best_hit_in_peg.pl:$D/plbin/km_pick_best_hit_in_peg.pl:ro -v $P/GenomeTypeObject.pm:$D/lib/GenomeTypeObject.pm:ro -v $P/Kmers.pm:$D/lib/Kmers.pm:ro \
  docker.io/kbase/rast_base:1.9.1 /run_cfg/in_container.sh /run_cfg/$WF "$@" | grep -v -iE 'subuid|single mapping'
rm -rf $T
