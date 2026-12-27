#!/bin/bash
# On poplar: pool.sh <pack id file> <containers> <pack dir> <out dir> <temp prefix>. Called by annotate.sh, which holds the lock. Copy of rasttk_local/bin/pool.sh for packs.
# Temp files (about 50 MB per container) live in RAM (/dev/shm): the run would otherwise write about 350 GB to the shared /scratch.
# --cgroup-manager=cgroupfs: podman then does not need the account's systemd user manager (without it no container started on 2026-12-22).
# N single-thread RASTtk containers share one list; finished packs are skipped. touch <out dir>/STOP: every container ends after its current pack.
# Our running threads are counted once a minute; when 5 counts in a row are above LIMIT (160), STOP is set and the log says so.
W=${RASTTK_ROOT:?}; K=${RASTTK_SCRATCH:?}/rasttk_kmer; H=$(dirname $(readlink -f $0)); IDS=$(readlink -f $1); N=$2; IN=$(readlink -f $3); OUT=$(readlink -f $4); NAME=$5; D=/kb/deployment
[ "$N" -ge 1 ] && [ "$N" -le 64 ] && [ -n "$NAME" ] && [ -s "$IDS" ] && [ -d "$IN" ] && [ -d "$OUT" ] || exit 2
mkdir -p $OUT/log $OUT/fail; rm -rf $OUT/claim $OUT/*.tmp; mkdir -p $OUT/claim; touch $OUT/alive; S=$(date +%m%d_%H%M%S); P=""
trap 'touch $OUT/STOP' INT TERM HUP
for w in $(seq $N); do
  ( trap '' INT TERM HUP; L=$OUT/log/$S.w$w.log
    $W/bin/pod --cgroup-manager=cgroupfs run --rm --pull=never --pid=private --name $NAME.$S.w$w --network none --entrypoint /bin/bash -e WID=$w -e PACK_TIMEOUT=$PACK_TIMEOUT -e OMP_NUM_THREADS=1 -e PERL_HASH_SEED=0 -e PERL_PERTURB_KEYS=0 --label rasttk_packs=$OUT \
      -v $W/data/x/kmer:/data/kmer:ro -v $K/V2Data:/data/kmer/V2Data:ro -v $K/Release70/Merged:/data/kmer/Release70/Merged:ro -v $W/cfg:/run_cfg:ro -v $H:/run_bin:ro \
      -v $W/cfg/GenomeAnnotationImpl.patched.pm:$D/lib/Bio/KBase/GenomeAnnotation/GenomeAnnotationImpl.pm:ro -v $H/patched/kmer_search.pl:$D/plbin/kmer_search.pl:ro -v $H/patched/km_pick_best_hit_in_peg.pl:$D/plbin/km_pick_best_hit_in_peg.pl:ro \
      -v $H/patched/GenomeTypeObject.pm:$D/lib/GenomeTypeObject.pm:ro -v $H/patched/Kmers.pm:$D/lib/Kmers.pm:ro -v $IDS:/ids.txt:ro -v $IN:/in:ro -v $OUT:/out --tmpfs /kb/module/work/tmp:rw,size=1g,mode=1777 \
      docker.io/kbase/rast_base:1.9.1 /run_bin/in_worker.sh /run_cfg/workflow_proteins.json /ids.txt > $L 2>&1
    echo "container $w exit $?" >> $L ) 9>&- &
  P="$P $!"
done
( n=0; while sleep 60 > /dev/null 2>&1 && kill -0 $$ 2>/dev/null; do touch $OUT/alive; R=$(ps -u "$(id -u)" -L -o stat= | grep -c '^R'); [ "${R:-0}" -eq 0 ] || [ $R -gt ${LIMIT:-160} ] && n=$((n+1)) || n=0
    [ $n -ge 5 ] && { touch $OUT/STOP; echo "STOP set at $(date '+%I:%M:%S %p %Z'): for 5 minutes more than ${LIMIT:-160} of our threads were running ($R now). Make room, then rm $OUT/STOP and start again with fewer containers"; break; }; done ) 9>&- & M=$!
for p in $P; do while jobs -pr | grep -qx "$p"; do wait $p; done; done; jobs -pr | grep -qx "$M" && kill $M 2>/dev/null; exit 0
