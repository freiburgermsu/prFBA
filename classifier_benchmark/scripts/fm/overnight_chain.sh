#!/bin/bash
# Overnight chain on FM, after the exclusion search (unit clfb-excl-vsearch):
#   1 build_exclusion.py -> inputs/excl_<panel>.npz
#   2 send them to poplar and start the GPU exclude runs there (rdp GPU1; q2nb, sintax GPU0)
#   3 vsearch deep searches (maxaccepts 10 + |E|) for the masked VSEARCH consensus, on FM
set -u
B=/home/freiburger/Documents/prFBA/classifier_benchmark
cd $B
PY=/home/freiburger/Documents/py_venv/bin/python
VS=/home/freiburger/opt/vsearch-2.33.0/vsearch-2.33.0-linux-x86_64/bin/vsearch
log(){ echo "[$(date '+%F %T %Z')] $*"; }
while systemctl --user is-active --quiet clfb-excl-vsearch; do sleep 120; done
grep -q "rc=0" logs/excl_vsearch.log || { log "exclusion search did not end with rc=0; stop"; exit 1; }
log "exclusion search done: $(wc -l < excl/cand_R2048.tsv) rows"

if [ ! -s inputs/excl_random.npz ]; then
  log "build_exclusion"
  $PY scripts/build_exclusion.py --inputs inputs --cand excl/cand_R2048.tsv --out inputs --threads 8 > logs/build_exclusion.log 2>&1 \
    || { log "build_exclusion failed"; exit 1; }
fi
log "exclusion sets built"

P=/scratch1/afreiburger/clfbench
rsync -a inputs/excl_original.npz inputs/excl_kmeans.npz inputs/excl_random.npz poplar:$P/inputs/ \
  && ssh poplar "cd $P; for x in 'rdp 1 30' 'q2nb 0 16' 'sintax 0 16'; do set -- \$x; tmux new -d -s clfb_\$1_exc \"scripts/poplar/run_gpu.sh \$1 \$2 exclude_0.987,exclude_0.995 \$3 >> logs/gpu_\$1_exclude.log 2>&1\"; done; tmux ls | grep clfb" \
  && log "poplar GPU exclude runs started" || log "WARNING: could not start the poplar GPU exclude runs"

W=out_vsearch_work
mkdir -p $W
$PY scripts/vsearch_consensus.py plan --inputs inputs --work $W > logs/vsearch_plan.log 2>&1 || { log "plan failed"; exit 1; }
cat logs/vsearch_plan.log
for f in $(ls $W/bucket_*.fasta | sort -t_ -k3 -n); do
  M=$(basename $f .fasta | cut -d_ -f2)
  [ -s $W/deep_$M.tsv ] && continue
  log "deep search maxaccepts $M: $(grep -c '>' $f) sequences"
  $VS --usearch_global $f --db inputs/refs.fasta --id 0.8 --query_cov 0.8 --strand plus \
      --maxaccepts $M --maxrejects 0 --output_no_hits --threads 12 \
      --userout $W/deep_$M.tsv.part --userfields query+target+id > logs/vsearch_deep_$M.log 2>&1 \
    && mv $W/deep_$M.tsv.part $W/deep_$M.tsv || log "deep $M failed"
done
log "chain done"
