#!/usr/bin/env bash
# GUNC 1.1.1 (rollout env, progenomes 2.1) on the MQ+ DAS bins of eval/bins.tsv not yet in gunc/all.tsv.
# usage: gunc_batch.sh S THREADS
set -euo pipefail
S=$1; TH=$2
P=/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/$S
E=/home/freiburger/Documents/salterns_rollout_local/envs/bt_gunc
DB=/home/freiburger/Documents/salterns_rollout_local/refdata/gunc/gunc_db_progenomes2.1.dmnd
mkdir -p $P/gunc
B=$P/gunc/batch_$(date +%m%d_%H%M%S); mkdir -p $B/in $B/out $B/tmp
/home/freiburger/Documents/py_venv/bin/python -I - "$P" "$B" <<'PY'
import os, sys, pandas as pd
P, B = sys.argv[1], sys.argv[2]
b = pd.read_csv(f"{P}/eval/bins.tsv", sep="\t")
h = set(b.loc[b.tier.isin(["MQ", "HQ"]), "hash"].dropna())
done = set(pd.read_csv(f"{P}/gunc/all.tsv", sep="\t")["genome"]) if os.path.exists(f"{P}/gunc/all.tsv") else set()
for x in sorted(h - done):
    os.symlink(f"{P}/bins/fa/{x}.fa", f"{B}/in/{x}.fa")
print(len(h - done), "bins to GUNC")
PY
[ "$(ls $B/in | wc -l)" -gt 0 ] || { echo "nothing to GUNC"; rm -rf $B; exit 0; }
export TMPDIR=/mnt/hot/prfba_taxfold_runs/explore_ab/t_gunc_$$; mkdir -p $TMPDIR
# sequence-level DIAMOND cache (dmnd_cache.py), GUNC flags unchanged except block size 0.5 (FM memory floor)
export PATH=/tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a/scratchpad/explore_ab/pilot/shim:$E/bin:$PATH DMND_REAL=$E/bin/diamond DMND_CACHE_DIR=$P/gunc DMND_BLOCK=0.5
gunc run --input_dir $B/in --file_suffix .fa --db_file $DB --threads $TH --out_dir $B/out --temp_dir $B/tmp > $B/gunc.log 2>&1
rm -rf $TMPDIR $B/tmp $B/out/diamond_output $B/out/gene_calls
R=$B/out/GUNC.progenomes_2.1.maxCSS_level.tsv
if [ -s $P/gunc/all.tsv ]; then tail -n +2 $R >> $P/gunc/all.tsv; else cp $R $P/gunc/all.tsv; fi
echo "GUNC scored $(($(wc -l < $R)-1)) bins in $B"
