#!/usr/bin/env bash
# (copy of rebin_multi/scripts/gunc_multi.sh; changed: the root, and the completeness floor is an argument, default 50 as there) GUNC 1.1.1 (rollout env, progenomes 2.1) on every bin of bins/index.tsv with CheckM2 completeness >= 50 that has no
# row in gunc/all.tsv yet. DIAMOND through the sequence cache (GUNC flags unchanged except block size 0.5).
# usage: gunc_fresh.sh S THREADS [MIN_COMPLETENESS]   (0 = every bin of the index)
set -euo pipefail
S=$1; TH=$2; MINC=${3:-50}
D=/home/freiburger/Documents/prFBA-taxfold/mag_pipeline/analysis/rebin_multi/scripts
P=/home/freiburger/magp_refine_first/multi/$S
E=/home/freiburger/Documents/salterns_rollout_local/envs/bt_gunc
DB=/home/freiburger/Documents/salterns_rollout_local/refdata/gunc/gunc_db_progenomes2.1.dmnd
PY=/home/freiburger/Documents/py_venv/bin/python
mkdir -p $P/gunc
B=$P/gunc/batch_$(date +%m%d_%H%M%S)_$$; mkdir -p $B/in $B/out $B/tmp
$PY -I - "$P" "$B" "$MINC" <<'PY'
import os, sys, pandas as pd
P, B, minc = sys.argv[1], sys.argv[2], float(sys.argv[3])
idx = pd.read_csv(f"{P}/bins/index.tsv", sep="\t", dtype={"hash": str})
q = pd.read_csv(f"{P}/checkm2/all.tsv", sep="\t", dtype={"Name": str}).drop_duplicates("Name").set_index("Name")
h = set(x for x in idx.hash.unique() if x in q.index and q.at[x, "Completeness"] >= minc)
unscored = set(idx.hash) - set(q.index)
assert not unscored, f"{len(unscored)} bins without CheckM2 (run cm2_multi.sh first)"
done = set(pd.read_csv(f"{P}/gunc/all.tsv", sep="\t", dtype={"genome": str})["genome"]) if os.path.exists(f"{P}/gunc/all.tsv") else set()
for x in sorted(h - done):
    os.symlink(f"{P}/bins/fa/{x}.fa", f"{B}/in/{x}.fa")
print(len(h - done), "bins to GUNC")
PY
[ "$(ls $B/in | wc -l)" -gt 0 ] || { echo "$(date '+%F %T') $S GUNC: nothing to score"; rm -rf $B; exit 0; }
export TMPDIR=/home/freiburger/magp_refine_first/t_gunc_$$; mkdir -p $TMPDIR
export PATH=$D/shim:$E/bin:$PATH DMND_REAL=$E/bin/diamond DMND_CACHE_DIR=$P/gunc DMND_BLOCK=0.5
t0=$(date +%s)
gunc run --input_dir $B/in --file_suffix .fa --db_file $DB --threads $TH --out_dir $B/out --temp_dir $B/tmp > $B/gunc.log 2>&1
rm -rf $TMPDIR $B/tmp $B/out/diamond_output $B/out/gene_calls
R=$B/out/GUNC.progenomes_2.1.maxCSS_level.tsv
( flock 9; if [ -s $P/gunc/all.tsv ]; then tail -n +2 $R >> $P/gunc/all.tsv; else cp $R $P/gunc/all.tsv; fi ) 9> $P/gunc/.lock
echo "$(date '+%F %T') $S GUNC scored $(($(wc -l < $R)-1)) bins in $(( $(date +%s)-t0 ))s ($B)"
