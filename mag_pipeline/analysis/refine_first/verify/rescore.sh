#!/usr/bin/env bash
# Rescoring for rf_verify: usage rescore.sh <quality|checkm1> [threads]
#   quality   15 random kept bins that are not production MAGs as they stand (seed 0, drawn over all ten samples and arms F0, F1, R1, R2):
#             CheckM2 and GUNC as installed, their own DIAMOND at the default block size, no hit cache
#   checkm1   every genome gained by F0, F1_das or F1_cg: CheckM1 lineage_wf --reduced_tree (independent of both pick rules)
# FASTA files are those rf_verify.py wrote from the assembly. Waits while the 1-minute load is above 70 or under 70 GB is available.
set -euo pipefail
what=$1; T=${2:-8}; V=$HOME/magp_refine_first/verify; E=$HOME/Documents/salterns_rollout_local; PY=$HOME/Documents/py_venv/bin/python
gate() { until [ "$(cut -d. -f1 /proc/loadavg)" -lt 70 ] && [ "$(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo)" -ge 70 ]; do sleep 10; done; }
D=$V/$what; rm -rf "$D"; mkdir -p "$D/in" "$D/tmp"; export TMPDIR=$D/tmp OMP_NUM_THREADS=$T CUDA_VISIBLE_DEVICES=-1 PYTHONDONTWRITEBYTECODE=1
$PY - "$what" <<'PYEOF'
import csv, os, random, sys
V = os.path.expanduser("~/magp_refine_first/verify"); w = sys.argv[1]; r = list(csv.DictReader(open(f"{V}/genomes.tsv"), delimiter="\t"))
if w == "quality":
    p = sorted({(x["sample"], x["hash"]) for x in r if x["arm"] in ("F0", "F1_das", "F1_cg", "R1_das", "R1_cg", "R2_das", "R2_cg")} - {(x["sample"], x["hash"]) for x in r if x["arm"] == "R0"}); p = random.Random(0).sample(p, 15)
else: p = sorted({(x["sample"], x["hash"]) for x in r if x["arm"] in ("F0", "F1_das", "F1_cg") and x["cls"] != "existing"})
for s, h in p: os.symlink(f"{V}/fa/{s}/{h}.fa", f"{V}/{w}/in/{s}__{h}.fa")
print(len(p), "genomes")
PYEOF
gate; date
if [ "$what" = quality ]; then
  PATH=$E/envs/checkm2/bin:$PATH checkm2 predict --input "$D/in" -x fa --output-directory "$D/cm2" --threads "$T" --database_path $E/refdata/checkm2/CheckM2_database/uniref100.KO.1.dmnd > "$D/cm2.log" 2>&1
  gate; date; mkdir -p "$D/gunc"
  PATH=$E/envs/bt_gunc/bin:$PATH gunc run --input_dir "$D/in" --file_suffix .fa --db_file $E/refdata/gunc/gunc_db_progenomes2.1.dmnd --threads "$T" --out_dir "$D/gunc" --temp_dir "$D/tmp" > "$D/gunc.log" 2>&1
else
  export TMPDIR=$(mktemp -d "$HOME/magp_refine_first/t/c1XXXX")
  CHECKM_DATA_PATH=$E/refdata/checkm1 PATH=$E/envs/bt_checkm1/bin:$PATH checkm lineage_wf --reduced_tree -x fa -t "$T" --pplacer_threads 1 --tab_table -f "$D/qa.tsv" --tmpdir "$TMPDIR" "$D/in" "$D/out" > "$D/checkm1.log" 2>&1
  rm -rf "$TMPDIR"
fi
date; echo "DONE $what"
