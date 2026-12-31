#!/usr/bin/env bash
# Every readout of the finished panel: scores, minimum L2, paired tests, baselines -> data/panel10k_fix/scores_<masks>
# Argument, the masks: mm (default; NCBI names, merged ids resolved) or gtdb (GTDB names as well; P10K_GTDB is then set here)
# of the repository copy that this script lies in; existing scores there are replaced.
# P10K_PYTHON: the interpreter; GF_DOCS: the folder with the pinned clones; WORKERS: processes at once.
set -euo pipefail
G=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd); D=${GF_DOCS:-$HOME/Documents}; cd "$G"; F=data/panel10k_fix; S=${1:-mm}; R=$F/scores_$S; M=$F/models_split_tpl-curated; U=$F/units_strings_tpl-curated_$S.json
[ $S = gtdb ] && export P10K_GTDB=$G/data/panel10k_gtdb/gtdb_names.json
export P10K_OUT=$G/data/panel10k_$S PYTHONPATH=$D/ModelSEEDpy-p10kfix OMP_NUM_THREADS=1; PY="nice -n 5 ${P10K_PYTHON:-$HOME/Documents/py_venv/bin/python} -W ignore"; mkdir -p $R
$PY - $U $M > $R/unusable.txt <<'PYEOF'
import json, sys
for u in json.load(open(sys.argv[1])):
    try: q = json.load(open(f"{sys.argv[2]}/{u}.json"))
    except OSError: continue                      # a missing record must stop the scoring
    if q["status"] != "ok" or str(q["record"]["gapfill"].get("error") or "").startswith("gapfill_exception"): print(u)
PYEOF
echo "units without a sound record: $(wc -l < $R/unusable.txt)"
$PY scripts/p10k_score.py --workers ${WORKERS:-20} --units $U --models $M --res $R --votes $F/vote_strings_$S/arms.json --complete --unusable $(cat $R/unusable.txt)
for x in $F/scores_mm $F/scores; do [ -s $R/l2.jsonl.gz ] || [ ! -s $x/l2.jsonl.gz ] || cp $x/l2.jsonl.gz $R/l2.jsonl.gz; done   # models solved for an earlier masking
$PY scripts/p10k_l2.py run --models $M --out $R/l2.jsonl.gz --workers ${WORKERS:-30}
$PY scripts/p10k_steps.py $R $U $M --l2 $R/l2.jsonl.gz
$PY scripts/p10k_baselines.py $R $U $M $P10K_OUT/plan.json
$PY scripts/p10k_context.py $R $P10K_OUT/plan.json
if [ -s ../merged.dmp ]; then $PY scripts/p10k_unnamed.py $R $P10K_OUT; else echo "no NCBI taxdump (nodes.dmp, names.dmp, merged.dmp) in the repository folder: unnamed.json is not made"; fi
