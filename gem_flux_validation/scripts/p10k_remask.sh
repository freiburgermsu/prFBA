#!/usr/bin/env bash
# The genus and family masks again, with merged NCBI ids resolved (p10k_select.rank_name): selections, deep searches, plan and
# neighbour lists into data/panel10k_mm; nothing in data/panel10k changes. The unmasked arms must come out as before
# (checked by p10k_remask_vote.py, which then votes on function strings).
# Arguments: the new folder and the one whose deep searches are taken over. With GTDB names as well (P10K_GTDB):
#   P10K_GTDB=$PWD/data/panel10k_gtdb/gtdb_names.json bash scripts/p10k_remask.sh data/panel10k_gtdb data/panel10k_mm
set -euo pipefail
G=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd); PY=${P10K_PYTHON:-$HOME/Documents/py_venv/bin/python}; cd "$G"
O=${1:-data/panel10k_mm}; OLD=${2:-data/panel10k}; export P10K_OUT=$G/$O PYTHONUNBUFFERED=1; mkdir -p $O
[ -s $O/selections_16s.json ] || $PY scripts/p10k_select.py
for d in 500 5000; do
  W=$O/deep; S=selections_16s_deep.json; [ $d = 5000 ] && { W=$O/deep5000; S=selections_16s_deep5000.json; }
  [ -s $O/$S ] && continue
  $PY scripts/p10k_deep.py fasta --depth $d
  # only amplicons that were not searched at this depth before; the earlier records are taken over
  $PY - $W $OLD/$(basename $W) <<'PYEOF'
import json, os, sys
w, old = sys.argv[1:]
q = json.load(open(f"{w}/queries.json"))["md5s"]; have = set(json.load(open(f"{old}/queries.json"))["md5s"])
seq = dict(x.split("\n", 1) for x in open(f"{w}/queries.fasta").read().split(">")[1:])
new = [m for m in q if m not in have]
open(f"{w}/new.fasta", "w").write("".join(f">{m}\n{seq[m]}" for m in new)); print(len(q), "amplicons,", len(new), "new")
PYEOF
  mkdir -p $W/raw $W/raw_new
  if [ -s $W/new.fasta ]; then
    $PY ../align_hits.py --fasta $W/new.fasta --outdir $W/raw_new --prefilter-k $d --k2 $d --gpu-cand $d --min-ref-len 200 --workers 40 --force-backend cuda > $W/align.log 2>&1
  fi
  $PY - $W $OLD/$(basename $W) <<'PYEOF'
import json, os, sys
w, old = sys.argv[1:]; f = "asv_top20_alignment_hits.json"
q = set(json.load(open(f"{w}/queries.json"))["md5s"]); a = json.load(open(f"{old}/raw/{f}"))
b = json.load(open(f"{w}/raw_new/{f}")) if os.path.exists(f"{w}/raw_new/{f}") else {}
r = {m: (a.get(m) or b[m]) for m in q}; json.dump(r, open(f"{w}/raw/{f}", "w"))
json.dump({"earlier": json.load(open(f"{old}/raw/method_selection.json")), "new": json.load(open(f"{w}/raw_new/method_selection.json")) if b else None,
           "n_new": len(b)}, open(f"{w}/raw/method_selection.json", "w")); print("records", len(r), "new", len(b))
PYEOF
  $PY scripts/p10k_deep.py select --depth $d
done
[ -s $O/plan.json ] || $PY scripts/p10k_plan.py
[ -s $O/vote/hoods.pkl ] || $PY scripts/p10k_vote.py hoods --sel selections_16s_deep5000.json
echo "$(date '+%F %T %Z') REMASK DONE"
