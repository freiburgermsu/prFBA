"""Gate 1 (copy of rebin_multi/scripts/das_validate.py, root changed): DAS Tool on the production sets at 0.5 must equal production's DAS Tool contig2bin exactly.
usage: das_validate_fresh.py S   -> prints the verdict and writes multi/S/eval/das_validation.json; exit 1 on a mismatch."""
import json, os, sys
import pandas as pd
S = sys.argv[1]
P = f"/home/freiburger/magp_refine_first/multi/{S}"
info = json.load(open(f"{P}/prep_info.json"))
ours = pd.read_csv(f"{P}/das/B_D5/{S}_DASTool_contig2bin.tsv", sep="\t", header=None, names=["c", "b"])
prod = pd.read_csv(info["das_c2b_prod"], sep="\t", header=None, names=["c", "b"])
a, b = set(map(tuple, ours.values)), set(map(tuple, prod.values))
res = dict(sample=S, ours_rows=len(a), prod_rows=len(b), only_ours=len(a - b), only_prod=len(b - a),
           ours_bins=int(ours.b.nunique()), prod_bins=int(prod.b.nunique()), identical=a == b,
           prod_file=info["das_c2b_prod"])
os.makedirs(f"{P}/eval", exist_ok=True)
json.dump(res, open(f"{P}/eval/das_validation.json", "w"), indent=1)
print(json.dumps(res))
sys.exit(0 if a == b else 1)
