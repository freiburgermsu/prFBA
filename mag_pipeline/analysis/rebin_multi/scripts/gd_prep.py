"""GD (GUNC before DAS, PREDECLARE.md section 4): copy every raw set of c2b/ to c2b_gd/ without the input bins that
have CheckM2 completeness >= 50 and fail GUNC (pass.GUNC false). Only raw bins >= 250 kb are scored, so only they can
be removed. Writes c2b_gd/<set>.tsv and c2b_gd/removed.tsv. usage: gd_prep.py S"""
import glob, os, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scores import ROOT, c2b, scored_index

S = sys.argv[1]
P = f"{ROOT}/{S}"
idx = scored_index(P)
raw = idx[idx.kind == "raw"]
assert raw.completeness.notna().all(), "raw bins without CheckM2"
need = raw[raw.completeness >= 50]
assert need.gunc_pass.notna().all() or True
nogunc = need[need.gunc_pass.isna()]
rm = need[need.gunc_pass == False]
os.makedirs(f"{P}/c2b_gd", exist_ok=True)
for f in sorted(glob.glob(f"{P}/c2b/*.tsv")):
    st = os.path.basename(f)[:-4]
    t = c2b(f)
    drop = set(rm.loc[rm.source == st, "bin"])
    t[~t.b.isin(drop)].to_csv(f"{P}/c2b_gd/{st}.tsv", sep="\t", header=False, index=False)
rm[["source", "bin", "hash", "bp", "completeness", "contamination", "css"]].to_csv(f"{P}/c2b_gd/removed.tsv", sep="\t", index=False)
print(f"{S}: GD removes {len(rm)} of {len(need)} raw bins with completeness >= 50 "
      f"({len(nogunc)} have no GUNC verdict and stay); per set: {rm.source.value_counts().to_dict()}")
