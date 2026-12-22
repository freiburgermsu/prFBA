"""Pilot CheckM2 (DIAMOND cache, block 0.5, --resume) vs production CheckM2 on the 42 production DAS bins, matched by
contig-set hash. usage: validate_cm2.py S"""
import hashlib, os, sys
import pandas as pd
S = sys.argv[1]
P = f"/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/{S}"
R = os.path.expanduser(f"~/Documents/salterns_rollout_local/rollout/{S}")
c2b = pd.read_csv(f"{R}/dastool/out/{S}_DASTool_contig2bin.tsv", sep="\t", header=None, names=["c", "b"])
hx = {b: hashlib.sha1("\n".join(sorted(g.c)).encode()).hexdigest()[:16] for b, g in c2b.groupby("b")}
k = pd.read_csv(f"{R}/keep/bins.tsv", sep="\t")
k["hash"] = k.bin.map(hx)
q = pd.read_csv(f"{P}/checkm2/all.tsv", sep="\t").drop_duplicates("Name").set_index("Name")
k = k[k.hash.isin(q.index)].copy()
k["pilot_comp"] = k.hash.map(q.Completeness)
k["pilot_cont"] = k.hash.map(q.Contamination)
k["d_comp"] = k.pilot_comp - k.checkm2_completeness
k["d_cont"] = k.pilot_cont - k.checkm2_contamination
def tier(c, x):
    return "HQ" if c >= 90 and x < 5 else ("MQ" if c >= 50 and x < 10 else "LQ")
k["tier_prod"] = [tier(c, x) for c, x in zip(k.checkm2_completeness, k.checkm2_contamination)]
k["tier_pilot"] = [tier(c, x) for c, x in zip(k.pilot_comp, k.pilot_cont)]
print(f"{len(k)} of {len(hx)} production bins scored in the pilot")
print("max |d completeness|", k.d_comp.abs().max(), " max |d contamination|", k.d_cont.abs().max(),
      " exact both", int(((k.d_comp.abs() < 1e-9) & (k.d_cont.abs() < 1e-9)).sum()))
print("tier flips:", int((k.tier_prod != k.tier_pilot).sum()))
print(k.loc[(k.d_comp.abs() > 0) | (k.d_cont.abs() > 0), ["bin", "checkm2_completeness", "pilot_comp",
      "checkm2_contamination", "pilot_cont", "tier_prod", "tier_pilot"]].to_string(index=False))
print("production tiers", k.tier_prod.value_counts().to_dict(), " pilot tiers", k.tier_pilot.value_counts().to_dict())
os.makedirs(f"{P}/eval", exist_ok=True)
k.to_csv(f"{P}/eval/cm2_validation.tsv", sep="\t", index=False)
