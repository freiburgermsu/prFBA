#!/usr/bin/env python
"""Final counts for the 39 samples under the keep rule of 2026-12-24 (CheckM2 >= 50 / < 10, GUNC at block size 2.0, CheckM1 completeness >= 30), on
production's side too. Reruns rf39_summary.py table into a scratch folder to get the genome table with species, then removes what the rule removes.
usage: rf39_final.py      needs ../results/all39_keep.tsv -> ../results/all39_final.tsv, all39_final.json"""
import glob, json, os, runpy, sys, tempfile
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(os.path.dirname(HERE), "results"); RUNS = os.path.expanduser("~/Documents/prFBA/mag_pipeline/runs/salterns_all")
tmp = tempfile.mkdtemp(dir=os.path.expanduser("~/magp_refine_first/t")); sys.argv = ["rf39_summary.py", "table", "--out", tmp]
G = runpy.run_path(f"{HERE}/rf39_summary.py", run_name="__main__")["G"]
K = pd.read_csv(f"{RES}/all39_keep.tsv", sep="\t"); drop = set(K["sample"][~K.keep] + "__" + K.hash[~K.keep])
b = pd.concat([pd.read_csv(f, sep="\t").assign(sample=f.split("/")[-3].split(".")[0]) for f in glob.glob(f"{RUNS}/*.combined_031/final/refine_summary.tsv")]); b = b[(b.keep_final == 1)]; low = b[b.checkm1_completeness_final < 30]
R, F = G[G.arm == "R0"], G[G.arm == "F1_das"]; assert len(R) == 1054 and len(b) == 1054
lowbin = set(zip(low["sample"], low.mag.str.split("__").str[-1])); r0 = R[[(s, str(x).split("__")[-1]) not in lowbin for s, x in zip(R["sample"], R.bin)]]; assert len(R) - len(r0) == len(low), (len(r0), lowbin)
f = F[~F.name.isin(drop) & ~F.name.isin(set(R.name) - set(r0.name))]; add = f[f.cls != "existing"]; assert len(add) == int(K.keep.sum())
row = lambda n, a, c, d: dict(scope=n, production=len(a), added=len(d), total=len(c), hq_production=int(a.hq.sum()), hq_added=int(d.hq.sum()), species_production=a.species_across.nunique(), species_total=c.species_across.nunique(), new_species=len(set(d.species_across) - set(a.species_across)), mbp_production=round(a.bp.sum() / 1e6, 1), mbp_added=round(d.bp.sum() / 1e6, 1), organism_failed_before=int((d.cls == "rescued").sum()))
T = pd.DataFrame([row(s, r0[r0["sample"] == s], f[f["sample"] == s], add[add["sample"] == s]) for s in sorted(R["sample"].unique())] + [row("all 39", r0, f, add)]); T.to_csv(f"{RES}/all39_final.tsv", sep="\t", index=False)
x = T.iloc[-1].to_dict(); x["production_below_floor"] = low[["sample", "mag", "checkm1_completeness_final"]].values.tolist(); x["added_removed"] = K[~K.keep][["sample", "bin", "why_not"]].values.tolist(); json.dump(x, open(f"{RES}/all39_final.json", "w"), indent=1, default=lambda v: v.item() if hasattr(v, "item") else str(v)); print(T.to_string())
