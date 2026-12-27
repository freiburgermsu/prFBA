"""Mechanism check, part 6: the 211 archaeal cells answered with a bacterial genome in both conditions,
tested against the genus hold-out explanation; plus the own-16S check of the two Huberarchaeum harm genomes."""
import gzip, json, os
import edlib
import orjson
import pandas as pd
B2 = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2")
OUT = os.path.join(B2, "verify", "mechanism")
SR = os.path.expanduser("~/Documents/prFBA/region_validation/shared_reference/data")
pe = json.load(open(os.path.join(SR, "panel_eligible.json")))["genomes"]
seqs = json.load(open(os.path.join(SR, "panel_md5_seq.json")))
own = pd.read_csv(os.path.join(OUT, "own16s_nearest_domain.tsv"), sep="\t", dtype={"genome": str})
wb = pd.read_parquet(os.path.join(OUT, "archaeal_wrong_both_cells.parquet"))
wb["src"] = wb.src.astype(str)
S = {}
for f in range(5):
    S.update(orjson.loads(gzip.open(os.path.join(B2, "sel", "d100", f"f{f}.json.gz")).read())["queries"])
o = own.set_index("genome")
CROSS_MAX = float(own[own.why == "control_archaeal_sole_domain_Archaea"].best_Bacteria_id.max())
res = {"genuine_cross_domain_max_full16s (60 archaeal controls, best bacterial identity)": CROSS_MAX}
srcs = sorted(set(wb.src))
g = o.loc[srcs]
g = g.assign(bact_like_whole=g.best_Bacteria_id > g.best_Archaea_id,
             bact_like_infold=g.best_Bacteria_id_infold_refs > g.best_Archaea_id_infold_refs,
             above_cross_max=g.best_Bacteria_id > CROSS_MAX,
             holdout_removed_closer_archaeon=(g.best_Archaea_id - g.best_Archaea_id_infold_refs).round(4))
res["wrong_both"] = {
    "cells": int(len(wb)), "queries": int(wb.md5.nunique()), "src_genomes": len(srcs),
    "decisions": wb.md5.map(lambda m: f"{S[m]['decision']}:{S[m]['domain']}").value_counts().to_dict(),
    "species_archaea_in_top100": wb.md5.map(lambda m: S[m]["species_archaea"]).describe().round(2).to_dict(),
    "regions": wb.region.value_counts().to_dict(),
    "src_16s_nearer_bacterial_whole_panel": int(g.bact_like_whole.sum()),
    "src_16s_nearer_bacterial_infold_refs": int(g.bact_like_infold.sum()),
    "src_16s_best_bacterial_above_genuine_cross_domain_max": int(g.above_cross_max.sum()),
    "src_best_bacterial_identity": g.best_Bacteria_id.describe().round(4).to_dict(),
    "src_best_archaeal_identity_whole_panel": g.best_Archaea_id.describe().round(4).to_dict(),
    "holdout_lowered_best_archaeal_by_gt_0.005": int((g.holdout_removed_closer_archaeon > 0.005).sum()),
    "holdout_lowered_best_archaeal_list": g[g.holdout_removed_closer_archaeon > 0].holdout_removed_closer_archaeon.to_dict(),
    "cells_from_bact_like_src": int(wb.src.isin(g[g.bact_like_whole].index).sum()),
    "cells_from_src_above_cross_max": int(wb.src.isin(g[g.above_cross_max].index).sum()),
    "src_not_bact_like": g[~g.bact_like_whole][["species", "best_Archaea_id", "best_Archaea_species", "best_Bacteria_id", "best_Bacteria_species"]].to_dict("index"),
    "mean_f1_ecf_pgfam_without": round(float(wb.f1_ecf_pgfam_w.mean()), 4),
    "phyla": g.phylum.value_counts().to_dict(),
}
# the same for the controls after the hold-out (in-fold references only)
c = own[own.why == "control_archaeal_sole_domain_Archaea"]
res["archaeal_controls_infold"] = {"n": int(len(c)),
                                   "best_archaeal_infold": c.best_Archaea_id_infold_refs.describe().round(4).to_dict(),
                                   "best_bacterial_infold": c.best_Bacteria_id_infold_refs.describe().round(4).to_dict(),
                                   "nearer_archaeal_infold": int((c.best_Archaea_id_infold_refs > c.best_Bacteria_id_infold_refs).sum())}
# all archaeal-truth cells by decision: how many have any bacterial genome among the in-fold refs closer than 0.80?
cells = pd.read_parquet(os.path.join(B2, "out", "cells_joined_d100.parquet"))
A = cells[cells.domain == "Archaea"]
res["archaeal_cells_by_decision"] = A.md5.map(lambda m: f"{S[m]['decision']}:{S[m]['domain']}").value_counts().to_dict()
res["archaeal_src_genomes_total"] = int(A.src.nunique())
# own-16S check for the Huberarchaeum harm queries' genomes
gs = [x for x in pe if pe[x].get("md5") in seqs]
K = 8
ks = {x: {seqs[pe[x]["md5"]][i:i + K] for i in range(len(seqs[pe[x]["md5"]]) - K + 1)} for x in gs}
for tgt in ("2014372.8", "2013767.3"):
    q = seqs[pe[tgt]["md5"]]
    row = {"species": pe[tgt]["species"], "domain_label": pe[tgt]["domain"]}
    for dom in ("Archaea", "Bacteria"):
        cand = sorted(((len(ks[tgt] & ks[h]), h) for h in gs if h != tgt and pe[h]["domain"] == dom), reverse=True)[:80]
        best = max((1 - edlib.align(*(sorted([q, seqs[pe[h]["md5"]]], key=len)), mode="HW", task="distance")["editDistance"] /
                    min(len(q), len(seqs[pe[h]["md5"]])), h) for _, h in cand)
        row[f"best_{dom}"] = [round(best[0], 4), best[1], pe[best[1]]["species"]]
    res[f"own16s_{tgt}"] = row
json.dump(res, open(os.path.join(OUT, "wrong_both_vs_holdout.json"), "w"), indent=1, default=str)
print(json.dumps(res, indent=1, default=str))
