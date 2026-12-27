"""Mechanism check, part 8: exact small shares, full MiDAS labels of the class (ii) analogues split by answer
change, A. fulgidus 16S identities, grp01034 concentration, unknown-domain genomes kept for MiDAS-Archaea ASVs."""
import json, os
import edlib
import pandas as pd
B2 = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2")
OUT = os.path.join(B2, "verify", "mechanism")
SR = os.path.expanduser("~/Documents/prFBA/region_validation/shared_reference/data")
pe = json.load(open(os.path.join(SR, "panel_eligible.json")))["genomes"]
seqs = json.load(open(os.path.join(SR, "panel_md5_seq.json")))
res = {}


def ident(a, b):
    x, y = seqs[pe[a]["md5"]], seqs[pe[b]["md5"]]
    q, t = (x, y) if len(x) <= len(y) else (y, x)
    return round(1 - edlib.align(q, t, mode="HW", task="distance")["editDistance"] / len(q), 4)


res["afulgidus_16s"] = {f"{a} vs 2234.7": ident(a, "2234.7") for a in ("2250530.17", "1507183.4", "2830916.16", "113653.26", "1872626.12")}
res["afulgidus_16s"]["2234.7 vs Desulfofervidus 1621989.13"] = ident("2234.7", "1621989.13")
res["afulgidus_16s"]["2250530.17 vs Desulfofervidus 1621989.13"] = ident("2250530.17", "1621989.13")
cells = pd.read_parquet(os.path.join(B2, "out", "cells_joined_d100.parquet"))
A = cells[cells.domain == "Archaea"]
g = A[A.group_id == "grp01034"]
d = (g.f1_ecf_pgfam_f - g.f1_ecf_pgfam_w).sum()
dall = (A.f1_ecf_pgfam_f - A.f1_ecf_pgfam_w).sum()
res["grp01034_concentration"] = {"cells_in_group": int(len(g)), "changed": int(g.changed.sum()), "sum_delta_pgfam": round(float(d), 5),
                                 "share_of_archaeal_delta": round(float(d / dall), 4), "contribution": round(float(d / len(A)), 7)}
for dep in ("codif", "emilykin"):
    t = pd.read_csv(os.path.join(OUT, f"deploy_{dep}_annotated.tsv"), sep="\t", dtype=str, keep_default_na=False)
    t["rel_ab"] = t.rel_ab.astype(float)
    tot = t.rel_ab.sum()
    ii = t[(t.domain == "Bacteria") & (t.dropped_domain == "Archaea") & (t.rank1_dropped == "True")]
    ii = ii.assign(kind=ii.apply(lambda r: "answer_changed" if (r.answered_nofilter == "True" and r.answered_after == "True")
                                 else "newly_abstains" if r.answered_nofilter == "True" else
                                 "newly_answers" if r.answered_after == "True" else "abstained_both", axis=1))
    i_ = t[(t.domain == "Archaea") & (t.domain_filter_decision == "filtered") & (t.answered_nofilter == "True") & (t.answered_after == "False")]
    MA = t[t.midas_domain == "Archaea"]
    res[dep] = {"rel_ab_total": round(float(tot), 6),
                "class_i_analogue": {"asvs": int(len(i_)), "rel_ab": round(float(i_.rel_ab.sum()), 6), "share": float(i_.rel_ab.sum() / tot), "asv_ids": list(i_.asv)},
                "class_ii_analogue_midas_domain": ii.midas_domain.replace("", "none").value_counts().to_dict(),
                "class_ii_analogue_by_kind": {k: {"asvs": int(len(x)), "rel_ab": round(float(x.rel_ab.sum()), 6), "share": float(x.rel_ab.sum() / tot)}
                                              for k, x in ii.groupby("kind")},
                "class_ii_analogue_total": {"asvs": int(len(ii)), "share": float(ii.rel_ab.sum() / tot)},
                "midas_archaea_selected_unknown_domain_after": int(MA.sel_domains_after.str.contains("unknown").sum()),
                "midas_archaea_selected_unknown_domain_nofilter": int(MA.sel_domains_role_nofilter.str.contains("unknown").sum()),
                "midas_archaea_share": float(MA.rel_ab.sum() / tot)}
json.dump(res, open(os.path.join(OUT, "fixes_m8.json"), "w"), indent=1)
print(json.dumps(res, indent=1))
