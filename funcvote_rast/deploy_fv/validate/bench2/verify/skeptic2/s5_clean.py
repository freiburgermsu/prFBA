"""skeptic2: cleaned own-16S domain test (iterative: drop the two archaeal-16S bacteria and the flagged archaea from each
other's neighbour lists), the cleaned cross-domain ceiling, bacterial-control check, prefilter diff vs verify/mechanism,
and the remaining deployment splits (claims 12, 14)."""
import json, os
import pandas as pd
OUT = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2/verify/skeptic2")
MECH = os.path.join(os.path.dirname(OUT), "mechanism")
recs = {json.loads(l)["genome"]: json.loads(l) for l in open(os.path.join(OUT, "s2_16s_exhaustive.jsonl"))}
R = {}
ARCH16S_BAC = {"3024410.26", "2080303.83"}
flag = set()
for it in range(6):
    new = set()
    for g, r in recs.items():
        if r["domain"] != "Archaea": continue
        A = [x for x in r["top10_Archaea"] if x[1] not in flag]
        B = [x for x in r["top10_Bacteria"] if x[1] not in ARCH16S_BAC]
        a = A[0][0] if A else None; b = B[0][0] if B else None
        if a is None or (b is not None and b > a): new.add(g)
    if new == flag: break
    flag = new
R["clean_flag_iterations"] = it
R["clean_flagged_archaea"] = len(flag)
R["clean_flagged_list"] = sorted(flag)
rows = []
for g, r in recs.items():
    if r["domain"] != "Archaea": continue
    A = [x for x in r["top10_Archaea"] if x[1] not in flag]; B = [x for x in r["top10_Bacteria"] if x[1] not in ARCH16S_BAC]
    rows.append({"genome": g, "cleanA": A[0][0] if A else None, "cleanA_in_top10": bool(A), "cleanB": B[0][0] if B else None, "flag": g in flag})
d = pd.DataFrame(rows).set_index("genome")
ok = d[~d.flag]
R["clean_ceiling_bestB_unflagged_archaea"] = {"n": len(ok), "q99": float(ok.cleanB.quantile(0.99)), "max": float(ok.cleanB.max()),
                                              "top5": ok.cleanB.sort_values().tail(5).to_dict()}
R["1915633.3"] = d.loc["1915633.3"].to_dict()
R["flagged_with_no_clean_archaeon_in_top10"] = int((d.flag & ~d.cleanA_in_top10).sum())
b1 = json.load(open(os.path.join(OUT, "b1_bench.json")))
wb = set(b1["wrong_both"]["src_list"]); cb = b1["wrong_both"]["cells_by_src"]
R["wrong_both_clean_flagged"] = len(wb & flag); R["wrong_both_not_clean_flagged"] = sorted(wb - flag)
R["wrong_both_cells_from_clean_flagged"] = int(sum(cb[g] for g in wb & flag))
R["clean_flagged_not_wrong_both"] = sorted(flag - wb)
# bacterial controls that look archaeal-nearer: is their nearest archaeon a flagged genome?
bc = []
for g, r in recs.items():
    if r["domain"] != "Bacteria" or g in ARCH16S_BAC: continue
    if r["top10_Archaea"][0][0] > r["top10_Bacteria"][0][0]:
        A = [x for x in r["top10_Archaea"] if x[1] not in flag]
        bc.append({"genome": g, "nearestA": r["top10_Archaea"][0], "nearestA_flagged": r["top10_Archaea"][0][1] in flag,
                   "nearest_clean_A": A[0] if A else None, "nearestB": r["top10_Bacteria"][0]})
R["bacterial_controls_arch_nearer"] = bc
# prefilter diff vs the mechanism TSV
m = pd.read_csv(os.path.join(MECH, "own16s_nearest_domain.tsv"), sep="\t", dtype={"genome": str}).set_index("genome")
s3 = pd.read_csv(os.path.join(OUT, "s3_own16s_exhaustive.tsv"), sep="\t", dtype={"genome": str}).set_index("genome")
sh = sorted(set(m.index) & set(s3.index))
diff = {}
for a, b in (("best_Archaea_id", "A_Archaea"), ("best_Bacteria_id", "A_Bacteria"), ("best_Archaea_id_infold_refs", "I_Archaea"), ("best_Bacteria_id_infold_refs", "I_Bacteria")):
    x = (s3.loc[sh, b] - m.loc[sh, a]).round(4)
    diff[a] = {"shared": len(sh), "n_differ": int((x.abs() > 0).sum()), "max_abs": float(x.abs().max()), "examples": x[x.abs() > 0].head(5).to_dict()}
R["prefilter_diff_vs_mechanism"] = diff
# deployment splits
dep = {}
dmap = {int(k): v for k, v in json.load(open(os.path.expanduser("~/prfba_funcvote/deploy_fv/domain_map.json")))["taxids"].items()}
for name in ("codif", "emilykin"):
    t = pd.read_parquet(os.path.join(OUT, f"deploy_{name}_skeptic2.parquet"))
    MA = t[t.midas_dom == "Archaea"]
    hb = MA[MA.sd_none.str.contains("Bacteria")]
    dep[name] = {"midas_archaea_held_bacterial": {"bacterial_only_before": int((hb.sd_none == "Bacteria").sum()), "bacterial_only_share": float(hb[hb.sd_none == "Bacteria"].share.sum()),
                                                  "mixed_before": int((hb.sd_none != "Bacteria").sum()), "mixed_share": float(hb[hb.sd_none != "Bacteria"].share.sum()),
                                                  "mixed_answered_after": int(hb[hb.sd_none != "Bacteria"].ans_sel.sum()),
                                                  "bacterial_only_answered_after": int(hb[hb.sd_none == "Bacteria"].ans_sel.sum())},
                 "archaea_decided_not_midas_archaea": t[(t.domain == "Archaea") & (t.midas_dom != "Archaea")][["asv", "share", "midas", "nb", "na", "ans_none", "ans_sel", "orgs_none", "orgs_sel"]].assign(changed=lambda x: (t.loc[x.index, "gset_none"] != t.loc[x.index, "gset_sel"])).to_dict("records"),
                 "blank_or_eukaryota": t[t.midas_dom.isin(["", "Eukaryota"])].assign(changed=lambda x: x.gset_none != x.gset_sel)[["asv", "share", "midas_dom", "decision", "domain", "changed", "ans_none", "ans_sel"]].to_dict("records")}
R["deploy"] = dep
json.dump(R, open(os.path.join(OUT, "s5_clean.json"), "w"), indent=1, default=str)
print(json.dumps({k: v for k, v in R.items() if k not in ("clean_flagged_list", "deploy")}, indent=1, default=str)[:6000])
for name in dep:
    print(name, dep[name]["midas_archaea_held_bacterial"])
    print(' arch-decided not MiDAS-Archaea:', [(r["asv"][:8], round(r["share"], 7), r["midas"][:30], r["changed"], r["ans_none"], r["ans_sel"]) for r in dep[name]["archaea_decided_not_midas_archaea"]])
    be = pd.DataFrame(dep[name]["blank_or_eukaryota"]); print(' blank/euk:', len(be), 'changed', int(be.changed.sum()) if len(be) else 0, 'share', be.share.sum() if len(be) else 0)
