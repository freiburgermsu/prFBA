"""skeptic2: benchmark arithmetic for the archaeal mechanism claims, independent of verify/mechanism.
Inputs (read-only): out/cells_joined_d100.parquet, sel/d100/f*.json.gz, panel_eligible.json, fold_plan.json,
validate/out/domain_map.json, and the primary hits JSON of folds 1, 2, 4 (streamed with ijson for named md5s)."""
import gzip, json, os, collections
import ijson, numpy as np, orjson, pandas as pd
B2 = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2")
OUT = os.path.join(B2, "verify", "skeptic2")
SR = os.path.expanduser("~/Documents/prFBA/region_validation/shared_reference/data")
pe = json.load(open(os.path.join(SR, "panel_eligible.json")))["genomes"]
plan = json.load(open(os.path.join(SR, "fold_plan.json")))
dmap = {int(k): v for k, v in json.load(open(os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/out/domain_map.json")))["taxids"].items()}
S = {}
for f in range(5):
    q = orjson.loads(gzip.open(os.path.join(B2, "sel", "d100", f"f{f}.json.gz")).read())["queries"]
    for m, r in q.items():
        r["fold"] = f
    S.update(q)
c = pd.read_parquet(os.path.join(B2, "out", "cells_joined_d100.parquet"))
R = {}
# stage-1 vs parquet flags
c["s_abst_b"] = c.md5.map(lambda m: S[m]["abst_before"]); c["s_abst_a"] = c.md5.map(lambda m: S[m]["abst_after"])
c["s_r1drop"] = c.md5.map(lambda m: S[m]["rank1_dropped"]); c["s_r1dom"] = c.md5.map(lambda m: S[m]["rank1_domain"])
c["dec"] = c.md5.map(lambda m: f"{S[m]['decision']}:{S[m]['domain']}")
c["r1gid"] = c.md5.map(lambda m: S[m]["rank1_gid"])
c["sb"] = c.md5.map(lambda m: S[m]["species_bacteria"]); c["sa"] = c.md5.map(lambda m: S[m]["species_archaea"])
c["bi_b"] = c.md5.map(lambda m: S[m]["bi_before"]); c["bi_a"] = c.md5.map(lambda m: S[m]["bi_after"])
R["flags_equal"] = {"answered_w_eq_not_abst_before": int((c.answered_w == ~c.s_abst_b).sum()), "answered_f_eq_not_abst_after": int((c.answered_f == ~c.s_abst_a).sum()),
                    "rank1_dropped_eq": int((c.rank1_dropped == c.s_r1drop).sum()), "rank1_domain_eq": int((c.rank1_domain == c.s_r1dom).sum()), "cells": len(c)}
A = c[c.domain == "Archaea"].copy()
for arm in ("pgfam", "role", "cvmap"):
    A[f"d_{arm}"] = A[f"f1_ecf_{arm}_f"] - A[f"f1_ecf_{arm}_w"]
anyd = (A[["d_pgfam", "d_role", "d_cvmap"]].abs() > 0).any(axis=1)
fall = (A[["d_pgfam", "d_role", "d_cvmap"]] < 0).any(axis=1)
R["archaea"] = {"cells": len(A), "mean_delta": {a: float(A[f"d_{a}"].mean()) for a in ("pgfam", "role", "cvmap")},
                "changed_flag": int(A.changed.sum()), "any_nonzero_delta": int(anyd.sum()), "falls_any_arm": int(fall.sum()),
                "nonzero_delta_outside_changed": int((anyd & ~A.changed).sum())}
# classes
ci = A[A.dec.str.endswith("Archaea") & A.rank1_dropped & A.answered_w & ~A.answered_f]
cii = A[A.dec.str.startswith("filtered:Bacteria") & A.rank1_dropped & (A.rank1_domain == "Archaea")]
rest = A[A.changed & ~A.index.isin(ci.index) & ~A.index.isin(cii.index)]
def summ(g):
    return {"cells": len(g), "queries": int(g.md5.nunique()), "genomes": sorted(g.src.astype(str).unique()),
            "sum_delta": {a: float(g[f"d_{a}"].sum()) for a in ("pgfam", "role", "cvmap")},
            "contribution": {a: float(g[f"d_{a}"].sum() / len(A)) for a in ("pgfam", "role", "cvmap")}}
R["class_i"] = summ(ci); R["class_ii"] = summ(cii); R["class_iii"] = summ(rest)
R["class_iii_detail"] = {"answer_changed": int((rest.answered_w != rest.answered_f).sum()), "reps_changed": int(rest.reps_changed.sum()),
                         "decisions": rest.dec.value_counts().to_dict(), "wrong_both": int((rest.wrong_rep_w & rest.wrong_rep_f).sum())}
R["class_ii_rank1_gids"] = cii.r1gid.value_counts().to_dict()
R["class_ii_species"] = cii[["md5", "src", "region", "sb", "sa", "rank1_identity", "bi_a", "d_pgfam"]].assign(md5=cii.md5.str[:8]).to_dict("records")
R["class_i_rows"] = ci[["md5", "src", "region", "fold", "sb", "sa", "rank1_identity", "bi_a", "r1gid", "d_pgfam", "d_role", "d_cvmap", "f1_ecf_pgfam_w"]].assign(md5=ci.md5.str[:8]).to_dict("records")
# wrong-domain archaeal cells
R["wrong_domain_archaea"] = {"without": int(A.wrong_rep_w.sum()), "with": int(A.wrong_rep_f.sum()), "both": int((A.wrong_rep_w & A.wrong_rep_f).sum()),
                             "fixed": int((A.wrong_rep_w & ~A.wrong_rep_f).sum()), "fixed_by_abstention": int((A.wrong_rep_w & ~A.answered_f).sum()),
                             "newly_wrong": int((~A.wrong_rep_w & A.wrong_rep_f).sum()),
                             "newly_wrong_in_class_ii": int((~A.wrong_rep_w & A.wrong_rep_f & A.index.isin(cii.index)).sum()),
                             "fixed_in_class_i": int((A.wrong_rep_w & ~A.wrong_rep_f & A.index.isin(ci.index)).sum())}
wb = A[A.wrong_rep_w & A.wrong_rep_f]
R["wrong_both"] = {"cells": len(wb), "queries": int(wb.md5.nunique()), "genomes": int(wb.src.nunique()), "decisions": wb.dec.value_counts().to_dict(),
                   "species_archaea_mean": float(wb.sa.mean()), "species_archaea_max": int(wb.sa.max()),
                   "mean_f1_ecf_pgfam_w": float(wb.f1_ecf_pgfam_w.mean()), "src_list": sorted(wb.src.astype(str).unique()),
                   "cells_by_src": wb.src.astype(str).value_counts().to_dict(),
                   "in_class_iii": int(wb.index.isin(rest.index).sum())}
# R3 rank-1 events, archaeal queries (per query, truth Archaea)
aq = A.drop_duplicates("md5")
cor = aq[aq.correction]; har = aq[aq.harm]
R["r3_archaea"] = {"corrections": len(cor), "harms": len(har), "corr_rank1_gid": cor.r1gid.value_counts().to_dict(), "harm_rank1_gid": har.r1gid.value_counts().to_dict(),
                   "corr_answered_before_abst_after": int((cor.answered_w & ~cor.answered_f).sum()), "corr_abst_both": int((~cor.answered_w & ~cor.answered_f).sum()),
                   "harm_abst_both": int((~har.answered_w & ~har.answered_f).sum()),
                   "harm_rows": har[["md5", "src", "region", "r1gid", "rank1_identity", "answered_w", "answered_f"]].assign(md5=har.md5.str[:8]).to_dict("records")}
# hit lists for class i and class ii queries
need = {}
for g in (ci, cii):
    for m, f in zip(g.md5, g.fold):
        need.setdefault(int(f), set()).add(m)
HP = {f: os.path.join(SR, "prfba", f"f{f:02d}_d100", "hits", "asv_top20_alignment_hits.json") for f in need}
def dom(h):
    t = h.get("taxon_id")
    if t is None: t = str(h.get("genome_id", "")).split(".")[0]
    v = dmap.get(int(t)); return v[0] if v else None
hits = {}
for f, ms in need.items():
    with open(HP[f], "rb") as fh:
        for k, v in ijson.kvitems(fh, "", use_float=True):
            if k in ms:
                hits[k] = v
                if len([x for x in ms if x in hits]) == len(ms): break
det = {}
for m, v in hits.items():
    top = sorted(v.get("top20") or [], key=lambda h: h.get("rank", 0))[:100]
    q = S[m]
    los = None if q["decision"] != "filtered" else ("Archaea" if q["domain"] == "Bacteria" else "Bacteria")
    kept = [h for h in top if dom(h) != los]
    dropped = [h for h in top if dom(h) == los]
    det[m[:8]] = {"decision": q["decision"], "domain": q["domain"], "sb": q["species_bacteria"], "sa": q["species_archaea"], "n_top": len(top),
                  "rank1": (top[0]["genome_id"], top[0].get("organism"), round(float(top[0]["identity"]), 4), dom(top[0])),
                  "n_dropped": len(dropped), "dropped": [(h["genome_id"], h.get("organism"), round(float(h["identity"]), 4)) for h in dropped[:5]],
                  "first_kept": (kept[0]["genome_id"], kept[0].get("organism"), round(float(kept[0]["identity"]), 4)) if kept else None,
                  "max_kept_identity": round(max(float(h["identity"]) for h in kept), 4) if kept else None,
                  "kept_ge_0.865": sum(float(h["identity"]) >= 0.865 for h in kept),
                  "stage1_bi_before_after": (q["bi_before"], q["bi_after"]), "tier_before_after": (q["tier_before"], q["tier_after"]),
                  "archaeal_hits_genomes": sorted({h["genome_id"] for h in top if dom(h) == "Archaea"})}
R["hit_detail"] = det
# group sizes of class i / ii source genomes
gg = plan["genome_group"]
R["groups"] = {g: (gg.get(g), plan["groups"].get(gg.get(g))) for g in set(ci.src.astype(str)) | set(cii.src.astype(str))}
json.dump(R, open(os.path.join(OUT, "b1_bench.json"), "w"), indent=1, default=str)
for k, v in R.items():
    print("==", k, json.dumps(v, default=str)[:1500])
