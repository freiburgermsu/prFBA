"""Mechanism check, part 4: hit-level detail for the classes (from the extracted stored hit records)."""
import gzip, json, os
import orjson
import pandas as pd
B2 = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2")
OUT = os.path.join(B2, "verify", "mechanism")
SR = os.path.expanduser("~/Documents/prFBA/region_validation/shared_reference/data")
pe = json.load(open(os.path.join(SR, "panel_eligible.json")))["genomes"]
plan = json.load(open(os.path.join(SR, "fold_plan.json")))
H, S = {}, {}
for f in range(5):
    H.update(orjson.loads(gzip.open(os.path.join(OUT, "hits", f"f{f}.json.gz")).read()))
    for m, q in orjson.loads(gzip.open(os.path.join(B2, "sel", "d100", f"f{f}.json.gz")).read())["queries"].items():
        q["fold"] = f
        S[m] = q
cells = pd.read_parquet(os.path.join(B2, "out", "cells_joined_d100.parquet"))
t = pd.read_csv(os.path.join(OUT, "archaeal_touched_cells.tsv"), sep="\t", dtype={"src": str, "q_rank1_gid": str})
own = pd.read_csv(os.path.join(OUT, "own16s_nearest_domain.tsv"), sep="\t", dtype={"genome": str}).set_index("genome")
res = {}
print("fold reference counts:", [(f["fold"], f["n_reference_bac"], f["n_reference_arc"], len(f["test_genomes"])) for f in plan["folds"]])
res["fold_reference_counts"] = {f["fold"]: {"bac": f["n_reference_bac"], "arc": f["n_reference_arc"], "test_genomes": len(f["test_genomes"])} for f in plan["folds"]}


def top100(m):
    return [h for h in H[m]["hits"] if h[0] is not None][:100]


# ---- class (i)
ci = []
for _, r in t[t.klass.str.startswith("i_")].iterrows():
    hs = top100(r.md5)
    drop = [h for h in hs if h[3] == "Bacteria"]
    kept = [h for h in hs if h[3] != "Bacteria"]
    mx = max(kept, key=lambda h: h[2])
    first = min(kept, key=lambda h: h[0])
    d = {"md5": r.md5, "fold": int(r.fold), "region": r.region, "src": r.src, "src_species": pe[r.src]["species"],
         "group": r.group_id, "group_genomes": [(g, pe[g]["species"]) for g in plan["groups"][r.group_id]],
         "bi_before": r.q_bi_before, "bi_after_first_kept_by_rank": r.q_bi_after, "first_kept": first[:3] + [first[5]],
         "max_identity_kept": mx[2], "max_kept_hit": mx[:3] + [mx[5]], "n_kept_ge_0865": sum(h[2] >= 0.865 for h in kept),
         "dropped": [h[:3] + [h[5]] for h in drop], "tier_before": r.q_tier_before, "tier_after": r.q_tier_after,
         "f1_before_pgfam": r.f1_ecf_pgfam_w, "f1_after_pgfam": r.f1_ecf_pgfam_f}
    for g, _, _ in [(h[1], 0, 0) for h in drop]:
        o = own.loc[g]
        d[f"dropped_{g}_own16s"] = {"label": o.domain_label, "species": o.species, "best_archaeal": o.best_Archaea_id,
                                    "best_archaeal_species": o.best_Archaea_species, "best_bacterial": o.best_Bacteria_id,
                                    "best_bacterial_species": o.best_Bacteria_species}
    ci.append(d)
res["class_i"] = ci
# own cells of the two bacterial genomes carrying archaeal-like 16S
for g in ("3024410.26", "2080303.83"):
    c = cells[cells.src.astype(str) == g]
    res[f"own_cells_{g}"] = [{"md5": m, "region": rg, "truth": dm, "decision": S[m]["decision"], "kept": S[m]["domain"],
                              "species_B/A": f"{S[m]['species_bacteria']}/{S[m]['species_archaea']}",
                              "answered_w": bool(aw), "answered_f": bool(af), "wrong_rep_w": bool(ww), "wrong_rep_f": bool(wf),
                              "rank1": S[m]["rank1_gid"], "rank1_domain": S[m]["rank1_domain"]}
                             for m, rg, dm, aw, af, ww, wf in zip(c.md5, c.region, c.domain, c.answered_w, c.answered_f, c.wrong_rep_w, c.wrong_rep_f)]
# the 3 bacterial-truth cells still wrong after the filter
bw = cells[(cells.domain == "Bacteria") & cells.wrong_rep_f]
res["bacteria_truth_still_wrong_after"] = [{"md5": m, "src": s, "src_species": pe[str(s)]["species"], "region": rg,
                                             "decision": S[m]["decision"], "kept": S[m]["domain"],
                                             "species_B/A": f"{S[m]['species_bacteria']}/{S[m]['species_archaea']}",
                                             "reps_after": S[m]["reps_after"]} for m, s, rg in zip(bw.md5, bw.src, bw.region)]
# ---- class (ii)
cii = []
for _, r in t[t.klass.str.startswith("ii_")].iterrows():
    hs = top100(r.md5)
    arc = [h[:3] + [h[5]] for h in hs if h[3] == "Archaea"]
    bac = [h for h in hs if h[3] == "Bacteria"]
    cii.append({"md5": r.md5, "region": r.region, "src": r.src, "src_species": pe[r.src]["species"], "group": r.group_id,
                "group_genomes": [(g, pe[g]["species"], pe[g]["genus"]) for g in plan["groups"][r.group_id]],
                "species_B/A": f"{r.q_species_bacteria}/{r.q_species_archaea}", "archaeal_hits_top100": arc,
                "best_bacterial_hit": bac[0][:3] + [bac[0][5]], "n_bacterial_ge_rank1_minus_0.01": sum(h[2] >= hs[0][2] - 0.01 for h in bac),
                "reps_before": r.q_reps_before, "reps_after": r.q_reps_after,
                "reps_after_species": [pe[g]["species"] for g in str(r.q_reps_after).split(";")],
                "f1_before_pgfam": r.f1_ecf_pgfam_w, "f1_after_pgfam": r.f1_ecf_pgfam_f})
res["class_ii"] = cii
# panel genomes in the same class/phylum as the class-ii sources, and where they sit
for s in ("2250530.17", "2830916.16"):
    ph, cl = pe[s]["phylum"], pe[s]["class"]
    same = [(g, pe[g]["species"], pe[g]["genus"], plan["genome_group"].get(g)) for g in pe if pe[g].get("class") == cl and pe[g]["domain"] == "Archaea"]
    res[f"panel_same_class_{s}"] = {"class": cl, "n": len(same), "genomes": same[:40]}
# ---- R3 at query level: all archaeal corrections and harms
A = cells[cells.domain == "Archaea"]
r3 = []
for m, g in A[A.correction | A.harm].groupby("md5"):
    q = S[m]
    r3.append({"md5": m, "fold": q["fold"], "kind": "correction" if g.correction.any() else "harm",
               "src": str(g.src.iloc[0]), "src_species": pe[str(g.src.iloc[0])]["species"], "region": g.region.iloc[0],
               "decision": q["decision"], "kept": q["domain"], "species_B/A": f"{q['species_bacteria']}/{q['species_archaea']}",
               "rank1": q["rank1_gid"], "rank1_species": pe.get(q["rank1_gid"], {}).get("species"), "rank1_domain": q["rank1_domain"],
               "abst_before": q["abst_before"], "abst_after": q["abst_after"], "bi_before": q["bi_before"], "bi_after": q["bi_after"],
               "touched_class": (t.set_index("md5").klass.get(m) if m in set(t.md5) else "abstained_both_or_unchanged")})
res["r3_archaeal_queries"] = r3
json.dump(res, open(os.path.join(OUT, "class_detail.json"), "w"), indent=1, default=str)
print(json.dumps(res, indent=1, default=str)[:30000])
