"""Mechanism check, part 5: would the archaeal failure modes transfer to the two depth-100 deployments?
Read-only inputs: final/<dep>/selected_before_after.tsv, final/<dep>/synthetic_genomes_fv_bvbrc_d100/
asv_reference_selection_d100.json (role key + species filter), compare/out/role_none_<dep>.json.gz
(role key, no filter), the deployment domain map; benchmark stage-1 files for comparison."""
import gzip, json, os, re
import numpy as np
import orjson
import pandas as pd
DF = os.path.expanduser("~/prfba_funcvote/deploy_fv")
B2 = os.path.join(DF, "validate", "bench2")
OUT = os.path.join(B2, "verify", "mechanism")
dmap = {str(k): v[0] for k, v in json.load(open(os.path.join(DF, "domain_map.json")))["taxids"].items()}


def gdom(g):
    return dmap.get(str(g).split(".")[0])


TH = [("species", 0.987), ("genus", 0.945), ("family", 0.865)]


def bi_dist(x, w=None):
    x = np.asarray(x, float)
    w = np.ones_like(x) if w is None else np.asarray(w, float)
    ok = ~np.isnan(x)
    x, w = x[ok], w[ok]
    W = w.sum()
    return {"n": int(len(x)), "quantiles_unweighted": {q: round(float(np.quantile(x, q)), 4) for q in (0.05, 0.1, 0.25, 0.5, 0.75)},
            "share_ge_0.987": round(float(w[x >= 0.987].sum() / W), 4), "share_0.945_0.987": round(float(w[(x >= 0.945) & (x < 0.987)].sum() / W), 4),
            "share_0.865_0.945": round(float(w[(x >= 0.865) & (x < 0.945)].sum() / W), 4), "share_lt_0.865": round(float(w[x < 0.865].sum() / W), 4),
            "share_0.865_0.90": round(float(w[(x >= 0.865) & (x < 0.90)].sum() / W), 4)}


res = {}
for dep in ("codif", "emilykin"):
    t = pd.read_csv(os.path.join(DF, "final", dep, "selected_before_after.tsv"), sep="\t", dtype=str, keep_default_na=False)
    for c in ("rel_ab", "best_identity_before", "best_identity_after", "species_bacteria", "species_archaea", "hits_dropped", "hits_unknown_taxid"):
        t[c] = pd.to_numeric(t[c], errors="coerce")
    tot = t.rel_ab.sum()
    sel = orjson.loads(open(os.path.join(DF, "final", dep, "synthetic_genomes_fv_bvbrc_d100", "asv_reference_selection_d100.json"), "rb").read())
    none = orjson.loads(gzip.open(os.path.join(DF, "compare", "out", f"role_none_{dep}.json.gz")).read())
    # tier floors as the records state them
    floors = set()
    for a, r in sel.items():
        if a == "_meta":
            continue
        for d in r.get("decisions") or []:
            if d.get("stage") in ("tier_floor", "identity_floor"):
                mm = re.search(r"(threshold|floor) ([0-9.]+)", d.get("reason") or "")
                if mm:
                    floors.add((d["stage"], mm.group(2)))
    t["midas_domain"] = t.midas_taxonomy.map(lambda s: s.split()[0] if s.strip() else "")
    rank1_dropped, rank1_dom_before, sel_dom_before, sel_dom_after, dropped_orgs = {}, {}, {}, {}, {}
    for a in t.asv:
        r = sel[a]
        df_ = r.get("domain_filter") or {}
        dh = df_.get("dropped_hits") or []
        kept_ranks = [d["rank"] for d in r.get("decisions") or [] if d.get("rank") is not None]
        md = min([h["rank"] for h in dh], default=None)
        mk = min(kept_ranks, default=None)
        rank1_dropped[a] = md is not None and (mk is None or md < mk)
        n = none.get(a) or {}
        nd = [d for d in n.get("decisions") or [] if d.get("rank") is not None]
        r1 = min(nd, key=lambda d: d["rank"]) if nd else None
        rank1_dom_before[a] = gdom(r1["genome_id"]) if r1 else None
        sel_dom_before[a] = sorted({gdom(s["genome_id"]) or "unknown" for s in n.get("selected") or []})
        sel_dom_after[a] = sorted({gdom(s["genome_id"]) or "unknown" for s in r.get("selected") or []})
        dropped_orgs[a] = [(h["rank"], h["genome_id"], h["organism"], h["identity"]) for h in dh[:5]]
    t["rank1_dropped"] = t.asv.map(rank1_dropped)
    t["rank1_domain_nofilter"] = t.asv.map(rank1_dom_before)
    t["sel_domains_role_nofilter"] = t.asv.map(lambda a: ",".join(sel_dom_before[a]))
    t["sel_domains_after"] = t.asv.map(lambda a: ",".join(sel_dom_after[a]))
    t["answered_nofilter"] = t.asv.map(lambda a: bool((none.get(a) or {}).get("selected")))
    t["answered_after"] = t.asv.map(lambda a: bool(sel[a].get("selected")))
    t["share"] = t.rel_ab / tot
    D = {"n_asvs": len(t), "rel_ab_total": round(float(tot), 6), "tier_floors_in_records": sorted(floors),
         "decision_x_domain": {f"{k[0]}:{k[1]}": int(v) for k, v in t.groupby(["domain_filter_decision", "domain"]).size().to_dict().items()},
         "midas_domain_counts": t.midas_domain.value_counts().to_dict(),
         "midas_domain_share": t.groupby("midas_domain").share.sum().round(4).to_dict()}
    D["decision_x_midas"] = {f"{k[0]}:{k[1]} | midas {k[2] or 'none'}": v for k, v in
                             t.groupby(["domain_filter_decision", "domain", "midas_domain"]).size().to_dict().items()}

    def block(m, name, extra_cols=()):
        g = t[m]
        D[name] = {"asvs": int(len(g)), "share_of_rel_ab": round(float(g.share.sum()), 6),
                   "rows": g[["asv", "rel_ab", "share", "midas_taxonomy", "domain_filter_decision", "domain", "dropped_domain",
                              "species_bacteria", "species_archaea", "best_identity_before", "best_identity_after", "tier_before",
                              "tier_after", "status_before", "status_after", "rank1_dropped", "rank1_domain_nofilter",
                              "sel_domains_role_nofilter", "sel_domains_after", "answered_nofilter", "answered_after",
                              "organisms_before", "organisms_after", *extra_cols]].assign(
                       dropped_first5=g.asv.map(dropped_orgs)).to_dict("records")}

    # class (i) analogue: Archaea decision, the filter drops hits, newly abstains (vs the role key without the filter)
    block((t.domain == "Archaea") & (t.domain_filter_decision == "filtered") & t.answered_nofilter & ~t.answered_after,
          "class_i_analogue_archaeal_decision_newly_abstains")
    block((t.domain_filter_decision == "filtered") & t.answered_nofilter & ~t.answered_after, "all_newly_abstain_vs_role_nofilter")
    block((t.domain == "Archaea") & (t.domain_filter_decision == "filtered") & t.rank1_dropped,
          "archaeal_decision_rank1_bacterial_dropped")
    # class (ii) analogue: Bacteria decision that drops archaeal hits, for an ASV MiDAS calls Archaea or whose rank-1 was archaeal
    block((t.domain == "Bacteria") & (t.dropped_domain == "Archaea") & ((t.midas_domain == "Archaea") | t.rank1_dropped),
          "class_ii_analogue_bacterial_decision_drops_archaeal_rank1_or_midas_archaea")
    block((t.domain == "Bacteria") & (t.dropped_domain == "Archaea") & t.rank1_dropped, "  ii_a_rank1_archaeal_dropped")
    block((t.domain == "Bacteria") & (t.dropped_domain == "Archaea") & (t.midas_domain == "Archaea"), "  ii_b_midas_archaea_archaeal_hits_dropped")
    # wrong-both analogue: MiDAS Archaea, but the filter keeps Bacteria (with or without dropping)
    block((t.midas_domain == "Archaea") & (t.domain == "Bacteria"), "midas_archaea_kept_bacteria_any_decision")
    block((t.midas_domain == "Bacteria") & (t.domain == "Archaea"), "midas_bacteria_kept_archaea_any_decision")
    A = t[t.midas_domain == "Archaea"]
    D["midas_archaea_hits_unknown_taxid"] = {"asvs": int(len(A)), "with_unknown_taxid_hits": int((A.hits_unknown_taxid > 0).sum()),
                                             "sum_unknown_taxid_hits": int(A.hits_unknown_taxid.sum())}
    D["best_identity_before_unweighted"] = bi_dist(t.best_identity_before)
    D["best_identity_before_abundance_weighted"] = bi_dist(t.best_identity_before, t.rel_ab)
    D["best_identity_before_midas_archaea"] = bi_dist(A.best_identity_before)
    D["best_identity_before_midas_archaea_weighted"] = bi_dist(A.best_identity_before, A.rel_ab)
    res[dep] = D
    t.drop(columns=["selected_before", "selected_after", "selected_role_nofilter"]).to_csv(
        os.path.join(OUT, f"deploy_{dep}_annotated.tsv"), sep="\t", index=False)
    del sel, none
# benchmark distribution (stage 1, unfiltered best identity per query; and per cell, archaeal cells)
S = {}
for f in range(5):
    S.update(orjson.loads(gzip.open(os.path.join(B2, "sel", "d100", f"f{f}.json.gz")).read())["queries"])
cells = pd.read_parquet(os.path.join(B2, "out", "cells_joined_d100.parquet"), columns=["md5", "domain"])
cells["bi"] = cells.md5.map(lambda m: S[m]["bi_before"])
res["benchmark"] = {"queries_bi_before": bi_dist([q["bi_before"] for q in S.values()]),
                    "cells_bi_before": bi_dist(cells.bi), "archaeal_cells_bi_before": bi_dist(cells.bi[cells.domain == "Archaea"]),
                    "queries_without_hit_record_or_bi": int(sum(q["bi_before"] is None for q in S.values()))}
json.dump(res, open(os.path.join(OUT, "deploy_transfer.json"), "w"), indent=1, default=str)
for dep in ("codif", "emilykin"):
    D = res[dep]
    print("==", dep, {k: v for k, v in D.items() if not isinstance(v, dict) or "rows" not in v})
    for k, v in D.items():
        if isinstance(v, dict) and "rows" in v:
            print(" ", k, v["asvs"], v["share_of_rel_ab"])
print("== benchmark", json.dumps(res["benchmark"], indent=1))
