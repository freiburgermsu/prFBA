"""skeptic2, deployment re-derivation (independent of verify/mechanism). Read-only inputs:
raw hit files, final staged selection, compare/out/role_none_<dep>.json.gz, deploy domain_map.json, TSV (only for rel_ab cross-check)."""
import gzip, json, os, sys, collections
import numpy as np, orjson, pandas as pd
DF = os.path.expanduser("~/prfba_funcvote/deploy_fv")
OUT = os.path.join(DF, "validate", "bench2", "verify", "skeptic2")
DOCS = os.path.expanduser("~/Documents")
HITS = {"codif": f"{DOCS}/codiffusion_bioreactor/bvbrc_alignment_hits_d100/asv_top20_alignment_hits.json",
        "emilykin": f"{DOCS}/EmilyKin/bvbrc_alignment_hits_d100/asv_top20_alignment_hits.json"}
dmap = {int(k): v for k, v in json.load(open(os.path.join(DF, "domain_map.json")))["taxids"].items()}

def taxid(h):
    t = h.get("taxon_id")
    if t is None:
        t = str(h.get("genome_id", "")).split(".")[0]
    try: return int(t)
    except Exception: return None

def dom_tax(h):
    v = dmap.get(taxid(h)); return (v[0] if v else None)

def dom_prefix(gid):
    try: v = dmap.get(int(str(gid).split(".")[0]))
    except Exception: v = None
    return v[0] if v else None

def kd(ser):
    return {str(k): int(v) for k, v in ser.items()}

def bands(x, w):
    x = np.asarray(x, float); w = np.asarray(w, float); W = w.sum()
    m = lambda a, b: float(w[(x >= a) & (x < b)].sum() / W)
    return {"n": int(len(x)), "median_unweighted": float(np.median(x)),
            "ge_0.987": m(0.987, 9), "0.945_0.987": m(0.945, 0.987), "0.865_0.945": m(0.865, 0.945), "lt_0.865": m(-9, 0.865)}

R = {}
for dep in ("codif", "emilykin"):
    D = {}
    hits = orjson.loads(open(HITS[dep], "rb").read())
    hmeta = {k: v for k, v in hits.items() if k.startswith("_")}
    hits = {k: v for k, v in hits.items() if not k.startswith("_")}
    sel = orjson.loads(open(f"{DF}/final/{dep}/synthetic_genomes_fv_bvbrc_d100/asv_reference_selection_d100.json", "rb").read())
    none = orjson.loads(gzip.open(f"{DF}/compare/out/role_none_{dep}.json.gz").read())
    smeta, nmeta = sel.pop("_meta"), none.pop("_meta")
    tsv = pd.read_csv(f"{DF}/final/{dep}/selected_before_after.tsv", sep="\t", dtype=str, keep_default_na=False)
    D["integrity"] = {"asvs_hits": len(hits), "asvs_sel": len(sel), "asvs_none": len(none), "asvs_tsv": len(tsv),
                      "tsv_unique": bool(tsv.asv.is_unique), "same_sets": set(hits) == set(sel) == set(none) == set(tsv.asv),
                      "sel_generated_from": smeta.get("generated_from"), "none_generated_from": nmeta.get("generated_from"),
                      "none_tree": nmeta.get("tree"), "sel_gene_key": smeta.get("gene_data"), "none_gene_key": nmeta.get("gene_data")}
    rel = {a: float(sel[a]["rel_ab"]) for a in sel}
    tsv_rel = dict(zip(tsv.asv, tsv.rel_ab.astype(float)))
    D["integrity"]["rel_ab_sel_eq_tsv"] = all(abs(rel[a] - tsv_rel[a]) < 1e-9 for a in rel)
    D["integrity"]["rel_ab_none_eq_sel"] = all(abs(float(none[a]["rel_ab"]) - rel[a]) < 1e-9 for a in rel)
    tot = sum(rel.values()); D["rel_ab_total"] = tot
    # recompute the filter decision from the raw hits (taxon_id first, as the filter does)
    rows = []
    n_dh_mismatch = n_dec_mismatch = n_prefix_ne_taxon = n_sel_dom_disagree = 0
    for a, rec in hits.items():
        top = rec.get("top20") or []
        top_sorted = sorted(enumerate(top), key=lambda ih: (ih[1].get("rank") if ih[1].get("rank") is not None else ih[0], ih[0]))
        r1 = top_sorted[0][1] if top_sorted else None
        sp = {"Bacteria": set(), "Archaea": set()}; nunk = 0
        doms = []
        for h in top:
            v = dmap.get(taxid(h)); d = v[0] if v else None; doms.append(d)
            if d in sp: sp[d].add(v[1])
            elif d is None: nunk += 1
            n_prefix_ne_taxon += (h.get("taxon_id") is not None and str(h.get("genome_id", "")).split(".")[0] != str(h.get("taxon_id")))
        nb, na = len(sp["Bacteria"]), len(sp["Archaea"])
        if not top: dec, win = "no_hits", None
        elif nb == na == 0: dec, win = "unresolved", None
        elif nb == na: dec, win = "tie", None
        else:
            win = "Bacteria" if nb > na else "Archaea"; los = "Archaea" if win == "Bacteria" else "Bacteria"
            dec = "filtered" if los in doms else "sole_domain"
        sf = sel[a].get("domain_filter") or {}
        if (sf.get("decision"), sf.get("domain")) != (dec, win): n_dec_mismatch += 1
        if len(sf.get("dropped_hits") or []) != (sf.get("hits_dropped") or 0): n_dh_mismatch += 1
        los = None if win is None else ("Archaea" if win == "Bacteria" else "Bacteria")
        kept = [h for h, d in zip(top, doms) if not (dec == "filtered" and d == los)]
        max_kept = max((float(h["identity"]) for h in kept), default=np.nan)
        max_dropped = max((float(h["identity"]) for h, d in zip(top, doms) if dec == "filtered" and d == los), default=np.nan)
        best_kept_by_rank = min(((h.get("rank") if h.get("rank") is not None else i, h) for i, h in enumerate(kept)), key=lambda x: x[0], default=(None, None))[1]
        midas = (rec.get("midas_taxonomy") or sel[a].get("midas_taxonomy") or "").split()
        nsel = none[a].get("selected") or []; ssel = sel[a].get("selected") or []
        sd_none = sorted({dom_tax(s) or "unknown" for s in nsel}); sd_sel = sorted({dom_tax(s) or "unknown" for s in ssel})
        for s in nsel + ssel:
            if dom_tax(s) != dom_prefix(s.get("genome_id")): n_sel_dom_disagree += 1
        rows.append(dict(asv=a, rel_ab=rel[a], share=rel[a] / tot, midas_dom=(midas[0] if midas else ""), midas_depth=len(midas),
                         midas=" ".join(midas), decision=dec, domain=win, nb=nb, na=na, n_unknown=nunk,
                         r1_gid=(r1 or {}).get("genome_id"), r1_dom=(dom_tax(r1) if r1 else None), r1_id=(float(r1["identity"]) if r1 else np.nan),
                         r1_org=(r1 or {}).get("organism"),
                         r1_dropped=bool(r1 is not None and dec == "filtered" and dom_tax(r1) == los),
                         raw_best_identity=rec.get("best_identity"), max_identity=max((float(h["identity"]) for h in top), default=np.nan),
                         first_kept_id=(float(best_kept_by_rank["identity"]) if best_kept_by_rank else np.nan),
                         max_kept_id=max_kept, max_dropped_id=max_dropped,
                         ans_none=bool(nsel), ans_sel=bool(ssel), tier_none=none[a].get("tier"), tier_sel=sel[a].get("tier"),
                         sel_bi=sel[a].get("best_identity"), none_bi=none[a].get("best_identity"),
                         sd_none=",".join(sd_none), sd_sel=",".join(sd_sel),
                         gset_none=";".join(sorted(s["genome_id"] for s in nsel)), gset_sel=";".join(sorted(s["genome_id"] for s in ssel)),
                         orgs_none=";".join(s.get("organism", "") for s in nsel[:3]), orgs_sel=";".join(s.get("organism", "") for s in ssel[:3]),
                         tsv_bi_before=tsv_rel and None))
    t = pd.DataFrame(rows)
    tb = dict(zip(tsv.asv, pd.to_numeric(tsv.best_identity_before, errors="coerce")))
    t["tsv_bi_before"] = t.asv.map(tb)
    D["recompute"] = {"decision_domain_mismatch_vs_staged": n_dec_mismatch, "dropped_hits_len_ne_hits_dropped": n_dh_mismatch,
                      "hits_with_taxon_id_ne_genome_prefix": n_prefix_ne_taxon,
                      "selected_entries_domain_taxon_vs_prefix_disagree": n_sel_dom_disagree,
                      "decision_x_domain": t.groupby(["decision", "domain"], dropna=False).size().pipe(kd)}
    D["integrity"]["none_best_identity_eq_raw"] = int((t.none_bi.astype(float) - t.raw_best_identity.astype(float)).abs().lt(1e-9).sum())
    D["integrity"]["tsv_bi_before_eq_raw"] = int((t.tsv_bi_before - t.raw_best_identity.astype(float)).abs().lt(1e-9).sum())
    D["integrity"]["tsv_bi_before_nan"] = int(t.tsv_bi_before.isna().sum())
    D["integrity"]["raw_best_identity_ne_max_identity"] = int((t.raw_best_identity.astype(float) - t.max_identity).abs().gt(1e-9).sum())
    D["integrity"]["no_hits_asvs"] = int((t.decision == "no_hits").sum())
    # MiDAS composition
    D["midas_domain_counts"] = t.midas_dom.replace("", "blank").value_counts().to_dict()
    D["midas_domain_share"] = t.groupby(t.midas_dom.replace("", "blank")).share.sum().to_dict()
    D["midas_depth_by_domain"] = t.groupby([t.midas_dom.replace("", "blank"), "midas_depth"]).size().pipe(kd)
    blank = t[t.midas_dom == ""]
    D["midas_blank"] = {"asvs": int(len(blank)), "share": float(blank.share.sum()),
                        "decisions": blank.groupby(["decision", "domain"], dropna=False).size().pipe(kd),
                        "archaeal_decision_or_archaeal_selected": int(((blank.domain == "Archaea") | blank.sd_none.str.contains("Archaea") | blank.sd_sel.str.contains("Archaea")).sum())}
    A = t[t.midas_dom == "Archaea"]
    D["midas_archaea"] = {"asvs": int(len(A)), "share": float(A.share.sum()),
                          "decision_counts": A.groupby(["decision", "domain"], dropna=False).size().pipe(kd),
                          "bacteria_decision": int((A.domain == "Bacteria").sum()),
                          "held_bacterial_nofilter": int(A.sd_none.str.contains("Bacteria").sum()),
                          "held_bacterial_nofilter_share": float(A.share[A.sd_none.str.contains("Bacteria")].sum()),
                          "held_bacterial_filter": int(A.sd_sel.str.contains("Bacteria").sum()),
                          "answered_nofilter": int(A.ans_none.sum()), "answered_filter": int(A.ans_sel.sum()),
                          "with_unknown_taxid_hits": int((A.n_unknown > 0).sum()), "sum_unknown_taxid_hits": int(A.n_unknown.sum()),
                          "unknown_selected_nofilter": int(A.sd_none.str.contains("unknown").sum()),
                          "unknown_selected_filter": int(A.sd_sel.str.contains("unknown").sum())}
    hb = A[A.sd_none.str.contains("Bacteria")]
    D["midas_archaea_held_bacterial_rows"] = hb[["asv", "share", "midas", "decision", "domain", "nb", "na", "r1_org", "r1_dom", "r1_id", "max_kept_id",
                                                  "tier_none", "tier_sel", "sd_none", "sd_sel", "orgs_none", "orgs_sel"]].sort_values("share", ascending=False).to_dict("records")
    # every newly abstaining ASV (role_none answered, staged abstains), by decision
    na_ = t[t.ans_none & ~t.ans_sel]
    D["newly_abstain_all"] = na_[["asv", "share", "rel_ab", "midas", "decision", "domain", "nb", "na", "r1_org", "r1_dom", "r1_id", "first_kept_id", "max_kept_id",
                                  "tier_none", "tier_sel", "orgs_none"]].to_dict("records")
    D["newly_abstain_by_domain"] = {str(k): {"asvs": int(len(g)), "share": float(g.share.sum())} for k, g in na_.groupby("domain", dropna=False)}
    D["newly_answer"] = int((~t.ans_none & t.ans_sel).sum())
    # Archaea-decision ASVs answered in both whose genome set changed
    ach = t[(t.domain == "Archaea") & (t.decision == "filtered") & t.ans_none & t.ans_sel & (t.gset_none != t.gset_sel)]
    D["archaea_decision_answer_changed"] = {"asvs": int(len(ach)), "share": float(ach.share.sum()),
                                            "tier_change": ach.groupby(["tier_none", "tier_sel"]).size().pipe(kd),
                                            "rows": ach[["asv", "share", "midas", "nb", "na", "r1_org", "r1_dom", "r1_id", "sel_bi", "max_kept_id", "tier_none", "tier_sel",
                                                         "orgs_none", "orgs_sel"]].sort_values("share", ascending=False).to_dict("records")}
    # class (ii): Bacteria decision dropping an archaeal rank-1
    c2 = t[(t.domain == "Bacteria") & t.r1_dropped]
    def kind(r):
        return "answer_changed" if (r.ans_none and r.ans_sel and r.gset_none != r.gset_sel) else "same_answer" if (r.ans_none and r.ans_sel) else \
            "newly_abstains" if r.ans_none else "newly_answers" if r.ans_sel else "abstained_both"
    c2 = c2.assign(kind=c2.apply(kind, axis=1))
    D["class_ii"] = {"asvs": int(len(c2)), "share": float(c2.share.sum()),
                     "midas_dom": c2.midas_dom.replace("", "blank").value_counts().to_dict(),
                     "midas_depth": c2.midas_depth.value_counts().to_dict(),
                     "by_kind": {k: {"asvs": int(len(g)), "share": float(g.share.sum())} for k, g in c2.groupby("kind")},
                     "dropped_arch_r1_minus_max_kept_bact": c2.assign(d=c2.r1_id - c2.max_kept_id).d.describe().round(4).to_dict(),
                     "rows": c2[["asv", "share", "midas", "nb", "na", "r1_org", "r1_id", "max_kept_id", "first_kept_id", "tier_none", "tier_sel", "kind",
                                 "orgs_none", "orgs_sel"]].sort_values("share", ascending=False).to_dict("records")}
    # class (ii) MiDAS-Archaea analogue
    D["midas_archaea_bacteria_decision"] = int(((t.midas_dom == "Archaea") & (t.domain == "Bacteria")).sum())
    # identity bands: raw first-hit identity (= the unfiltered best_identity) over ASVs with hits
    h = t[t.decision != "no_hits"]
    D["bands_unweighted"] = bands(h.raw_best_identity.astype(float), np.ones(len(h)))
    D["bands_weighted"] = bands(h.raw_best_identity.astype(float), h.rel_ab)
    D["bands_max_identity_unweighted"] = bands(h.max_identity, np.ones(len(h)))
    ha = h[h.midas_dom == "Archaea"]
    D["bands_midas_archaea_unweighted"] = bands(ha.raw_best_identity.astype(float), np.ones(len(ha)))
    D["bands_midas_archaea_weighted"] = bands(ha.raw_best_identity.astype(float), ha.rel_ab)
    D["no_hit_share"] = float(t[t.decision == "no_hits"].share.sum())
    # what the filter changes overall (answer set changed or abstention changed), by domain
    chg = t[(t.gset_none != t.gset_sel)]
    D["filter_changed_any"] = {"asvs": int(len(chg)), "share": float(chg.share.sum()),
                               "by_decision_domain_midas": {str(k): {"asvs": int(len(g)), "share": round(float(g.share.sum()), 6)}
                                                            for k, g in chg.groupby(["domain", t.midas_dom.replace("", "blank")])}}
    t.to_parquet(os.path.join(OUT, f"deploy_{dep}_skeptic2.parquet"))
    R[dep] = D
    del hits, sel, none
json.dump(R, open(os.path.join(OUT, "d1_deploy.json"), "w"), indent=1, default=str)
for dep in R:
    D = R[dep]
    print("=====", dep)
    for k, v in D.items():
        if k in ("midas_archaea_held_bacterial_rows", "newly_abstain_all"): continue
        if isinstance(v, dict) and "rows" in v:
            print(k, {kk: vv for kk, vv in v.items() if kk != "rows"})
        else:
            print(k, v)
