"""skeptic1 step 9: deployment transfer checks from compare/out/role_none_* (no filter) vs role_species_* (filter)."""
import json, gzip, os, re, statistics as st
from collections import Counter
C = os.path.expanduser("~/prfba_funcvote/deploy_fv/compare/out")
S = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2/verify/skeptic1")
dmj = json.load(open(os.path.expanduser("~/prfba_funcvote/deploy_fv/domain_map.json")))
dm = {str(k): (v[0] if isinstance(v, list) else v) for k, v in dmj["taxids"].items()}
def gdom(gid):
    return dm.get(str(int(str(gid).split(".")[0])))
def bands(vals, w=None):
    edges = [(">=0.987", lambda x: x >= 0.987), ("0.945-0.987", lambda x: 0.945 <= x < 0.987), ("0.865-0.945", lambda x: 0.865 <= x < 0.945), ("<0.865", lambda x: x < 0.865)]
    if w is None:
        n = len(vals); return {k: round(100 * sum(f(x) for x in vals) / n, 2) for k, f in edges}
    tw = sum(w); return {k: round(100 * sum(wi for x, wi in zip(vals, w) if f(x)) / tw, 2) for k, f in edges}
res = {}
for dep in ("codif", "emilykin"):
    A = json.load(gzip.open(os.path.join(C, f"role_none_{dep}.json.gz"))); B = json.load(gzip.open(os.path.join(C, f"role_species_{dep}.json.gz")))
    A.pop("_meta"); B.pop("_meta")
    assert set(A) == set(B)
    R = {}
    tot = sum(float(A[k]["rel_ab"] or 0) for k in A)
    R["n_asv"] = len(A); R["total_rel_ab"] = round(tot, 6)
    floors = Counter()
    rows = {}
    for k in A:
        a, b = A[k], B[k]
        sa = [s["genome_id"] for s in a["selected"]]; sb = [s["genome_id"] for s in b["selected"]]
        dec = sorted(a["decisions"], key=lambda d: d["rank"])
        r1 = dec[0] if dec else None
        df = b["domain_filter"]
        dranks = {h["rank"] for h in df["dropped_hits"]}
        md = (a.get("midas_taxonomy") or "").split(" ")[0] or None
        for d in b["decisions"]:
            mm = re.search(r"family (?:threshold|floor) ([0-9.]+)", d.get("reason") or "")
            if mm: floors[(d["stage"], mm.group(1))] += 1
        kept_ids = [d["identity"] for d in b["decisions"]]
        rows[k] = dict(ra=float(a["rel_ab"] or 0), md=md, ansA=bool(sa), ansB=bool(sb), sa=sa, sb=sb, dec=df["decision"], dom=df["domain"],
                       r1g=r1["genome_id"] if r1 else None, r1d=gdom(r1["genome_id"]) if r1 else None, r1i=r1["identity"] if r1 else None,
                       r1drop=bool(r1 and r1["rank"] in dranks), biA=a["best_identity"], biB=b["best_identity"],
                       maxkept=max(kept_ids) if kept_ids else None, unk=sum(1 for d in a["decisions"] if gdom(d["genome_id"]) is None),
                       selA_dom=[gdom(g) for g in sa], selB_dom=[gdom(g) for g in sb], flagsB=b["flags"])
    R["floor_reasons"] = {f"{s}:{v}": n for (s, v), n in floors.items()}
    # class (i) analogue
    ci = {k: r for k, r in rows.items() if r["dom"] == "Archaea" and r["ansA"] and not r["ansB"]}
    R["ci_n"] = len(ci); R["ci_rel_ab"] = round(sum(r["ra"] for r in ci.values()), 6); R["ci_share"] = sum(r["ra"] for r in ci.values()) / tot
    R["ci_rows"] = {k[:8]: dict(ra=r["ra"], md=r["md"], r1g=r["r1g"], r1d=r["r1d"], r1i=r["r1i"], r1drop=r["r1drop"], biB=r["biB"], maxkept=r["maxkept"], flagsB=r["flagsB"], sa=r["sa"]) for k, r in ci.items()}
    # newly abstained (any decision)
    na = [r for r in rows.values() if r["ansA"] and not r["ansB"]]
    R["newly_abstained_by_dom"] = dict(Counter(r["dom"] for r in na))
    # class (ii) analogue
    cii = {k: r for k, r in rows.items() if r["dom"] == "Bacteria" and ((r["r1drop"] and r["r1d"] == "Archaea") or r["md"] == "Archaea")}
    R["cii_n"] = len(cii); R["cii_share_pct"] = round(100 * sum(r["ra"] for r in cii.values()) / tot, 4)
    def kind(r):
        if r["ansA"] and r["ansB"]: return "changed" if r["sa"] != r["sb"] else "same"
        if r["ansA"] and not r["ansB"]: return "newly_abstained"
        if not r["ansA"] and not r["ansB"]: return "abstain_both"
        return "newly_answered"
    kc = Counter(kind(r) for r in cii.values())
    R["cii_kinds"] = dict(kc)
    R["cii_kinds_share_pct"] = {kk: round(100 * sum(r["ra"] for r in cii.values() if kind(r) == kk) / tot, 4) for kk in kc}
    R["cii_midas"] = dict(Counter(r["md"] for r in cii.values()))
    R["cii_r1_archaeal_dropped"] = sum(r["r1drop"] and r["r1d"] == "Archaea" for r in cii.values())
    R["cii_newly_abst_rows"] = [dict(ra=r["ra"], r1g=r["r1g"], r1i=r["r1i"], maxkept=r["maxkept"], biB=r["biB"]) for r in cii.values() if kind(r) == "newly_abstained"]
    # MiDAS archaea
    ma = {k: r for k, r in rows.items() if r["md"] == "Archaea"}
    R["midasA_n"] = len(ma); R["midasA_share_pct"] = round(100 * sum(r["ra"] for r in ma.values()) / tot, 3)
    R["midasA_decisions"] = dict(Counter(f'{r["dec"]}:{r["dom"]}' for r in ma.values()))
    R["midasA_bact_selected_A"] = [sum(1 for r in ma.values() if "Bacteria" in r["selA_dom"]), round(100 * sum(r["ra"] for r in ma.values() if "Bacteria" in r["selA_dom"]) / tot, 4)]
    R["midasA_bact_selected_B"] = [sum(1 for r in ma.values() if "Bacteria" in r["selB_dom"]), round(100 * sum(r["ra"] for r in ma.values() if "Bacteria" in r["selB_dom"]) / tot, 4)]
    R["midasA_answered_A_B"] = [sum(r["ansA"] for r in ma.values()), sum(r["ansB"] for r in ma.values())]
    R["midasA_unknown_taxid_asvs_hits"] = [sum(r["unk"] > 0 for r in ma.values()), sum(r["unk"] for r in ma.values())]
    R["midasA_unknown_selected_A_B"] = [sum(None in r["selA_dom"] for r in ma.values()), sum(None in r["selB_dom"] for r in ma.values())]
    R["midasA_unknown_selected_both"] = sum((None in r["selA_dom"]) and (None in r["selB_dom"]) for r in ma.values())
    R["midasB_bacteria_decision_Archaea"] = sum(1 for r in rows.values() if r["md"] == "Bacteria" and r["dom"] == "Archaea")
    # identity bands (unfiltered best identity)
    vals = [r["biA"] for r in rows.values() if r["biA"] is not None]; w = [r["ra"] for r in rows.values() if r["biA"] is not None]
    R["bi_n_none"] = sum(r["biA"] is None for r in rows.values())
    R["bi_median"] = st.median(vals); R["bands"] = bands(vals); R["bands_w"] = bands(vals, w)
    mv = [r["biA"] for r in ma.values() if r["biA"] is not None]; mw = [r["ra"] for r in ma.values() if r["biA"] is not None]
    R["midasA_bands"] = bands(mv); R["midasA_bands_w"] = bands(mv, mw)
    # dropped hits from MiDAS-Archaea ASVs: organisms
    R["midasA_dropped_orgs"] = dict(Counter(h["organism"] for k in ma for h in B[k]["domain_filter"]["dropped_hits"]).most_common(12))
    res[dep] = R
# benchmark bands from stage-1 bi_before
import pandas as pd
Bn = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2")
sel = {}
for f in range(5):
    sel.update(json.load(gzip.open(os.path.join(Bn, "sel", "d100", f"f{f}.json.gz")))["queries"])
bv = [q["bi_before"] for q in sel.values() if q["bi_before"] is not None]
res["bench"] = {"n_queries": len(sel), "n_bi": len(bv), "median": st.median(bv), "bands": bands(bv)}
df = pd.read_parquet(os.path.join(Bn, "out", "cells_joined_d100.parquet"), columns=["md5", "domain"])
av = [sel[m]["bi_before"] for m in df[df.domain == "Archaea"].md5 if sel[m]["bi_before"] is not None]
res["bench"]["archaeal_cells_n"] = len(av); res["bench"]["archaeal_median"] = st.median(av); res["bench"]["archaeal_bands"] = bands(av)
res["bench"]["archaeal_0865_090_pct"] = round(100 * sum(0.865 <= x < 0.90 for x in av) / len(av), 2)
json.dump(res, open(os.path.join(S, "s9_deploy.json"), "w"), indent=1, default=str)
for dep in ("codif", "emilykin"):
    for k, v in res[dep].items():
        print(dep, k, json.dumps(v, default=str)[:900])
print("bench", res["bench"])
