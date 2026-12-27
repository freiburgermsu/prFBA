#!/usr/bin/env python
"""String-vote pilot (FV_PILOT_RESULT.md). usage: fv_pilot.py run | score. Only in-pilot, answered cells are ever loaded into a score."""
import gzip, json, os, re, sys, time
from collections import defaultdict
import numpy as np, pandas as pd
SR = "/home/freiburger/Documents/prFBA/region_validation/shared_reference"; CONS = SR + "/picrust2_matching_review/consensus"
sys.path[:0] = [CONS, "/home/freiburger/Documents/prFBA/region_validation_d100/picrust2_comparison/scripts"]
FV = os.path.expanduser("~/prfba_funcvote/function_cache/fv1/records"); OUT = os.path.expanduser("~/prfba_funcvote/fv_pilot")
G = {}
ARMS = ("union", "CV", "CV_noF2", "FV_K1", "FV_K1_F2", "FV_K1_CVnbrs", "FV_K2a", "FV_K2b")


def hyp(s): s = s.strip().lower(); return s.endswith("hypothetical protein")
def rec(g):
    p = f"{FV}/{g}.json.gz"; return json.load(gzip.open(p)) if os.path.exists(p) else None


def load(cellset, need):
    import function_maps as FM
    RR, _ = FM.load_templates(); s_ix, S = {}, []; ec_ix, rx_ix, role_ix, k2_ix = {}, {}, {}, {}
    nrm = lambda s: re.sub(r"[\W_]+", "", s.lower())
    def sid(s):
        i = s_ix.get(s)
        if i is None:
            i = s_ix[s] = len(S); parts = [p.strip() for p in FM.split_role(s) if p.strip()]; rx = set()
            for p in parts: rx |= RR.get(FM.convert_to_search_role(p), set())
            S.append((np.array(sorted(ec_ix.setdefault(e, len(ec_ix)) for e in set(FM.EC_RE.findall(s))), np.int32), np.array(sorted(rx_ix.setdefault(r, len(rx_ix)) for r in rx), np.int32), hyp(s),
                      k2_ix.setdefault(nrm(s), len(k2_ix)), np.array(sorted({role_ix.setdefault(nrm(p), len(role_ix)) for p in parts}), np.int32)))
        return i
    gen, fam_ix = {}, {}; k2b_of = {}
    for g in need:
        r = rec(g)
        if r is None: continue
        ids, by, without, withpg = [], defaultdict(list), [], 0
        for s, v in r["fn"].items():
            i = sid(s); ids.append(i)
            if v["pgfams"]:
                for p in v["pgfams"]: by[fam_ix.setdefault(p, len(fam_ix))].append(i)
            else: without.append(i)
        gen[g] = dict(s=np.array(sorted(ids), np.int32), pg=np.array(sorted(fam_ix.setdefault(p, len(fam_ix)) for p in r["pgfams_all"]), np.int32), by={k: tuple(v) for k, v in by.items()}, no=np.array(sorted(without), np.int32),
                      share=1 - len(without) / max(1, len(ids)))
        gen[g]["k2a"] = np.unique(np.array([S[i][3] for i in ids], np.int32)); gen[g]["k2b"] = np.unique(np.concatenate([S[i][4] for i in ids])) if ids else np.zeros(0, np.int32)
    # role -> ec / reactions, for K2b content (roles parsed on their own)
    inv = {i: s for s, i in role_ix.items()}; rec_ec, rec_rx = [None] * len(role_ix), [None] * len(role_ix)
    seen = set()
    for s in s_ix:
        for p in (q.strip() for q in FM.split_role(s) if q.strip()):
            j = role_ix[nrm(p)]
            if j in seen: continue
            seen.add(j); rec_ec[j] = np.array(sorted(ec_ix.setdefault(e, len(ec_ix)) for e in set(FM.EC_RE.findall(p))), np.int32); rec_rx[j] = np.array(sorted(rx_ix.setdefault(r, len(rx_ix)) for r in RR.get(FM.convert_to_search_role(p), set())), np.int32)
    k2a_str = {}
    for s, i in s_ix.items(): k2a_str.setdefault(S[i][3], i)
    G.update(gen=gen, S=S, role_ec=rec_ec, role_rx=rec_rx, k2a_str=k2a_str, fam_ix=fam_ix, names=list(s_ix), ec_n=len(ec_ix))


def uni(L): L = [x for x in L if len(x)]; return np.unique(np.concatenate(L)) if L else np.zeros(0, np.int32)
def f1(p, t): n = len(p) + len(t); return 2 * len(np.intersect1d(p, t, assume_unique=True)) / n if n else 1.0
def vote(arrs, w):
    if not arrs: return np.zeros(0, np.int32)
    c = np.concatenate(arrs); u, inv = np.unique(c, return_inverse=True); return u[np.bincount(inv, weights=w[np.repeat(np.arange(len(arrs)), [len(a) for a in arrs])]) / w.sum() >= .5 - 1e-12]


def one(job):
    md5, src, nb, reps, extra = job; gen, S = G["gen"], G["S"]; T = gen.get(src)
    if T is None: return None
    nb = [(g, w) for g, w in nb if g in gen]; kv = [(g, w) for g, w in nb if len(gen[g]["s"])]; kc = [(g, w) for g, w in nb if len(gen[g]["pg"])]; reps = [r for r in reps if r in gen]
    wv, wc = np.array([w for _, w in kv], float), np.array([w for _, w in kc], float); f2 = uni([gen[r]["no"] for r in reps]); P = {}
    P["union"] = uni([gen[r]["s"] for r in reps]); vf = vote([gen[g]["pg"] for g, _ in kc], wc); order = sorted(range(len(kc)), key=lambda j: -kc[j][1]); don = []
    vs = {int(x) for x in vf}; left = dict.fromkeys(vs, 0)
    for j in order:
        if not left: break
        by = gen[kc[j][0]]["by"]
        for p in [p for p in left if p in by]: don.extend(by[p]); del left[p]
    don = np.unique(np.array(don, np.int32)) if don else np.zeros(0, np.int32); P["CV_noF2"] = don; P["CV"] = np.union1d(don, f2)
    P["FV_K1"] = vote([gen[g]["s"] for g, _ in kv], wv); P["FV_K1_F2"] = np.union1d(P["FV_K1"], f2); P["FV_K1_CVnbrs"] = vote([gen[g]["s"] for g, _ in kc], wc)
    P["FV_K2a"] = np.unique(np.array([G["k2a_str"][int(k)] for k in vote([gen[g]["k2a"] for g, _ in kv], wv)], np.int32)); k2b = vote([gen[g]["k2b"] for g, _ in kv], wv)
    te, tr, tn = uni([S[i][0] for i in T["s"]]), uni([S[i][1] for i in T["s"]]), np.array([i for i in T["s"] if not S[i][2]], np.int32)
    r = dict(md5=md5, src=src, n_nb=len(nb), n_kv=len(kv), n_kc=len(kc), readmitted_w=float(1 - wc.sum() / wv.sum()) if len(wv) else 0.0, pg_share=float(np.average([gen[g]["share"] for g, _ in kv], weights=wv)) if kv else np.nan, vf=len(vf), **extra)
    for a, x in P.items(): r[f"ec_{a}"], r[f"rx_{a}"], r[f"fn_{a}"], r[f"n_{a}"] = f1(uni([S[i][0] for i in x]), te), f1(uni([S[i][1] for i in x]), tr), f1(np.array([i for i in x if not S[i][2]], np.int32), tn), len(x)
    r["ec_FV_K2b"], r["rx_FV_K2b"], r["n_FV_K2b"], r["fn_FV_K2b"] = f1(uni([G["role_ec"][k] for k in k2b]), te), f1(uni([G["role_rx"][k] for k in k2b]), tr), len(k2b), np.nan
    for a in ("CV", "FV_K1"): e = uni([S[i][0] for i in P[a]]); k = len(np.intersect1d(e, te)); r[f"ecP_{a}"], r[f"ecR_{a}"] = k / max(1, len(e)), k / max(1, len(te)); e = uni([S[i][1] for i in P[a]]); k = len(np.intersect1d(e, tr)); r[f"rxP_{a}"], r[f"rxR_{a}"] = k / max(1, len(e)), k / max(1, len(tr))
    old = G["old"]; ko = [(g, w) for g, w in job[2] if g in old and len(old[g])]; vo = vote([old[g] for g, _ in ko], np.array([w for _, w in ko], float))
    r["same_sets"] = [g for g, _ in ko] == [g for g, _ in kc] and all(np.array_equal(old[g], gen[g]["pg"]) for g, _ in kc); r["same_vote"] = np.array_equal(vo, vf); return r


def run():
    import orjson, ec_run as E, multiprocessing as mp
    PE = E.PE; d = pd.read_csv(CONS + "/work/ec/ec_scored_cells.csv.gz", usecols=["amplicon", "md5", "fold", "group_id", "src", "abstained"], dtype={"src": str, "group_id": str}); pg = set(json.load(open(OUT + "/pilot_groups.json"))); d = d[d.group_id.isin(pg) & (d.abstained.astype(int) == 0)]
    print("in-pilot answered cells", len(d), "groups", d.group_id.nunique()); jobs, need = [], set(d.src)
    for fold in range(5):
        x = d[d.fold == fold]
        if not len(x): continue
        hits = orjson.loads(open(os.path.join(E.P.D, "prfba", f"f{fold:02d}_d100", "hits", "asv_top20_alignment_hits.json"), "rb").read()); pr = orjson.loads(open(os.path.join(E.P.D, "prfba", f"f{fold:02d}_d100", "predictions.json"), "rb").read())["pred"]["exact_tie"]
        for md5, g in x.groupby("md5"):
            reps = [str(r) for r in (pr.get(md5) or {}).get("reps") or []]; nb = [(str(a), float(b)) for a, b in PE.neighbours_from_hits(hits[md5], reps=reps, dedup="species", reps_first=False, info={})]; need |= {a for a, _ in nb} | set(reps)
            for s, h in g.groupby("src"): jobs.append((md5, s, nb, reps, dict(fold=fold, group_id=h.group_id.iloc[0], n_cells=len(h))))
        del hits, pr; print("fold", fold, len(jobs), time.strftime("%T"), flush=True)
    load(None, sorted(need)); miss = [g for g in need if g not in G["gen"]]; print("genomes needed", len(need), "not in the store", len(miss), miss[:5], time.strftime("%T"), flush=True)
    # control: the snapshot's PGFam vote against the 12-11 sets (the benchmark's own, which reproduce its tp_CV / np_CV)
    E.load_shared(); V = np.array([G["fam_ix"].setdefault(p, len(G["fam_ix"])) for p in E.G["vocab"]], np.int32); G["old"] = {g: np.sort(V[E.G["sets"][g]]) for g in need if g in E.G["sets"]}
    with mp.get_context("fork").Pool(24) as P: R = [r for r in P.imap_unordered(one, jobs, chunksize=64) if r]
    R = pd.DataFrame(R); print("control: neighbourhoods with unchanged PGFam sets", int(R.same_sets.sum()), "same vote there", int((R.same_vote & R.same_sets).sum()), "| all", len(R), "same vote", int(R.same_vote.sum())); R.to_parquet(OUT + "/cells.parquet"); print("scored (query, organism) pairs", len(R), "cells", int(R.n_cells.sum()), time.strftime("%T"))


def score():
    R = pd.read_parquet(OUT + "/cells.parquet"); w = R.n_cells.to_numpy(float); gk, inv = np.unique(R.group_id, return_inverse=True); rng = np.random.default_rng(1729); I = rng.integers(0, len(gk), (2000, len(gk))); out = {}
    def est(x, mask=None):
        m = np.ones(len(R), bool) if mask is None else mask; m = m & ~np.isnan(x); a = np.bincount(inv[m], weights=(x * w)[m], minlength=len(gk)); b = np.bincount(inv[m], weights=w[m], minlength=len(gk)); v = a[I].sum(1) / np.maximum(b[I].sum(1), 1e-9); return [round(float(a.sum() / b.sum()), 5), round(float(np.percentile(v, 2.5)), 5), round(float(np.percentile(v, 97.5)), 5)]
    for k in ("ec", "rx", "fn"):
        for a in ARMS:
            if R[f"{k}_{a}"].notna().any(): out[f"{k}|{a}"] = dict(mean=est(R[f"{k}_{a}"].to_numpy()), minus_CV=est((R[f"{k}_{a}"] - R[f"{k}_CV"]).to_numpy()))
    q = pd.qcut(R.pg_share, 3, labels=["low", "mid", "high"]); out["pg_share_cuts"] = [float(x) for x in R.pg_share.quantile([0, 1/3, 2/3, 1])]
    for l in ("low", "mid", "high"): out[f"by_share|{l}"] = {f"{k}|{a}": est((R[f"{k}_{a}"] - R[f"{k}_CV"]).to_numpy(), (q == l).to_numpy()) for k in ("ec", "rx") for a in ("FV_K1", "FV_K2b")}
    out["prec_recall"] = {c: est(R[c].to_numpy())[0] for c in R.columns if re.match(r"(ec|rx)[PR]_", c)}; out["sizes_median"] = {a: float(R[f"n_{a}"].median()) for a in ARMS}; out["readmitted_weight_mean"] = est(R.readmitted_w.to_numpy())[0]; out["cells"], out["pairs"], out["groups"] = int(w.sum()), len(R), len(gk)
    json.dump(out, open(OUT + "/summary.json", "w"), indent=1)
    for k, v in out.items(): print(k, json.dumps(v))


if __name__ == "__main__": {"run": run, "score": score}[sys.argv[1]]()
