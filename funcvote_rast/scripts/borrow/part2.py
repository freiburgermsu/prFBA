#!/usr/bin/env python
"""Part 2 of BORROW_PREDECLARE.md (with Amendment 1): is a borrowed genome equally transferable?
sets    per target: own and borrowed PGFam sets and function strings at the frozen gate       -> out/sets.json
vote    swap a voting target's PGFam set for its borrowed set in EC-benchmark neighbourhoods  -> out/vote.tsv
models  GEMs from own / borrowed / decomposed strings, gem_flux_validation's build path        -> out/models.jsonl
score   readouts and the transferable bar                                                      -> out/part2.json
CPU: set arithmetic, Gurobi (no GPU path)."""
import json, os, random, sys, time
import numpy as np, pandas as pd
H0 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H0)
B = os.path.expanduser("~/prfba_funcvote/borrow"); O = os.path.join(B, "out")
DOCS = "/home/freiburger/Documents"; SR = DOCS + "/prFBA/region_validation/shared_reference"; CONS = SR + "/picrust2_matching_review/consensus"
GRAMPOS = {"Bacillota", "Actinomycetota", "Chloroflexota", "Deinococcota", "Thermotogota", "Mycoplasmatota"}
VARIANTS = ("own", "borrowed", "missed_only", "wrong_only", "species", "genus")


def jac(a, b):
    a, b = set(a), set(b); return len(a & b) / len(a | b) if a | b else 1.0


def stage_sets(a):
    import evaluate as E
    g = json.load(open(os.path.join(O, "gate.json"))); I, C = g["I"], g["C"]; RI, norm = E.role_index(); out = {}
    for f in ("sample.json", "sample_vote.json"):
        for r in json.load(open(os.path.join(B, "data", f))):
            if r["split"] == "calibrate": continue
            if not os.path.exists(os.path.join(B, "data", "hits", r["target"] + ".parquet")): continue      # voting targets still being matched: stage re-run later
            T, J, H = E.load_target(r, RI, norm); d = {"split": r["split"], "mag": r["mag"], "lineage": r["lineage"]}
            nn = lambda s: sorted({x for x in s if isinstance(x, str) and x})
            d["own_pg"], d["own_fn"] = nn(T.t_pg), nn(T.t_fn)
            for name, cl in (("borrowed", "all"), ("species", "species"), ("genus", "genus")):
                X = E.join(J, E.borrow(H, E.ARMS[cl], I, C)); b = X[X.b_pg.notna()]
                d[name + "_pg"], d[name + "_fn"] = nn(b.b_pg), nn(b.b_fn)
                if name == "borrowed":
                    got = set(b.tid.dropna()); m = T.tid.isin(got)
                    d["missed_only_fn"], d["missed_only_pg"] = nn(T[m].t_fn), nn(T[m].t_pg)
                    d["wrong_only_fn"], d["wrong_only_pg"] = nn(list(b.b_fn) + list(T[~m].t_fn)), nn(list(b.b_pg) + list(T[~m].t_pg))
            out[r["target"]] = d
    json.dump(out, open(os.path.join(O, "sets.json"), "w")); print("sets", len(out))


def stage_vote(a):
    import orjson
    sys.path.insert(0, CONS); import ec_run as E
    D = {t: d for t, d in json.load(open(os.path.join(O, "sets.json"))).items()}
    E.load_shared(); G, PE = E.G, E.PE; sets, vocab = G["sets"], G["vocab"]; ix = {p: i for i, p in enumerate(vocab)}
    T = [t for t in D if t in sets]; enc, out_vocab = {}, {}
    for t in T:
        for k in ("own_pg", "borrowed_pg", "missed_only_pg", "wrong_only_pg", "species_pg", "genus_pg"):
            enc[t, k] = np.array(sorted(ix[p] for p in D[t][k] if p in ix), dtype=sets[t].dtype); out_vocab[t, k] = sum(p not in ix for p in D[t][k])
    want, rows, rng = set(T), [], random.Random(1729); cand = {t: [] for t in T}; keepnb = {}
    sc = pd.read_csv(os.path.join(CONS, "work", "ec", "ec_scored_cells.csv.gz"), usecols=["amplicon", "md5", "fold", "src", "abstained"], dtype={"src": str}); sc = sc[sc.abstained.astype(int) == 0]
    for fold in range(5):
        hits = orjson.loads(open(os.path.join(E.P.D, "prfba", f"f{fold:02d}_d100", "hits", "asv_top20_alignment_hits.json"), "rb").read())
        pr = orjson.loads(open(os.path.join(E.P.D, "prfba", f"f{fold:02d}_d100", "predictions.json"), "rb").read())["pred"]["exact_tie"]
        s = sc[sc.fold == fold].drop_duplicates("md5")
        for md5, src in zip(s.md5, s.src):
            rec = hits.get(md5)
            if rec is None or not (want & {str(h["genome_id"]) for h in rec["top20"]}): continue
            nb = PE.neighbours_from_hits(rec, reps=(pr.get(md5) or {}).get("reps") or [], dedup="species", reps_first=False, info={})
            nb = [(g, w) for g, w in nb if g in sets and len(sets[g])]
            for t in want & {g for g, _ in nb}:
                cand[t].append((fold, md5, src)); keepnb[fold, md5] = nb
        del hits, pr
    thr, fam_ec = E.THR, G["fam_ec"]; empty = np.zeros(0, dtype=np.int32)
    f1 = lambda p, t: 2 * E.nint(t, p) / (len(p) + len(t)) if len(p) + len(t) else 1.0
    for t in T:
        cs = sorted(cand[t]); rng.shuffle(cs)
        for fold, md5, src in cs[:20]:
            nb = keepnb[fold, md5]; w = np.array([x for _, x in nb], float); truth = G["g_ec"].get(src, empty); res = {}
            for k in ("own_pg", "borrowed_pg", "missed_only_pg", "wrong_only_pg", "species_pg", "genus_pg"):
                h = E.Hood([enc[t, k] if g == t else sets[g] for g, _ in nb]); res[k] = h.u[h.q(w) >= thr]
            own = res["own_pg"]; wt = w[[g for g, _ in nb].index(t)] / w.sum(); eo = f1(E.csr_union(*fam_ec, own), truth)
            r = dict(target=t, split=D[t]["split"], mag=D[t]["mag"], fold=fold, md5=md5, n_nbrs=len(nb), target_weight=wt, n_own=len(own))
            for k in res:
                if k == "own_pg": continue
                n = k[:-3]; r[f"jac_{n}"] = E.nint(own, res[k]) / max(1, len(np.union1d(own, res[k]))); r[f"dF1_{n}"] = f1(E.csr_union(*fam_ec, res[k]), truth) - eo
            rows.append(r)
    pd.DataFrame(rows).to_csv(os.path.join(O, "vote.tsv"), sep="\t", index=False); print("vote targets", len(T), "with cells", len({r["target"] for r in rows}), "cells", len(rows))


def winit():
    sys.path.insert(0, DOCS + "/prFBA/gem_flux_validation/scripts"); import gf_core as G
    G.worker_init(); globals()["GC"] = G


def build(job):
    t, var, fns, tk = job; G = globals()["GC"]; t0 = time.time(); r = dict(target=t, variant=var, n_fn=len(fns), template=tk, status="ok")
    try:
        base, _ = G.build_draft({f: 1.0 for f in fns}, tk, G.safe_id(t, var)); core, gpr = G.rxn_sets(base); r["draft_gpr"] = sorted(gpr); r["draft_n"] = len(core)
        _, _, tests, _ = G.atp_correct(base, tk); ms, _ = G.gapfill_medium("glucose")
        mdl, gf = G.gapfill(base, tk, tests, ms); r["n_gapfilled"], r["gf_error"] = gf["n_new_rxn"], gf["error"]; r["final"] = sorted(G.rxn_sets(mdl)[0])
        bio = G.biolog_vectors(mdl); r["biolog"] = sorted(f"{k}|{m}" for k, v in bio.items() for m, x in v.items() if x > G.GROWTH_THRESH); r["n_media"] = sum(len(v) for v in bio.values())
    except Exception as e:
        r["status"] = f"error {type(e).__name__}: {str(e)[:200]}"
    r["s"] = round(time.time() - t0, 1); return r


def stage_models(a):
    import multiprocessing as mp
    D = json.load(open(os.path.join(O, "sets.json"))); p = os.path.join(O, "models.jsonl"); done = {(x["target"], x["variant"]) for x in map(json.loads, open(p)) if x["status"] == "ok"} if os.path.exists(p) else set()
    J = []
    for t, d in D.items():
        if d["split"] != "validate": continue
        l = d["lineage"].split(";"); ph = l[1][3:].split("_")[0]; tk = "archaea" if l[0].endswith("Archaea") else "grampos" if ph in GRAMPOS else "gramneg"
        J += [(t, v, d[v + "_fn"], tk) for v in VARIANTS if (t, v) not in done and d[v + "_fn"]]
    print(len(J), "models to build", flush=True)
    with mp.get_context("spawn").Pool(a.workers, initializer=winit, maxtasksperchild=6) as P, open(p, "a") as fh:
        for i, r in enumerate(P.imap_unordered(build, J), 1): fh.write(json.dumps(r) + "\n"); fh.flush(); print(i, r["target"], r["variant"], r["status"], r["s"], flush=True)
    print("MODELS DONE", flush=True)


def stage_score(a):
    D = json.load(open(os.path.join(O, "sets.json"))); M = {}
    for x in map(json.loads, open(os.path.join(O, "models.jsonl"))):
        if x["status"] == "ok": M[x["target"], x["variant"]] = x
    rows = []
    for t, d in D.items():
        for v in VARIANTS[1:]:
            own, b = set(d["own_pg"]), set(d[v + "_pg"]); r = dict(target=t, split=d["split"], mag=d["mag"], variant=v, pg_jac=jac(own, b), pg_recovered=len(own & b) / max(1, len(own)), pg_wrong=len(b - own) / max(1, len(b)), fn_jac=jac(d["own_fn"], d[v + "_fn"]))
            o, m = M.get((t, "own")), M.get((t, v))
            if o and m:
                go, gm = set(o["draft_gpr"]), set(m["draft_gpr"]); r.update(draft_jac=jac(go, gm), rxn_lost=len(go - gm), rxn_gained=len(gm - go), n_rxn=len(go), final_jac=jac(o["final"], m["final"]),
                    d_gapfilled=m["n_gapfilled"] - o["n_gapfilled"], biolog_agree=1 - len(set(o["biolog"]) ^ set(m["biolog"])) / o["n_media"], biolog_jac=jac(o["biolog"], m["biolog"]), own_grows=len(o["biolog"]), grows=len(m["biolog"]))
            rows.append(r)
    R = pd.DataFrame(rows); R.to_csv(os.path.join(O, "part2_per_target.tsv"), sep="\t", index=False); V = pd.read_csv(os.path.join(O, "vote.tsv"), sep="\t")
    res = {"sets_models": {}, "vote": {}}; num = [c for c in R.columns if c not in ("target", "split", "mag", "variant")]
    for v, g in R[R.split == "validate"].groupby("variant"): res["sets_models"][v] = {c: dict(median=float(g[c].median()), q1=float(g[c].quantile(.25)), q3=float(g[c].quantile(.75)), min=float(g[c].min()), max=float(g[c].max())) for c in num} | {"n": int(len(g)), "n_models": int(g.draft_jac.notna().sum())}
    for v in ("borrowed", "missed_only", "wrong_only", "species", "genus"):
        pt = V.groupby("target")[[f"jac_{v}", f"dF1_{v}"]].mean(); res["vote"][v] = dict(targets=int(len(pt)), cells=int(len(V)), jac_median_of_targets=float(pt[f"jac_{v}"].median()), jac_min_target=float(pt[f"jac_{v}"].min()), jac_cells_ge_99=float((V[f"jac_{v}"] >= .99).mean()), dF1_mean=float(pt[f"dF1_{v}"].mean()), dF1_worst_cell=float(V[f"dF1_{v}"].min()))
    vb, mb = res["vote"]["borrowed"]["jac_median_of_targets"], res["sets_models"]["borrowed"]["draft_jac"]["median"]; res["verdict"] = {"vote_jac_ge_99": vb >= .99, "draft_jac_ge_99": mb >= .99, "transferable": bool(vb >= .99 and mb >= .99)}
    json.dump(res, open(os.path.join(O, "part2.json"), "w"), indent=1); print(json.dumps(res["verdict"])); print(json.dumps(res["vote"], indent=1)); print(R[R.split == "validate"].groupby("variant")[num].median().round(4).to_string())


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(); ap.add_argument("stage", choices=("sets", "vote", "models", "score")); ap.add_argument("--workers", type=int, default=8); a = ap.parse_args()
    {"sets": stage_sets, "vote": stage_vote, "models": stage_models, "score": stage_score}[a.stage](a)
