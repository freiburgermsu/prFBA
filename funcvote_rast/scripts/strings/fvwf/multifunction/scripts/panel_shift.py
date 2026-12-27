"""Would splitting change what gem_flux_validation (panel 10k) concludes? Gene-backed template reactions of truth and arms from the SAME stored
function sets, whole vs split: Jaccard(truth, arm). Set arithmetic only (no gapfill, no flux). Cached genome dicts only, no fetch."""
import gzip, json, os, random, sys, statistics as st, multiprocessing as mp
from collections import defaultdict
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); import common as C, census
D = C.DOCS + "/prFBA/gem_flux_validation/data/panel10k/"; GC = C.DOCS + "/prFBA/bvbrc_cache/kbase_genome_cache/"; sys.path.insert(0, C.DOCS + "/prFBA")
ARMS = ("s16_fl_excl", "s16_v4_excl", "s16_fl_gmask", "s16_v4_gmask", "mag_c100_excl")


def fset(u):
    if u.get("fnset"): return {f for f in gzip.open(D + u["fnset"], "rt").read().split("\n") if f}
    import build_synthetic_genomes as B; o = set()
    for g in u["reps"]:
        if not os.path.exists(GC + g + ".json"): return None
        for f in B.load_source_genome(GC + g + ".json")["features"]: o.update(x for x in f["functions"] if x)
    return o


def one(j):
    g, tk, us = j; r = {}
    for k, u in us.items():
        F = fset(u)
        if F is None: continue
        r[k] = {v: census.rx(C.variant(F, v), MAPS[tk]) for v in ("whole", "split")}
    if "truth" not in r: return None
    jac = lambda a, b: len(a & b) / len(a | b)
    return dict(g=g, rows=[(k, *(jac(r["truth"][v], r[k][v]) for v in ("whole", "split")), *(len(r[k][v]) for v in ("whole", "split"))) for k in r if k != "truth"], truth=[len(r["truth"][v]) for v in ("whole", "split")])


if __name__ == "__main__":
    U, V = json.load(open(D + "units.json")), json.load(open(D + "units_vote.json")); by = defaultdict(dict)
    for tag, X in (("union", U), ("vote", V)):
        for u in X.values():
            for g, a in u["cells"]:
                if a == "truth": by[g]["truth"] = u; by[g]["_t"] = u["template"]
                elif a in ARMS: by[g][f"{a}|{tag}"] = u
    G = sorted(g for g in by if "truth" in by[g] and len(by[g]) > 8); random.Random(1729).shuffle(G); G = G[:int(sys.argv[1])]; J = [(g, by[g]["_t"], {k: v for k, v in by[g].items() if k != "_t"}) for g in G]; MAPS = {k: census.role_map(k) for k in census.TN}
    with mp.get_context("fork").Pool(8) as P: R = [r for r in P.imap_unordered(one, J, chunksize=8) if r]
    T = defaultdict(list); [T[k].append((g_["g"], a, b)) for g_ in R for k, a, b, _, _ in g_["rows"]]; out = {"organisms": len(R), "truth_rxn_median": [st.median(r["truth"][i] for r in R) for i in (0, 1)], "arms": {}}
    rng = np.random.default_rng(1729)
    ci = lambda x: [round(float(q), 5) for q in np.percentile(np.asarray(x)[rng.integers(0, len(x), (2000, len(x)))].mean(1), [2.5, 97.5])]
    for k in sorted(T): a, b = np.array([x[1] for x in T[k]]), np.array([x[2] for x in T[k]]); out["arms"][k] = dict(n=len(a), J_whole=round(float(a.mean()), 4), J_split=round(float(b.mean()), 4), diff=round(float((b - a).mean()), 5), ci=ci(b - a))
    P_ = {k: {x[0]: x[1:] for x in v} for k, v in T.items()}; out["contrasts"] = {}
    for n, a, b in [("vote-union FL excl", "s16_fl_excl|vote", "s16_fl_excl|union"), ("vote-union V4 excl", "s16_v4_excl|vote", "s16_v4_excl|union"), ("vote-union V4 gmask", "s16_v4_gmask|vote", "s16_v4_gmask|union"), ("FL-V4 excl vote", "s16_fl_excl|vote", "s16_v4_excl|vote"), ("MAG-V4 excl union", "mag_c100_excl|union", "s16_v4_excl|union")]:
        if a in P_ and b in P_: g = sorted(set(P_[a]) & set(P_[b])); d = [np.array([P_[a][x][i] - P_[b][x][i] for x in g]) for i in (0, 1)]; out["contrasts"][n] = dict(n=len(g), whole=[round(float(d[0].mean()), 5), ci(d[0])], split=[round(float(d[1].mean()), 5), ci(d[1])])
    json.dump(out, open(C.O + "/out/panel_shift.json", "w"), indent=1); print(json.dumps(out, indent=1))
