import json, os, pickle, sys, statistics as st; from collections import Counter, defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import common as C
D = pickle.load(open(C.O + "/out/vote.pkl", "rb")); R, NP, NW, multi, RX = D["R"], D["nameP"], D["nameW"], D["multi"], D["rx"]
grp = [r["grp"] for r in R]; gk, inv = np.unique(grp, return_inverse=True); rng = np.random.default_rng(1729); I = rng.integers(0, len(gk), (2000, len(gk)))
def est(x): x = np.asarray(x, float); a, b = np.bincount(inv, x), np.bincount(inv); v = a[I].sum(1) / b[I].sum(1); return [round(float(x.mean()), 4), *[round(float(q), 4) for q in np.percentile(v, [2.5, 97.5])]]
c = lambda k: [r[k] for r in R]; out = dict(neighbourhoods=len(R), groups=len(gk), n_neighbours_median=st.median(c("n_nb")), hoods_1_neighbour=sum(r["n_nb"] == 1 for r in R))
out["parts_won_by_whole_mean"] = est(c("nA")); out["parts_won_by_split_mean"] = est(c("nB")); out["rescued_mean"] = est(c("nres")); out["rescued_median"] = st.median(c("nres")); out["rescued_quartiles"] = st.quantiles(c("nres"), n=4); out["hoods_with_rescue"] = est([r["nres"] > 0 for r in R]); out["rescued_model_role_mean"] = est(c("nres_t")); out["hoods_with_model_role_rescue"] = est([r["nres_t"] > 0 for r in R])
out["rx_whole_mean"], out["rx_split_mean"], out["rx_gain_mean"], out["rx_gain_median"] = est(c("rxA")), est(c("rxB")), est(c("rx_gain")), st.median(c("rx_gain"))
out["rescued_not_in_PGFam_vote_mean"] = est(c("res_not_cv")); out["rx_gain_also_missing_in_PGFam_vote_mean"] = est(c("rx_res_missing_in_cv"))
o = [x for r in R for x in r["own"]]; out["truth_pairs"] = len(o); tot = sum(r["nres"] * len(r["own"]) for r in R); tt = sum(r["nres_t"] * len(r["own"]) for r in R)
out["rescued_true_share"] = sum(x[1] for x in o) / tot; out["rescued_model_role_true_share"] = sum(x[2] for x in o) / tt; out["rx_gain_true_share"] = sum(x[3] for x in o) / sum(x[4] for x in o)
out["rescued_not_in_CV_share"] = sum(c("res_not_cv")) / sum(c("nres"))
# how the rescued part was written among the relatives
kind = Counter(); cnt, gr, ex = Counter(), defaultdict(set), defaultdict(list)
for r in R:
    for j, q, forms in r["det"]:
        alone = any(not multi[i] for i, _ in forms); comb = [i for i, _ in forms if multi[i]]
        kind["alone in some relatives, combined in others" if alone and comb else "always combined, in different strings" if comb else "spelling"] += 1
        cnt[j] += 1; gr[j].add(r["grp"]); ex[j].append((r["md5"], q, forms))
s = sum(kind.values()); out["how_written"] = {k: [v, round(v / s, 3)] for k, v in kind.items()}
json.dump(out, open(C.O + "/out/vote_summary.json", "w"), indent=1); print(json.dumps(out, indent=1))
print("TOP by groups"); top = sorted(cnt, key=lambda j: -len(gr[j]))
for j in top[:60]:
    m = max(ex[j], key=lambda t: (len([1 for _, q in t[2] if q > .1]), -abs(t[1] - 1))); f = Counter()
    for _, _, fo in ex[j]:
        for i, q in fo: f[NW[i]] += q
    print(len(gr[j]), cnt[j], len(RX[j]), "|", NP[j][:110], "| mean q", round(st.mean(e[1] for e in ex[j]), 2), "|", [(a[:130], round(b / cnt[j], 2)) for a, b in f.most_common(4)])
