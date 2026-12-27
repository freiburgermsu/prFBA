"""Of the parts rescued by splitting, how many still win if '; ' strings are left whole? Upper-bound approximation: sums the form weights (relatives
carrying two forms are counted twice, capped at q)."""
import os, pickle, sys, json; from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import common as C
D = pickle.load(open(C.O + "/out/vote.pkl", "rb")); NP, NW, RX = D["nameP"], D["nameW"], D["rx"]; memo = {}
def sa(i):
    if i not in memo: memo[i] = {C.norm(p) for p in C.parts(NW[i], C.R_SA)}
    return memo[i]
n = Counter()
for r in D["R"]:
    for j, q, f in r["det"]:
        k = C.norm(NP[j]); w = min(q, sum(b for i, b in f if k in sa(i))); n["rescued"] += 1; n["model_role"] += bool(RX[j]); ok = w >= .5 - 1e-3; n["still_wins"] += ok; n["still_wins_model_role"] += ok and bool(RX[j])
json.dump(n, open(C.O + "/out/vote_separator.json", "w")); print(dict(n), n["still_wins"] / n["rescued"], n["still_wins_model_role"] / n["model_role"])
