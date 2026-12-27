import sys, os, json, glob, random, collections, multiprocessing as mp, numpy as np, gzip
sys.path.insert(0, "/home/freiburger/Documents/prFBA/gem_flux_validation/scripts"); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p10k_l2 as L, p10k_l2_partial as P
from ties import ties
NAD = {"cpd00006": "cpd00003", "cpd00005": "cpd00004"}
TRI = {"cpd00002","cpd00038","cpd00052","cpd00062","cpd00115","cpd00241","cpd00356","cpd00357","cpd00068"}; DI = {"cpd00008","cpd00031","cpd00096","cpd00014","cpd00177","cpd00295","cpd00533","cpd00297","cpd00090"}
Q = {"cpd15560","cpd15500","cpd15352"}; QH = {"cpd15561","cpd15499","cpd15353"}
def norm(mets, kinds):
    out = collections.Counter()
    for m, k in mets.items():
        c, comp = m.rsplit("_", 1)
        if c == "cpd00067": continue
        if "nad" in kinds: c = NAD.get(c, c)
        if "ntp" in kinds: c = "NTP" if c in TRI else "NDP" if c in DI else c
        if "q" in kinds: c = "Q" if c in Q else "QH2" if c in QH else c
        out[c, comp] += k
    v = tuple(sorted((a, round(b, 6)) for a, b in out.items() if abs(b) > 1e-9)); return min(v, tuple((a, -b) for a, b in v))
def one(path):
    r = ties(path)
    if r is None: return None
    d = {x["id"]: x for x in json.load(gzip.open(path))["reactions"]}; t = {i: abs(a - b) for i, a, b, g in r["tied"] if i in d and i.startswith("rxn")}
    res = collections.Counter(); left = set(t); share = 0; tot = sum(t.values())
    G = {i: set(d[i].get("gene_reaction_rule", "").replace("(", " ").replace(")", " ").replace(" or ", " ").replace(" and ", " ").split()) for i in t}
    for kind, lab in ((("nad",), "NADH / NADPH twin"), (("ntp",), "ATP / other nucleotide twin"), (("q",), "quinone twin")):
        groups = collections.defaultdict(list)
        for i in left: groups[norm(d[i]["metabolites"], kind)].append(i)
        for ii in groups.values():
            if len(ii) > 1:
                for i in ii: res[lab] += t[i]; left.discard(i); share += t[i] * any(G[i] & G[j] for j in ii if j != i)
    res["other"] = sum(t[i] for i in left)
    return res, tot, share, [(i, t[i]) for i in left]
if __name__ == "__main__":
    fs = sorted(glob.glob(P.TRIAL + "/*.json.gz")); random.Random(7).shuffle(fs)
    with mp.get_context("spawn").Pool(16, initializer=L._init) as pool: R = [r for r in pool.map(one, fs[:200], chunksize=2) if r]
    T = sum(r[1] for r in R); c = collections.Counter(); [c.update(r[0]) for r in R]; tw = T - c["other"]
    print(len(R), "models; share of the tied flux:", {k: f"{100*v/T:.0f}%" for k, v in c.most_common()}); print("twins whose reactions share a gene:", f"{100*sum(r[2] for r in R)/tw:.0f}% of twin flux")
    per = [1 - r[0]["other"] / r[1] for r in R if r[1] > 0]; print("per model, share that is twins:", [round(float(a), 2) for a in np.quantile(per, (0, .25, .5, .75, 1))])
    o = collections.Counter(); [o.update(dict(r[3])) for r in R]; print("largest others:", [(i, round(v / len(R), 2)) for i, v in o.most_common(14)])
