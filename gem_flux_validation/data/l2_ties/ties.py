import sys, os, json, glob, random, collections, multiprocessing as mp, numpy as np, gzip
sys.path.insert(0, "/home/freiburger/Documents/prFBA/gem_flux_validation/scripts")
import p10k_l2 as L, p10k_l2_partial as P
def ties(path):
    r = P.rules(path)
    if r is None: return None
    ids, x, _ = r; e, f, l = x["even"], x["far"], x["led"]; d = np.abs(e - f); k = d > 1e-3 * np.abs(e).max() * 1e-2 + 1e-4
    act = (np.abs(e) > 1e-6) | (np.abs(f) > 1e-6); g = P.genes(path)
    from score import ruzicka
    return dict(u=os.path.basename(path)[:-8], tied=[(ids[i], float(e[i]), float(f[i]), ids[i] in g) for i in np.where(k)[0]], n_active=int(act.sum()), moved=float(d.sum() / np.abs(e).sum()),
        n_even=int((np.abs(e) > 1e-6).sum()), n_far=int((np.abs(f) > 1e-6).sum()), rz=ruzicka(L.internal(ids, e), L.internal(ids, f)))
if __name__ == "__main__":
    fs = sorted(glob.glob(P.TRIAL + "/*.json.gz")); random.Random(7).shuffle(fs)
    with mp.get_context("spawn").Pool(16, initializer=L._init) as pool: R = [r for r in pool.map(ties, fs[:120], chunksize=2) if r]
    q = lambda v: [round(float(a), 3) for a in np.quantile(v, (0, .25, .5, .75, 1))]
    print(len(R), "models. reactions whose flux depends on the tie:", q([len(r["tied"]) for r in R]), "of active", q([r["n_active"] for r in R]))
    print("share of total flux that can move:", q([r["moved"] for r in R]), " active reactions even / concentrated:", q([r["n_even"] for r in R]), q([r["n_far"] for r in R]), " agreement even-far", q([r["rz"] for r in R]))
    n = collections.Counter(); w = collections.Counter(); both = collections.Counter()
    for r in R:
        for i, a, b, g in r["tied"]: n[i] += 1; w[i] += abs(a - b); both["gene" if g else ("exchange/other" if not i.startswith("rxn") else "no gene")] += 1
    print(dict(both))
    db = {}
    for f in glob.glob("/home/freiburger/Documents/ModelSEEDDatabase-e8446e3e/Biochemistry/reaction_*.json"):
        for x in json.load(open(f)): db[x["id"]] = x
    for i, c in n.most_common(34): x = db.get(i[:8], {}); print(f"{100*c/len(R):4.0f}% mean move {w[i]/c:7.2f} {i:14s} {x.get('name','')[:38]:38s} {x.get('definition','')[:120]}")
