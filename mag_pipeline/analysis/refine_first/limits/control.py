#!/usr/bin/env python
"""Is a rescue just deletion? For every bin a variant turns to pass and the baseline replay does not, remove as many bp of randomly drawn contigs from the
baseline's version (3 seeds) and score that.   usage: control.py TAG VARIANT [VARIANT ...]   -> <OUT>/sim/TAG.control.tsv"""
import zlib
from concurrent.futures import ProcessPoolExecutor
from sim import *
from eval_sim import load_tags


def one(a):
    v, st, m, bk, vk = a; b = base(st, m); L = dict(zip(b["names"], b["L"])); need = sum(L[c] for c in bk - vk); out = []
    for s in range(3):
        rng = np.random.default_rng([zlib.crc32(m.encode()), s]); q = sorted(bk); rng.shuffle(q); t, bp = set(), 0
        for c in q:
            if bp >= need: break
            if bp + L[c] <= need * 1.1 + 1000: t.add(c); bp += L[c]
        k = bk - t; g = gunc(prep(st, m), k, int(b["called"][np.isin(b["nm"].astype(str), list(k))].sum()))[0]; c, ko, _ = subset(b["o"], k); out.append((v, st, m, s, need, bp, g["gpass"], g["css"], key(m, k), c[["cds", "aalen", *AAS]].sum().to_frame().T, ko[["gene", "ko"]]))
    return out


if __name__ == "__main__":
    tag, vs = sys.argv[1], sys.argv[2:]; x, K = load_tags([tag]); p = set(map(tuple, x[(x.variant == "prod") & x.keep1][["set", "mag"]].values)); J = [(r.variant, r.set, r.mag, K[("prod", r.set, r.mag)], K[(r.variant, r.set, r.mag)]) for r in x[x.variant.isin(vs) & x.keep1].itertuples() if (r.set, r.mag) not in p]
    with ProcessPoolExecutor(int(os.environ.get("CP", 7))) as ex: R = [r for y in ex.map(one, J, chunksize=2) for r in y]
    q = cm2([(f"{i}", r[-2], r[-1]) for i, r in enumerate(R)], int(os.environ.get("CP", 7))); d = pd.DataFrame([r[:8] for r in R], columns=["variant", "set", "mag", "seed", "need", "bp", "gpass", "css"]); d["comp"], d["cont"] = [comp((g, s), m) for g, s, m in zip(q.comp_g, q.comp_s, q.model)], q.cont.values
    d["keep"] = [keeps(a, b, c) for a, b, c in zip(d.comp, d.cont, d.gpass)]; d.to_csv(f"{OUT}/sim/{tag}.control.tsv", sep="\t", index=False); print(d.groupby("variant").agg(bins=("mag", "nunique"), random_pass=("keep", "mean"), removed=("bp", "sum"), wanted=("need", "sum")).to_string()); print("CONTROL DONE")
