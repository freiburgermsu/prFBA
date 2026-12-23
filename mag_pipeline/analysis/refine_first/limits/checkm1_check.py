#!/usr/bin/env python
"""CheckM1 as a second opinion on the rescued bins (its own Pfam/TIGRFAM markers and lineage sets; the marker channel uses CheckM2's KO calls, so CheckM2's fall in
contamination is partly built in). A seeded sample of --n bins that s2n_p turns to pass and production's rule does not, three versions each: production's
(replay), the variant's, and production's minus as much randomly drawn DNA (control.py's seed 0).   usage: checkm1_check.py [--n 50] [--threads 4]
-> <OUT>/checkm1/{in,run}, <OUT>/checkm1.tsv"""
import argparse, zlib
from sim import *
from eval_sim import load_tags
from lim_store import fasta

if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("--n", type=int, default=50); p.add_argument("--threads", type=int, default=4); p.add_argument("--variant", default="s2n_p"); p.add_argument("--markers", action="store_true"); a = p.parse_args(); W = f"{OUT}/checkm1"; os.makedirs(f"{W}/in", exist_ok=True)
    x, K = load_tags(["fail4"]); b = x[x.variant == "prod"].set_index("mag"); v = x[x.variant == a.variant].set_index("mag"); c = v[v.keep1 & ~b.keep1.reindex(v.index)].sample(a.n, random_state=20261222); run = summary().query("set == 'prod'").set_index("mag").run
    for m in c.index:
        s = {n.split("|", 1)[1]: q for n, q in fasta(f"{run[m]}/iter0/bins/{m}.fa")}; k0, k1 = K[("prod", "prod", m)], K[(a.variant, "prod", m)]; need = sum(len(s[q]) for q in k0 - k1); rng = np.random.default_rng([zlib.crc32(m.encode()), 0]); o = sorted(k0); rng.shuffle(o); t, bp = set(), 0
        for q in o:
            if bp >= need: break
            if bp + len(s[q]) <= need * 1.1 + 1000: t.add(q); bp += len(s[q])
        for tag, k in (("before", k0), ("after", k1), ("random", k0 - t)):
            with open(f"{W}/in/{m}@{tag}.fa", "w") as fh: fh.writelines(f">{q}\n{s[q]}\n" for q in s if q in k)
    audit(); from mag_pipeline import qc as Q
    if a.markers:      # tree placement done (run/out/lineage.ms): only the marker search and qa, with more threads
        Q.run_checkm1_markers(f"{W}/in", f"{W}/run/out/lineage.ms", f"{W}/run2", threads=a.threads); os.replace(f"{W}/run2/qa.tsv", f"{W}/run/qa.tsv")
    if not os.path.exists(f"{W}/run/qa.tsv"): Q.run_checkm1(f"{W}/in", f"{W}/run", threads=a.threads, pplacer_threads=1)
    q = Q.parse_checkm1(f"{W}/run/qa.tsv"); r = pd.DataFrame([dict(mag=k.split("@")[0], tag=k.split("@")[1], **z) for k, z in q.items()]); r = r.pivot(index="mag", columns="tag", values=["completeness", "contamination"]); r.columns = [f"{i}_{j}" for i, j in r.columns]; r["was"] = np.where(b.cont1.reindex(r.index) >= 10, "contamination", "GUNC only"); r.to_csv(f"{OUT}/checkm1.tsv", sep="\t")
    print(r.groupby("was").median(numeric_only=True).T.round(2).to_string()); print("CheckM1 contamination < 10:", {t: int((r[f"contamination_{t}"] < 10).sum()) for t in ("before", "after", "random")}, "of", len(r)); print("CHECKM1 DONE")
