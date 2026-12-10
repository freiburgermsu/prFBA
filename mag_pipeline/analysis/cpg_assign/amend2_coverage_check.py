"""Amendment 2, checks after the first write-up (12-09 ~8:20 PM CST): aligned fraction of orphans, seed members and
genome members; MAG targets' genus after the step-1 tier cap; GTDB lineage coverage of REFDB; the references that keep
>= 10 orphans. Run from prFBA-taxfold/: python mag_pipeline/analysis/cpg_assign/amend2_coverage_check.py <common args>"""
import argparse
import collections
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..")))
from mag_pipeline import cpg_algos as G      # noqa: E402
from mag_pipeline import cpg_assign as A     # noqa: E402
from mag_pipeline import taxfold as T        # noqa: E402

R = os.path.dirname(os.path.abspath(__file__))


def main():
    ap = argparse.ArgumentParser()
    for k in ("--run-dir", "--work", "--taxfold-dir", "--cpg-dir", "--cpg-hits-dir", "--exclude-credited-from"):
        ap.add_argument(k, required=True)
    a = ap.parse_args()
    a.out, a.mag_refs = os.path.join(R, "amend2_explain"), "groups"
    ctx = G.Ctx(a, "even")
    _, lin, targets, nonpool, own, tiers = G.fold_inputs(ctx)
    out = {}
    o = pd.read_parquet(os.path.join(R, "amend2_explain", "orphans_V1c_even.parquet"))
    rp = o[o.kind == "read_pair"].copy()
    rp["cov"] = rp.matches / ctx.bp[rp.fid.to_numpy()]
    out["orphan_rp_aligned_fraction_quantiles"] = rp["cov"].quantile([.1, .25, .5, .75]).round(4).to_dict()
    out["orphan_rp_lt_half"] = float((rp["cov"] < 0.5).mean())
    out["orphan_rp_seeded_build"] = [int(rp.seeded.sum()), int(len(rp))]
    rows = []
    for v in ("V0", "V1c", "V1a", "V4", "V5", "V5a"):
        st, sims = G.load_saved_state(ctx, R, v, "even")
        f, t, w = st.cur
        val = A.lookup(sims[0], sims[1], sims[2], f, t, st.nt)
        c = np.isin(t, st.c_rows)
        pair = c & (ctx.kind[f] == "read_pair")
        num = np.bincount(t[c], weights=(w * val)[c], minlength=st.nt)
        den = np.bincount(t[c], weights=(w * ctx.bp[f])[c], minlength=st.nt)
        mass = np.bincount(t[c], weights=w[c], minlength=st.nt)
        live = [r for r in st.c_rows if st.alive[r] and den[r] > 0]
        cov = num[live] / den[live]
        seeds = np.array([st.classes[r] == "seed" for r in live])
        rows.append(dict(variant=v, genomes=len(live), genome_cov_median=float(np.median(cov)),
                         genomes_cov_lt_0_2=int((cov < 0.2).sum()),
                         member_mass_in_them=float(mass[live][cov < 0.2].sum() / mass[live].sum()),
                         member_rp_aligned_median=float(np.median(val[pair] / ctx.bp[f[pair]])),
                         seeds=int(seeds.sum()), seeds_cov_lt_0_2=int((cov[seeds] < 0.2).sum()) if seeds.any() else 0,
                         seed_cov_median=float(np.median(cov[seeds])) if seeds.any() else None))
    out["genome_coverage"] = rows
    pr = o[~o.seeded.astype(bool)].groupby("best_ref").size()
    big = pr[pr >= 10]
    cov_t = pd.read_csv(os.path.join(R, "amend1_V5_even", "cover.tsv"), sep="\t")
    g5 = pd.read_csv(os.path.join(R, "amend1_V5_even", "genomes.tsv"), sep="\t", keep_default_na=False)
    g5["gid"] = g5.genome.str.replace("seed.", "", regex=False)
    out["refs_ge10_remaining"] = dict(n=int(len(big)), picked=int(big.index.isin(cov_t.gid.astype(str)).sum()),
                                      dissolved=dict(collections.Counter(
                                          g5[(g5.cls == "seed") & g5.gid.isin(big.index)].dissolved.astype(str))))
    for name, d in (("pool", targets), ("nonpool", nonpool)):
        has = {m: any(l and l.get("genus") for l in [T.cap_lineage(lin.get(g), tiers.get(m)) for g in refs])
               for m, refs in d.items()}
        out[f"{name}_targets_with_genus_after_cap"] = [int(sum(has.values())), len(has),
                                                       dict(collections.Counter(str(tiers.get(m)) for m in d))]
    voc = [str(x) for x, im in zip(ctx.vocab, ctx.is_mag_col) if not im]
    out["refdb_lineage"] = dict(hit_vocab=len(voc), with_lineage=int(sum(x in lin for x in voc)), lineage_rows=len(lin))
    json.dump(out, open(os.path.join(R, "amend2_explain", "coverage_check.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
