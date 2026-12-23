#!/usr/bin/env python
"""Independent look at what a variant removes from real failing bins beyond the baseline replay, using the same species' passing MAGs of other samples
(siblings.py; best sibling >= 80% complete). Each removed contig is: same = a sibling holds it at an identity no more than 2 points below the median of
the bin's kept contigs; relative = held, but at lower identity (a different strain or species); absent = no sibling holds half of it.
The kept contigs' own 'absent' share is what a genuine genome loses to accessory DNA and incomplete siblings, so the share of removed DNA that is
genuine is estimated as same(removed) / same(kept).   Variant 'prod' gives the same numbers for
production's own removals in these bins.   usage: sib_eval.py TAG[,TAG] VARIANT ..."""
from eval_sim import *
from rescore import load
import numpy as np


def run(tags, vs):
    x, K = load_tags(tags); S = pd.read_csv(f"{OUT}/siblings.tsv", sep="\t"); S = {m: g.set_index("contig") for m, g in S[S.comp_sib >= 80].groupby("mag")}; D = {(r.set, r.mag): r for r in x[x.variant == "prod"].itertuples()}; R = []
    for v in vs:
        for r in x[x.variant == v].itertuples():
            k0, k1 = K[("prod", r.set, r.mag)], K[(v, r.set, r.mag)]
            if v == "prod": k0 = frozenset(load(r.set, r.mag)["contigs"].index)      # production's own removals, from the full bin: the yardstick
            rm = k0 - k1
            if not rm or r.mag not in S: continue
            s = S[r.mag]; kp = s[s.index.isin(k1)]; med = kp.best_id[kp.best_id > 0].median(); q = s[s.index.isin(rm)]; c = lambda z: (z.length[z.best_id >= med - .02].sum(), z.length[(z.best_id > 0) & (z.best_id < med - .02)].sum(), z.length[z.best_id == 0].sum()); a, b = c(q), c(kp); p = D[(r.set, r.mag)]
            R.append(dict(variant=v, mag=r.mag, fail="gunc" if p.cont1 < 10 else "cont", turned=r.keep1 and not p.keep1, same=a[0], relative=a[1], absent=a[2], k_same=b[0], k_relative=b[1], k_absent=b[2]))
    return pd.DataFrame(R)


def summ(g):
    a, b = g[["same", "relative", "absent"]].sum(), g[["k_same", "k_relative", "k_absent"]].sum(); s = a / a.sum(); k = b / b.sum(); return pd.Series(dict(bins=len(g), mbp=a.sum() / 1e6, rm_same=s["same"], rm_relative=s["relative"], rm_absent=s["absent"], keep_same=k["k_same"], keep_relative=k["k_relative"], keep_absent=k["k_absent"], est_foreign=1 - s["same"] / k["k_same"]))


if __name__ == "__main__":
    d = run(sys.argv[1].split(","), sys.argv[2:]); pd.set_option("display.width", 220)
    print(d.groupby("variant", sort=False).apply(summ, include_groups=False).round(3).to_string()); print(d.groupby(["fail", "variant"], sort=False).apply(summ, include_groups=False).round(3).to_string()); print("turned to pass only"); print(d[d.turned].groupby(["variant"], sort=False).apply(summ, include_groups=False).round(3).to_string())
