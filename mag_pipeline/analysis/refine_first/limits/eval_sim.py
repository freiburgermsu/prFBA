#!/usr/bin/env python
"""Table of one or more sim.py runs: per variant, bins turned to pass, completeness and DNA lost, and the sibling check of what was removed beyond the
baseline replay (siblings.py: share of removed bp that the same species' passing MAGs in other samples also hold).   usage: eval_sim.py TAG [TAG ...]"""
from lim_common import *
import pickle
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 60); pd.set_option("display.max_rows", 200)


def load_tags(tags):
    x = pd.concat([pd.read_csv(f"{OUT}/sim/{t}.tsv", sep="\t") for t in tags], ignore_index=True).drop_duplicates(["variant", "set", "mag"]); K = {}
    for t in tags: K.update(pickle.load(open(f"{OUT}/sim/{t}.keep.pkl", "rb")))
    return x, K


def table(x, K, base="prod", sib=True):
    p = x[x.variant == base].set_index(["set", "mag"]); S = pd.read_csv(f"{OUT}/siblings.tsv", sep="\t") if sib and os.path.exists(f"{OUT}/siblings.tsv") else None; S = {m: g.set_index("contig") for m, g in S[S.comp_sib >= 80].groupby("mag")} if S is not None else {}
    R = []
    for v, g in x.groupby("variant", sort=False):
        q = p.loc[list(zip(g.set, g.mag))]; g = g.assign(b_keep=q.keep1.values, b_comp=q.comp1.values, b_cont=q.cont1.values, b_bp=q.bp1.values); new = g[g.keep1 & ~g.b_keep]; lost = g[~g.keep1 & g.b_keep]; ch = g[g.bp1 != g.b_bp]; hit = tot = ka = kt = 0
        for st, m in zip(ch.set, ch.mag):
            if m not in S: continue
            s = S[m]; rm = K[(base, st, m)] - K[(v, st, m)]; z = s[s.index.isin(rm)]; hit += z.length[z.n_hit > 0].sum(); tot += z.length.sum(); y = s[s.index.isin(K[(v, st, m)])]; ka += y.length[y.n_hit > 0].sum(); kt += y.length.sum()
        R.append(dict(variant=v, bins=len(g), passing=int(g.keep1.sum()), new=len(new), lost=len(lost), changed=len(ch), new_hq=int(((new.comp1 >= 90) & (new.cont1 < 5)).sum()), new_comp0=new.comp0.median(), new_comp1=new.comp1.median(), new_cont1=new.cont1.median(), new_bp_removed=(1 - new.bp1 / new.bp0).median(), d_comp=(ch.comp1 - ch.b_comp).mean(), d_cont=(ch.cont1 - ch.b_cont).mean(), d_mbp=(ch.bp1 - ch.b_bp).sum() / 1e6, sib_removed=hit / tot if tot else None, sib_kept=ka / kt if kt else None, sib_mbp=tot / 1e6))
    return pd.DataFrame(R)


if __name__ == "__main__":
    x, K = load_tags(sys.argv[1:]); b = pd.read_csv(f"{OUT}/why_bins.tsv", sep="\t").set_index("mag") if os.path.exists(f"{OUT}/why_bins.tsv") else None
    print(table(x, K).round(3).to_string(index=False)); n = x[x.keep1]
    if b is not None: n = n.assign(fail=n.mag.map(lambda m: None if m not in b.index else "gunc" if b.cont[m] < 10 else "both" if str(b.gunc[m]) == "False" else "cont"), ref=n.mag.map(b.ref)); print(pd.crosstab(n.variant, [n.fail, n.ref]))
    print(x.groupby("variant").status.value_counts().unstack().to_string())
