#!/usr/bin/env python
"""The whole loop on chimeras with known truth: audit, prune, CheckM2 + GUNC, gate, up to 5 rounds (sim.loop), for production's rule and staged variants.
Takes the chimeras that fail the keep rule as planted: all of the benchmark's at 20% and 30% (a seeded sample of --n), with their references ('planted') and
without ('planted_noref'), and hard_plan.py's look-alikes at 30% ('planted_hard').   usage: planted_loop.py --variants prod,s1n,s2n_p [--n 150]
-> <OUT>/planted_loop.tsv: per chimera and variant pass before/after, planted bp left, the recipient's own bp lost"""
import argparse
from sim import *
from planted import manifest

if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("--variants", default="prod,s1n,s2n_p"); p.add_argument("--n", type=int, default=150); p.add_argument("--procs", type=int, default=2); p.add_argument("--threads", type=int, default=2); a = p.parse_args(); m = manifest(); J = []
    for st, q in (("planted", m[(m.relation != "hard") & m.dose.isin([.2, .3])]), ("planted_noref", m[(m.relation != "hard") & m.dose.isin([.2, .3])]), ("planted_hard", m[(m.relation == "hard") & (m.dose == .3)])): J += [(st, c) for c in q.sample(min(a.n, len(q)), random_state=20261222).index]
    R, K = loop(J, a.variants.split(","), a.procs, a.threads); out = []
    for r in R.itertuples():
        o = load.__wrapped__(r.set, r.mag); L = o["contigs"].length; don = o["donor"]; k = K[(r.variant, r.set, r.mag)]; g = L[~L.index.isin(don)]; pl = L[L.index.isin(don)]
        out.append(dict(planted_bp=pl.sum(), planted_left=pl[pl.index.isin(k)].sum(), own_bp=g.sum(), own_lost=g[~g.index.isin(k)].sum()))
    R = pd.concat([R, pd.DataFrame(out)], axis=1); R["relation"] = R.mag.map(m.relation); R["dose"] = R.mag.map(m.dose); R.to_csv(f"{OUT}/planted_loop.tsv", sep="\t", index=False)
    f = R[~R.keep0]; t = f.groupby(["set", "variant"], sort=False).apply(lambda z: pd.Series(dict(failing=len(z), passes=z.keep1.sum(), rate=z.keep1.mean(), planted_removed=1 - z.planted_left.sum() / z.planted_bp.sum(), own_lost=z.own_lost.sum() / z.own_bp.sum(), pass_planted_left=z.planted_left[z.keep1].sum() / max(1, z.planted_bp[z.keep1].sum()), pass_own_lost=z.own_lost[z.keep1].sum() / max(1, z.own_bp[z.keep1].sum()))), include_groups=False); pd.set_option("display.width", 200); print(t.round(3).to_string()); print("PLANTED LOOP DONE")
