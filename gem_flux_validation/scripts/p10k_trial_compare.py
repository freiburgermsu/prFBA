#!/usr/bin/env python
"""Score the 150-organism trial under two builds of the same units and compare them, paired by organism.
  python p10k_trial_compare.py REF_DIR NEW_DIR [OUT.json]
Each folder holds <unit>.json and <unit>.json.gz of trial_units.txt's units. Reported per arm: internal glucose flux
agreement with the truth model built the same way, by the panel's pFBA protocol and by minimum L2 (p10k_l2.py);
the step between arms; gates, growth, and gene-backed and gapfilled reaction counts."""
import json
import multiprocessing as mp
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import p10k_l2 as L  # noqa: E402
from score import model_gates, ruzicka  # noqa: E402

ARMS = {"s16_fl_incl": "FL 16S, source kept", "s16_fl_excl": "FL 16S, source removed",
        "s16_v4_excl": "V4 16S, source removed", "s16_fl_fmask": "FL 16S, family masked"}
STEPS = [("s16_fl_incl", "s16_fl_excl"), ("s16_fl_excl", "s16_fl_fmask"), ("s16_fl_excl", "s16_v4_excl")]


def main():
    ref, new = sys.argv[1:3]
    P = os.path.join(HERE, "..", "data")
    ids = open(os.path.join(P, "panel10k_fix", "trial_units.txt")).read().split()
    V = json.load(open(os.path.join(P, "panel10k", "units_vote.json")))
    cu = {(g, a): u for u in ids for g, a in V[u]["cells"]}
    s = json.load(open(os.path.join(HERE, "..", "atp_loops", "data", "headline_sample.json")))
    orgs = s if isinstance(s, list) else s.get("organisms") or list(s)
    out, X = {}, {}
    with mp.get_context("spawn").Pool(12, initializer=L._init) as pool:
        for lab, d in (("ref", ref), ("new", new)):
            R = {}
            for u in ids:
                p = os.path.join(d, f"{u}.json")
                if os.path.exists(p):
                    r = json.load(open(p))
                    if r["status"] == "ok":
                        R[u] = r["record"]
            l2 = {r["unit"]: r for r in pool.imap_unordered(L.one, [os.path.join(d, f"{u}.json.gz") for u in R], chunksize=8)}
            ok = {u: model_gates(r)[0] for u, r in R.items()}
            out[lab] = {"built": len(R), "of": len(ids), "pass_gates": sum(ok.values()),
                        "gene_rxn_median": float(np.median([r["draft"]["n_gene_rxn"] for r in R.values()])),
                        "gapfilled_median": float(np.median([r["gapfill"]["n_new_rxn"] for r in R.values()])),
                        "glucose_growth_median": float(np.median([r["growth"]["glucose"] for r in R.values()]))}
            for a in ARMS:
                for g in orgs:
                    t, u = cu.get((g, "truth")), cu.get((g, a))
                    if ok.get(t) and ok.get(u) and l2[t].get("l2") and l2[u].get("l2"):
                        f = lambda r: r["pfba"]["glucose"]["internal"]  # noqa: E731
                        X[lab, a, g] = (ruzicka(f(R[t]), f(R[u])), ruzicka(l2[t]["l2"], l2[u]["l2"]))
    rng = np.random.default_rng(20261222)

    def ci(d):
        d = np.asarray(d)
        b = [rng.choice(d, len(d)).mean() for _ in range(4000)]
        return [round(float(v), 4) for v in (d.mean(), *np.quantile(b, (.025, .975)))]
    print(json.dumps(out, indent=1))
    for k, m in enumerate(("pfba", "l2")):
        print(f"\n{m}: arm, n, reference mean, new mean, new - reference [95% CI]")
        for a, name in ARMS.items():
            gs = [g for g in orgs if ("ref", a, g) in X and ("new", a, g) in X]
            r, n = (np.array([X[lab, a, g][k] for g in gs]) for lab in ("ref", "new"))
            out[f"{m}|{a}"] = {"n": len(gs), "ref": float(r.mean()), "new": float(n.mean()), "diff": ci(n - r)}
            print(f"  {name:26s} {len(gs):4d}  {r.mean():.3f}  {n.mean():.3f}  {out[f'{m}|{a}']['diff']}")
        for a, b in STEPS:
            for lab in ("ref", "new"):
                gs = [g for g in orgs if (lab, a, g) in X and (lab, b, g) in X]
                out[f"{m}|step|{lab}|{a}-{b}"] = c = ci([X[lab, a, g][k] - X[lab, b, g][k] for g in gs])
                print(f"  step {lab}: {ARMS[a]} minus {ARMS[b]}: {c} (n={len(gs)})")
    if len(sys.argv) > 3:
        json.dump(out, open(sys.argv[3], "w"), indent=1)


if __name__ == "__main__":
    main()
