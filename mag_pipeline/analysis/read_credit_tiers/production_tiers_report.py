"""README §7 "also report": what the calibrated tiers would credit in production, per salterns run, from the stored
step-6 calls alone (credit_rule.py; read-only). P tier: identity >= t_P; L tier: t_L <= identity < t_P; both by the
best-fitting-MAG rule. Also the pairs RECRUITED today (t = 0.995) for comparison.

Usage: production_tiers_report.py [--t-p T --t-l T]  (default: results/arms_result.json's t_P and t_L)
Output: results/production_tiers.tsv (one row per run) and a pooled line on stdout.
"""
import argparse, concurrent.futures as cf, glob, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "/home/freiburger/Documents/prFBA")
sys.path.insert(0, HERE)
from mag_pipeline import common as C  # noqa: E402
import credit_rule as CR  # noqa: E402
import e0_emulation as E  # noqa: E402

ROOT = E.ROOT
COLS = ("sample", "unbinned_pairs", "classified_C", "recruited_0995", "p_tier", "l_tier", "p_mags", "l_mags",
        "l_only_mags", "skip_multi_leaf", "skip_tied_truncated", "skip_non_target", "t_P", "t_L")


def one(args):
    s, tp, tl = args
    run = f"{ROOT}/{s}.combined_031/recruit"
    leaf, mol = CR.leaf_maps(f"{run}/db", f"{run}/plan.json")
    job = C.read_json(f"{run}/reads/job/job.json")
    n = dict(C=0, rec=0, p=0, l=0, multi_leaf=0, tied_truncated=0, non_target=0)
    pm, lm = set(), set()
    for _o, ident, m, why in CR.iter_calls(E.raw_path(s), leaf, mol):
        n["C"] += 1
        if m is None:
            n[why] += 1
            continue
        if ident >= 0.995:
            n["rec"] += 1
        if ident >= tp:
            n["p"] += 1
            pm.add(m)
        elif tl is not None and ident >= tl:
            n["l"] += 1
            lm.add(m)
    return dict(sample=s, unbinned_pairs=job["unbinned_pairs"], classified_C=n["C"], recruited_0995=n["rec"],
                p_tier=n["p"], l_tier=n["l"], p_mags=len(pm), l_mags=len(lm), l_only_mags=len(lm - pm),
                skip_multi_leaf=n["multi_leaf"], skip_tied_truncated=n["tied_truncated"],
                skip_non_target=n["non_target"], t_P=tp, t_L=("" if tl is None else tl))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--t-p", type=float)
    ap.add_argument("--t-l", type=float)
    ap.add_argument("--out", default=os.path.join(HERE, "results", "production_tiers.tsv"))
    a = ap.parse_args()
    if a.t_p is None:
        r = C.read_json(os.path.join(HERE, "results", "arms_result.json"))
        a.t_p, a.t_l = r["t_P"], r["t_L"]
    ss = sorted(os.path.basename(p).split(".")[0] for p in glob.glob(f"{ROOT}/*.combined_031")
                if os.path.exists(f"{p}/recruit/read_assignments.parquet"))
    with cf.ProcessPoolExecutor(4) as ex:
        rows = list(ex.map(one, [(s, a.t_p, a.t_l) for s in ss]))
    C.write_tsv(a.out, rows, COLS)
    tot = {k: sum(r[k] for r in rows) for k in ("unbinned_pairs", "recruited_0995", "p_tier", "l_tier")}
    print(f"[{C.now_ct()}] {len(rows)} runs; t_P {a.t_p}, t_L {a.t_l}: {tot}")
