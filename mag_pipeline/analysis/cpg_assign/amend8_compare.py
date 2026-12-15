"""Amendment 8 of RULE.md (declared 2026-12-10 about 1:02 AM CST): option (b), the build without k-means
(`--no-kmeans`), against amendment 7's run (a), on the measures declared there:

  1 genomes after F-genus
  2 the test read-pair / contig share of Omega over every in-scope fragment with hits (ignored = lost; in (a) a
    pinned fragment scores its pinned target, weighted over its targets)
  3 the same split into the fragments free in (a), pinned in (a), and ignored
  4 where the fragments pinned in (a) go in (b) (metrics.json "unpinned")
  5 the ambiguous share of test read pairs (over free fragments, as in metrics.json)

Measure 2 as declared is before F-genus (the saved assignment). Added post hoc, after the first output was seen
(about 7:57 AM CST): the same all-in-scope share after F-genus, from metrics.json's after-fold share over free
fragments (fold_genus) times their Omega, plus (in (a)) the pinned fragments' scores, over all in-scope Omega.

Run from prFBA-taxfold/: python mag_pipeline/analysis/cpg_assign/amend8_compare.py <common args>
    --tophits <tophits_n1000.npz> --out <dir>
"""
import argparse
import copy
import json
import os
import sys

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..")))
from mag_pipeline import cpg_algos as G       # noqa: E402
from mag_pipeline import cpg_assign as A      # noqa: E402

ROOT = os.path.dirname(os.path.abspath(__file__))
TAG_A, TAG_B = "_genus_n1000_ignore", "_genus_n1000_nokm"
KINDS = ("read_pair", "contig")


def score(nfrag, nt, cur, sims):
    """Per fragment: sum over its assigned targets of w x similarity."""
    f, t, w = cur
    sf, st_, sv = sims[:3]
    S = sp.csr_matrix((np.asarray(sv, float), (sf, st_)), shape=(nfrag, nt))
    W = sp.csr_matrix((np.asarray(w, float), (f, t)), shape=(nfrag, nt))
    return np.asarray(S.multiply(W).sum(axis=1)).ravel()


def pinned_score(ctx):
    """(a): each pinned fragment's similarity to its pinned targets (ctx.tnames space), weighted."""
    f, t, w = ctx.init_pinned
    inc = A.incidence_matrix(ctx.init_members, ctx.ng, ctx.nt, rows=set(ctx.fixed_rows))
    sims = A.target_sims(ctx.Hm, inc)
    return score(ctx.nfrag, ctx.nt, (f, t, w), sims)


def one_half(a, half):
    aa, ab = copy.copy(a), copy.copy(a)
    aa.no_kmeans, ab.no_kmeans = False, True
    ca, cb = G.Ctx(aa, half), G.Ctx(ab, half)
    assert (ca.in_scope == cb.in_scope).all() and (ca.omega == cb.omega).all()
    sta, sima = G.load_saved_state(ca, ROOT, "G1m", f"{half}{TAG_A}")
    stb, simb = G.load_saved_state(cb, ROOT, "G1m", f"{half}{TAG_B}")
    sc_a = score(ca.nfrag, sta.nt, sta.cur, sima) + pinned_score(ca)
    sc_b = score(cb.nfrag, stb.nt, stb.cur, simb)
    ma = json.load(open(os.path.join(ROOT, f"amend1_G1m_{half}{TAG_A}", "metrics.json")))
    mb = json.load(open(os.path.join(ROOT, f"amend1_G1m_{half}{TAG_B}", "metrics.json")))
    out = {"genomes_after_f_genus": {"a": ma["live_c"] - ma["fold_genus"]["folding"],
                                     "b": mb["live_c"] - mb["fold_genus"]["folding"]},
           "live_before_f_genus": {"a": ma["live_c"], "b": mb["live_c"]},
           "ambiguous_test_read_pairs_over_free": {"a": ma["test_read_pair_ambiguous_share"],
                                                   "b": mb["test_read_pair_ambiguous_share"]},
           "test_share_over_free_after_fold": {
               x: {k: m["fold_genus"].get(f"test_{k}_share_omega_after_fold") for k in KINDS}
               for x, m in (("a", ma), ("b", mb))},
           "unpinned_in_b": mb.get("unpinned"),
           "ignored_in_b": mb.get("ignored_uninformative"), "ignored_in_a": ma.get("ignored_uninformative"),
           "free": {"a": ma["free"], "b": mb["free"]}, "pinned": {"a": ma["pinned"], "b": mb["pinned"]}}
    groups = {"all": np.ones(ca.nfrag, bool), "free_in_a": ca.free, "pinned_in_a": ca.pinned,
              "ignored_in_a": ca.ignored}
    shares = {}
    for k in KINDS:
        base = ca.test & ca.in_scope & (ca.kind == k) & (ca.omega > 0)
        for g, gm in groups.items():
            mk = base & gm
            om = float(ca.omega[mk].sum())
            shares[f"{k}|{g}"] = dict(n=int(mk.sum()), omega_share_of_all=om / max(float(ca.omega[base].sum()), 1.0),
                                      a=float(sc_a[mk].sum()) / max(om, 1.0), b=float(sc_b[mk].sum()) / max(om, 1.0))
    out["test_share_of_omega_in_scope"] = shares
    sc_pin = pinned_score(ca)
    after = {}
    for k in KINDS:
        base = ca.test & ca.in_scope & (ca.kind == k) & (ca.omega > 0)
        om_all = max(float(ca.omega[base].sum()), 1.0)
        res = {}
        for x, c, m in (("a", ca, ma), ("b", cb, mb)):
            om_free = float(ca.omega[base & c.free].sum())
            num = m["fold_genus"][f"test_{k}_share_omega_after_fold"] * om_free
            num += float(sc_pin[base & ca.pinned].sum()) if x == "a" else 0.0
            res[x] = num / om_all
        after[k] = res
    out["test_share_of_omega_in_scope_after_f_genus_posthoc"] = after
    # (b) on the fragments pinned in (a): target class
    f, t, w = stb.cur
    pin = ca.pinned[f]
    cls = np.asarray(stb.classes, dtype=object)[t[pin]]
    tot = float(ca.pinned.sum())
    by = {c: float(w[pin][cls == c].sum()) / max(tot, 1.0) for c in sorted(set(cls))}
    by["unassigned_or_ignored"] = 1.0 - sum(by.values())
    by["ignored"] = float((ca.pinned & cb.ignored).sum()) / max(tot, 1.0)
    out["pinned_in_a_where_in_b"] = dict(fragments=int(tot), share_by_target_class=by)
    # (a) pinned destination -> (b) class, for folds vs pooled
    for d in G.PINNED_DEST:
        dm = ca.pinned & (ca.dest == d)
        sel = pin & dm[f]
        c2 = np.asarray(stb.classes, dtype=object)[t[sel]]
        n = float(dm.sum())
        out["pinned_in_a_where_in_b"][d] = dict(
            fragments=int(n), **{c: float(w[sel][c2 == c].sum()) / max(n, 1.0) for c in sorted(set(c2))})
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ("--run-dir", "--work", "--taxfold-dir", "--cpg-dir", "--cpg-hits-dir", "--exclude-credited-from",
              "--out", "--tophits"):
        ap.add_argument(k, required=True)
    ap.add_argument("--mag-refs", default="groups")
    ap.add_argument("--censor-n", type=int, default=1000)
    ap.add_argument("--unpin-ranks", nargs="*", default=[])
    ap.add_argument("--uninformative", default="ignore")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    res = {}
    for half in ("even", "odd"):
        res[half] = one_half(a, half)
        json.dump(res, open(os.path.join(a.out, "compare.json"), "w"), indent=1, default=str)
    print(json.dumps(res, indent=1, default=str))


if __name__ == "__main__":
    main()
