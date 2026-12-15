"""Post-hoc check on amendment 10 (added 2026-12-10 ~8:50 PM CST, after the results; not part of the declared rule).

Support requires held-out matched bases on X's contigs >= the pair's best reference matched bases (m_ref). If FF-only and
FG-only pairs face different m_ref bars, their support shares are not comparable. This reports, for the disputed masses of
test read pairs, the mass-weighted m_ref and held-out matched bases on X, and support under relaxed bars.
Same arguments as amend10_ffvsfg.py run; reads its saved mag_weights_<arm>_<half>.npz from --out.
"""
import copy, json, os, sys
import numpy as np
import scipy.sparse as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import amend10_ffvsfg as A10   # noqa: E402
G = A10.G


def wq(x, w, qs=(0.25, 0.5, 0.75)):
    if w.sum() <= 0:
        return None
    o = np.argsort(x)
    c = np.cumsum(w[o]) / w.sum()
    return [round(float(x[o][np.searchsorted(c, q)]), 1) for q in qs]


def profile(M, ev, omega):
    m = M.tocoo()
    w = m.data
    mref = ev.m_ref[m.row]
    e = np.asarray(ev.E[m.row, m.col]).ravel()
    out = dict(mass=round(float(w.sum()), 1),
               m_ref_p25_p50_p75=wq(mref, w), omega_p25_p50_p75=wq(omega[m.row], w),
               mass_share_m_ref_zero=round(float(w[mref == 0].sum() / w.sum()), 4))
    has = e > 0
    out["heldout_on_X_where_any_p25_p50_p75"] = wq(e[has], w[has]) if has.any() else None
    out["m_ref_where_any_p25_p50_p75"] = wq(mref[has], w[has]) if has.any() else None
    for f in (1.0, 0.95, 0.9, 0.8):
        ok = has & (e >= f * mref)
        out[f"supported_at_{f}"] = round(float(w[ok].sum() / w.sum()), 4)
    out["any_alignment"] = round(float(w[has].sum() / w.sum()), 4)
    return out


def main():
    sys.argv = [sys.argv[0], "run"] + sys.argv[1:]
    ap = A10.argparse.ArgumentParser()
    for k in ("--run-dir", "--work", "--out", "--tophits", "--half"):
        ap.add_argument(k, required=True)
    ap.add_argument("run")
    ap.add_argument("--exclude-credited-from"); ap.add_argument("--mag-refs", default="groups")
    ap.add_argument("--censor-n", type=int, default=1000); ap.add_argument("--unpin-ranks", nargs="*", default=[])
    ap.add_argument("--uninformative", default="ignore"); ap.add_argument("--subsample", type=float, default=None)
    ap.add_argument("--min-n", type=int, default=None); ap.add_argument("--min-bp", type=float, default=None)
    a = ap.parse_args()
    ap_ = copy.copy(a)
    ap_.prod, ap_.no_kmeans, ap_.taxfold_dir, ap_.labelled_from = True, False, None, None
    ctx = G.Ctx(ap_, a.half)
    Hm0, Hc0 = A10.hold_out(ctx)
    ev = A10.Evidence(ctx, Hm0, Hc0)
    omega0 = np.asarray(Hm0.max(axis=1).todense()).ravel()
    out = {}
    for kind in A10.KINDS:
        sel = ctx.test & ctx.in_scope & (ctx.kind == kind)
        W = {arm: A10.rows(sp.load_npz(os.path.join(a.out, f"mag_weights_{arm}_{a.half}.npz")).tocsr(), sel)
             for arm in A10.ARMS}
        diff = (W["FF"] - W["FG"]).tocsr()
        out[kind] = dict(ff_only=profile(diff.maximum(0), ev, omega0), fg_only=profile((-diff).maximum(0), ev, omega0),
                         agreed=profile(W["FF"].minimum(W["FG"]), ev, omega0))
    json.dump(out, open(os.path.join(a.out, f"mref_{a.half}.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
