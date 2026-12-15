"""RULE.md amendment 10 (declared 2026-12-10 about 8:20 PM CST): the test that separates FF from FG.

Test-half fragments lose their alignments to the MAGs' own contigs; arms FG and FF (amendment 9's code) run on that
context; their MAG assignments of test read pairs are scored against the held-out alignments. Support for MAG X: held-out
matched bases on X's contigs > 0 and >= the pair's best matched bases on any reference genome.

Run from prFBA-taxfold/:
  python mag_pipeline/analysis/cpg_assign/amend10_ffvsfg.py run <pilot args> --half even --out <dir>
"""
import argparse
import collections
import copy
import json
import os
import sys
import time

import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..")))
sys.path.insert(0, HERE)
from mag_pipeline import cpg_algos as G       # noqa: E402
import amend9_folds as A9                     # noqa: E402

ARMS = ("FG", "FF")
KINDS = ("read_pair", "contig")


def log(msg):
    print(f"[amend10 {time.strftime('%H:%M:%S')}] {msg}", flush=True)


def hold_out(ctx):
    """Remove the MAG-contig columns of test-half fragments from Hm / Hc; return the originals (the evidence)."""
    Hm0, Hc0 = ctx.Hm.copy(), ctx.Hc.copy()
    rows = sp.diags((ctx.test & ctx.in_scope).astype(np.float32))
    cols = sp.diags(np.asarray(ctx.is_mag_col, bool).astype(np.float32))
    for k in ("Hm", "Hc"):
        H = getattr(ctx, k)
        H = (H - rows @ H @ cols).tocsr()
        H.eliminate_zeros()
        setattr(ctx, k, H)
    ctx.omega = np.asarray(ctx.Hm.max(axis=1).todense()).ravel()
    return Hm0, Hc0


class Evidence:
    """Held-out MAG-contig alignments (E: fragments x MAGs) against each fragment's best reference genome."""

    def __init__(self, ctx, Hm0, Hc0):
        vocab = np.asarray(ctx.vocab, str)
        gid = {g: i for i, g in enumerate(vocab)}
        self.mags = [str(m) for m in ctx.tnames[:ctx.c0row]]
        self.mcols = np.array([gid[m] for m in self.mags], np.int64)
        notmag = sp.diags((~np.asarray(ctx.is_mag_col, bool)).astype(np.float32))
        self.m_ref = np.asarray((Hm0 @ notmag).max(axis=1).todense()).ravel()
        self.E = Hm0[:, self.mcols].tocsr()
        self.C = Hc0[:, self.mcols].tocsr()
        self.E.eliminate_zeros()
        e = self.E.tocoo()
        ok = e.data >= self.m_ref[e.row]
        self.S = sp.csr_matrix((np.ones(int(ok.sum())), (e.row[ok], e.col[ok])), shape=self.E.shape)
        self.A = sp.csr_matrix((np.ones(e.nnz), (e.row, e.col)), shape=self.E.shape)
        cv = np.asarray(self.C[e.row, e.col]).ravel() if e.nnz else np.zeros(0)
        idv = np.where(cv > 0, e.data / np.maximum(cv, 1), 0.0)
        self.ID = sp.csr_matrix((idv, (e.row, e.col)), shape=self.E.shape)


def mag_weights(ctx, r):
    """(W fragments x MAGs, weight on `_c` genomes per fragment) of an arm's final assignment."""
    f, t, w = r["f"], r["t"], r["w"]
    classes = np.asarray(r["st"].classes, dtype=object)
    is_mag = np.isin(classes[t], A9.MAG_CLASSES)
    assert (t[is_mag] < ctx.c0row).all()
    W = sp.csr_matrix((w[is_mag], (f[is_mag], t[is_mag])), shape=(ctx.nfrag, ctx.c0row))
    W.sum_duplicates()
    cw = np.bincount(f[~is_mag], weights=w[~is_mag], minlength=ctx.nfrag)
    return W, cw


def rows(M, mask):
    return (sp.diags(mask.astype(np.float64)) @ M).tocsr()


def mass_profile(M, ev, mags, top=6):
    """Size, supported share, any-alignment share, identity on X's contigs, and the largest MAGs of a mass matrix."""
    tot = float(M.sum())
    out = dict(mass=tot)
    if tot <= 0:
        return out
    out["supported_share"] = float(M.multiply(ev.S).sum()) / tot
    out["any_alignment_share"] = float(M.multiply(ev.A).sum()) / tot
    mi = M.multiply(ev.A).tocoo()
    if mi.nnz:
        ids = np.asarray(ev.ID[mi.row, mi.col]).ravel()
        out["identity_on_X_contigs_p25_p50_p75"] = np.percentile(ids, [25, 50, 75]).round(4).tolist()
    by = np.asarray(M.sum(axis=0)).ravel()
    sup = np.asarray(M.multiply(ev.S).sum(axis=0)).ravel()
    order = np.argsort(-by)[:top]
    out["by_mag"] = {mags[j].replace("R2A_B_H2O__", ""): dict(mass=round(float(by[j]), 1),
                                                              supported=round(float(sup[j] / by[j]), 4))
                     for j in order if by[j] > 0}
    return out


def score(ctx, ev, res, kind):
    sel = ctx.test & ctx.in_scope & (ctx.kind == kind)
    Wff, cff = res["FF"]
    Wfg, cfg = res["FG"]
    Wff, Wfg = rows(Wff, sel), rows(Wfg, sel)
    out = {}
    diff = (Wff - Wfg).tocsr()
    ff_only = diff.maximum(0)
    fg_only = (-diff).maximum(0)
    agreed = Wff.minimum(Wfg)
    out["1_ff_only"] = mass_profile(ff_only, ev, ev.mags)
    out["1_fg_only"] = mass_profile(fg_only, ev, ev.mags)
    ffo = np.asarray(ff_only.sum(axis=1)).ravel()
    fgo = np.asarray(fg_only.sum(axis=1)).ravel()
    out["1_ff_only"]["where_fg_puts_it"] = dict(c_genome_pairs=int(((ffo > 0) & (cfg > 0)).sum()),
                                               pairs=int((ffo > 0).sum()))
    out["1_fg_only"]["where_ff_puts_it"] = dict(c_genome_pairs=int(((fgo > 0) & (cff > 0)).sum()),
                                               pairs=int((fgo > 0).sum()))
    out["2_precision"] = {a: mass_profile(W, ev, ev.mags) for a, W in (("FF", Wff), ("FG", Wfg))}
    supported_any = sel & (np.asarray(ev.S.sum(axis=1)).ravel() > 0)
    n = int(supported_any.sum())
    rec = dict(pairs_supported_for_some_mag=n, of_test=int(sel.sum()),
               with_any_mag_contig_alignment=int((sel & (np.asarray(ev.A.sum(axis=1)).ravel() > 0)).sum()))
    for a, W, cw in (("FF", Wff, cff), ("FG", Wfg, cfg)):
        Ws = rows(W, supported_any)
        to_sup = float(Ws.multiply(ev.S).sum())
        to_mag = float(Ws.sum())
        to_c = float(cw[supported_any].sum())
        rec[a] = dict(to_a_supported_mag=to_sup / max(n, 1), to_another_mag=(to_mag - to_sup) / max(n, 1),
                      to_c_genome=to_c / max(n, 1), unassigned=1 - (to_mag + to_c) / max(n, 1))
    out["3_recall"] = rec
    out["4_agreed"] = mass_profile(agreed, ev, ev.mags)
    off = sel & (np.asarray(Wff.sum(axis=1)).ravel() == 0) & (np.asarray(Wfg.sum(axis=1)).ravel() == 0)
    out["4_both_off_mag"] = dict(pairs=int(off.sum()), supported_for_some_mag=int((off & supported_any).sum()),
                                 share=float((off & supported_any).sum()) / max(int(off.sum()), 1))
    return out


def cmd_run(a):
    os.makedirs(a.out, exist_ok=True)
    ap_ = copy.copy(a)
    ap_.prod, ap_.no_kmeans, ap_.taxfold_dir, ap_.labelled_from = True, False, None, None
    ctx = G.Ctx(ap_, a.half)
    Hm0, Hc0 = hold_out(ctx)
    ev = Evidence(ctx, Hm0, Hc0)
    th = A9.Tophits(a.tophits, ctx)
    match = A9.Matcher(ctx, G.fold_inputs(ctx))
    log(f"{a.half}: held out MAG-contig alignments of {int((ctx.test & ctx.in_scope).sum()):,} test fragments; "
        f"{ev.E.nnz:,} fragment-MAG alignments, {ev.S.nnz:,} supported; {len(ev.mags)} MAGs")
    res, info = {}, {}
    for arm in ARMS:
        r = A9.run_arm(ctx, arm, th, match)
        res[arm] = mag_weights(ctx, r)
        info[arm] = dict(genomes_after_fold=r["genomes_after"], seconds=r["seconds"], **r["info"])
        W, cw = res[arm]
        sp.save_npz(os.path.join(a.out, f"mag_weights_{arm}_{a.half}.npz"), W)
        np.save(os.path.join(a.out, f"c_weight_{arm}_{a.half}.npy"), cw.astype(np.float32))
        log(f"{arm} {a.half} done in {r['seconds']} s")
    out = dict(half=a.half, arms=info, c0=ctx.X.get("c0"), fold_targets=len(match.targets))
    for k in KINDS:
        out[k] = score(ctx, ev, res, k)
    json.dump(out, open(os.path.join(a.out, f"ffvsfg_{a.half}.json"), "w"), indent=1, default=str)
    log(json.dumps(out["read_pair"], default=str)[:1500])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    for k in ("--run-dir", "--work", "--out", "--tophits", "--half"):
        r.add_argument(k, required=True)
    r.add_argument("--exclude-credited-from")
    r.add_argument("--mag-refs", default="groups")
    r.add_argument("--censor-n", type=int, default=1000)
    r.add_argument("--unpin-ranks", nargs="*", default=[])
    r.add_argument("--uninformative", default="ignore")
    r.add_argument("--subsample", type=float, default=None)
    r.add_argument("--min-n", type=int, default=None)
    r.add_argument("--min-bp", type=float, default=None)
    a = ap.parse_args()
    {"run": cmd_run}[a.cmd](a)


if __name__ == "__main__":
    main()
