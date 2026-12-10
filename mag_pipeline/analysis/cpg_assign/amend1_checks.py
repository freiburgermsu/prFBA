"""Amendment 1, post-result checks (12-09 evening, after the first RESULT section was written):
(1) every variant by step-8 destination, on the even-built test half;
(2) in V1a's final state, the read pairs whose realizing reference a non-exclusive M-step would give to two or more
    genomes (exclusivity's hidden tie-break), and the support margin of contested references;
(3) V3 expected against MAP similarity, and the censored share.
Run from prFBA-taxfold/: python -m mag_pipeline.analysis.cpg_assign.amend1_checks <common args> --out <dir>"""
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

ROOT = os.path.dirname(os.path.abspath(__file__))
VARS = ("V0", "V1c", "V1a", "V2c", "V2a", "V3", "V4", "V5", "V5a")


def load_state(ctx, v, half="even"):
    d = os.path.join(ROOT, f"amend1_{v}_{half}")
    g = pd.read_csv(os.path.join(d, "genomes.tsv"), sep="\t", keep_default_na=False)
    gid = {x: i for i, x in enumerate(ctx.vocab)}
    names = list(g.genome)
    mem = [[gid[x] for x in str(r).split(";") if x in gid] if al else [] for r, al in zip(g.refs, g.alive)]
    asg = pd.read_parquet(os.path.join(d, "assignment.parquet"))
    t_of = {n: i for i, n in enumerate(names)}
    f = asg.fid.to_numpy(np.int64)
    t = np.array([t_of[x] for x in asg.target], np.int64)
    w = asg.w.to_numpy()
    return names, g.cls.to_numpy(), mem, (f, t, w)


def main():
    ap = argparse.ArgumentParser()
    for k in ("--run-dir", "--work", "--taxfold-dir", "--cpg-dir", "--cpg-hits-dir", "--exclude-credited-from",
              "--out"):
        ap.add_argument(k, required=True)
    ap.add_argument("--mag-refs", default="groups")
    a = ap.parse_args()
    ctx = G.Ctx(a, "even")
    dest = ctx.dest.astype(str)
    test = ctx.free & ctx.test & (ctx.omega > 0)
    rows = []
    for v in VARS:
        names, cls, mem, (f, t, w) = load_state(ctx, v)
        nt = len(names)
        sims = A.target_sims(ctx.Hf, A.incidence_matrix(mem, ctx.ng, nt))
        val = A.lookup(sims[0], sims[1], sims[2], f, t, nt)
        simf = np.zeros(ctx.nfrag)
        np.add.at(simf, f, w * val)
        asgw = np.zeros(ctx.nfrag)
        np.add.at(asgw, f, w)
        for k in ("read_pair", "contig"):
            for dn in sorted(set(dest[test & (ctx.kind == k)])):
                mk = test & (ctx.kind == k) & (dest == dn)
                om = float(ctx.omega[mk].sum())
                rows.append(dict(variant=v, kind=k, dest=dn, n=int(mk.sum()), assigned=float(asgw[mk].sum()),
                                 sim=float(simf[mk].sum()), omega=om, share_omega=float(simf[mk].sum()) / max(om, 1)))
    bd = pd.DataFrame(rows)
    os.makedirs(a.out, exist_ok=True)
    bd.to_csv(os.path.join(a.out, "by_destination.tsv"), sep="\t", index=False)

    # (2) exclusivity's hidden tie-break, on V1a's final state
    names, cls, mem, (f, t, w) = load_state(ctx, "V1a")
    nt = len(names)
    c_rows = np.array([i for i, c in enumerate(cls) if c in ("cgenome", "seed")], np.int64)
    use = ctx.build[f]
    shared, why = A.m_step(f, t, w, use, c_rows, ctx.Hm, ctx.Hc, ctx.bp, ctx.excluded, ctx.gid_rank,
                           exclusive=False)
    claim = collections.Counter(g for j, gs in shared.items() for g in gs)
    # support S of every (genome, reference) for the margin of contested references
    pos_of = np.full(nt, -1)
    pos_of[c_rows] = np.arange(len(c_rows))
    p = pos_of[t]
    sel = use & (p >= 0)
    import scipy.sparse as sp
    Am = sp.csr_matrix((w[sel], (p[sel], f[sel])), shape=(len(c_rows), ctx.nfrag))
    den = np.asarray(Am @ ctx.bp).ravel()
    S = (sp.diags(1.0 / np.where(den > 0, den, 1.0)) @ (Am @ ctx.Hm)).tocsc()
    contested = [g for g, c in claim.items() if c >= 2]
    margins = []
    for g in contested:
        col = S[:, g].toarray().ravel()
        holders = [j for j, gs in shared.items() if g in gs]
        sv = np.sort(col[holders])[::-1]
        margins.append(sv[1] / sv[0] if sv[0] > 0 else 1.0)
    margins = np.array(margins)
    # realizing reference of each assigned test read pair in V1a
    rp = test & (ctx.kind == "read_pair")
    Hm = ctx.Hm.tocsr()
    n_rp, n_cont = 0.0, 0.0
    mem_sets = mem
    for f_, t_, w_ in zip(f, t, w):
        if not rp[f_] or cls[t_] not in ("cgenome", "seed"):
            continue
        gs = mem_sets[t_]
        if not gs:
            continue
        row = Hm[f_]
        vals = dict(zip(row.indices.tolist(), row.data.tolist()))
        best = max(gs, key=lambda g: (vals.get(g, 0.0), -ctx.gid_rank[g]))
        n_rp += w_
        if claim.get(best, 0) >= 2:
            n_cont += w_
    out = dict(
        v1a_final_live=int(len(c_rows)),
        nonexclusive_refs_selected=len(claim), contested_refs=len(contested),
        contested_margin_ge_0_9=int((margins >= 0.9).sum()) if len(margins) else 0,
        contested_margin_median=float(np.median(margins)) if len(margins) else None,
        test_rp_on_c=n_rp, test_rp_on_contested_ref=n_cont, share=n_cont / max(n_rp, 1e-9))
    # (3) V3 expected vs MAP, censored share
    ext = {}
    for v in VARS:
        m = json.load(open(os.path.join(ROOT, f"amend1_{v}_even", "metrics.json")))
        ext[v] = dict(exp=m["test_read_pair_share_omega"], map=m["test_read_pair_map_share_omega"],
                      cens=m["test_read_pair_censored_assigned_share"],
                      cens_ctg=m["test_contig_censored_assigned_share"])
    out["expected_map_censored"] = ext
    json.dump(out, open(os.path.join(a.out, "checks.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))
    piv = bd[bd.kind == "read_pair"].pivot_table(index="dest", columns="variant", values="share_omega")[list(VARS)]
    print((100 * piv).round(1).to_string())
    pa = bd[bd.kind == "read_pair"].pivot_table(index="dest", columns="variant", values="assigned")[list(VARS)]
    n = bd[(bd.kind == "read_pair") & (bd.variant == "V0")].set_index("dest").n
    print((100 * pa.div(n, axis=0)).round(1).to_string())
    print(n.to_string())


if __name__ == "__main__":
    main()
