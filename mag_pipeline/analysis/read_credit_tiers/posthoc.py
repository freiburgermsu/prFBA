"""POST HOC analyses of the read-credit tier arms (README §8), written after the arms were scored (2026-12-08 ~12:55 PM
CST). Nothing here changes the frozen result (t_P 0.96, t_L 0.94); it qualifies it.

  posthoc.py strata     false credit by the left-out MAG's closest CREDITABLE genome (support_target.tsv); per-stratum
                        and max-min t_P / t_L; bootstrap (MAGs resampled within strata, seed 0); concentration
  posthoc.py trace      where the leave-arm false credit goes: left-out MAG -> credited MAG, via the MAG's own contigs or
                        its grouped reference, and on how many of the left-out MAG's contigs the pairs sit
  posthoc.py transfer   do the arm rates describe production? production credited pairs at every grid t (stored calls)
                        fitted as a*c(t) + b*f(t) (a: own pairs, b: foreign pairs in the pool)
  posthoc.py quant      the best_identity values between 0.99 and 1 (is 0.995 an exact-match threshold?)
Outputs: results/posthoc_*.json / .tsv
"""
import argparse, collections, concurrent.futures as cf, csv, glob, gzip, json, os, sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "/home/freiburger/Documents/prFBA")
sys.path.insert(0, HERE)
from mag_pipeline import common as C  # noqa: E402
import arms as A  # noqa: E402
import credit_rule as CR  # noqa: E402
import e0_emulation as E  # noqa: E402

G = A.GRID
RES = A.RESULTS


def _by_mag():
    bm = list(csv.DictReader(open(os.path.join(RES, "by_mag.tsv")), delimiter="\t"))
    st = {(x["sample"], x["mag"]): x for x in csv.DictReader(open(os.path.join(RES, "support_target.tsv")),
                                                             delimiter="\t")}
    own = np.array([[int(x[f"own@{t}"]) for t in G] for x in bm])
    fal = np.array([[int(x[f"false@{t}"]) for t in G] for x in bm])
    n_own = np.array([int(x["n_own"]) for x in bm])
    n_le = np.array([int(x["n_leave"]) for x in bm])
    tani = np.array([float(st[(x["sample"], x["mag"])]["best_target_ani"]) for x in bm])
    return bm, own, fal, n_own, n_le, tani


def _argmax(v):
    return max(range(len(G)), key=lambda k: (round(float(v[k]), 12), G[k]))


def cmd_strata(_a):
    bm, own, fal, n_own, n_le, tani = _by_mag()
    c = own.sum(0) / n_own.sum()
    out = dict(created=C.now_ct(), note="POST HOC", c=c.round(6).tolist(), grid=G, strata={})
    for cut in (85, 80):
        cg, di = np.flatnonzero(tani >= cut), np.flatnonzero(tani < cut)
        fc = fal[cg].sum(0) / n_le[cg].sum()
        fd = fal[di].sum(0) / n_le[di].sum()
        res = {}
        for name, f in (("congener", fc), ("distant", fd)):
            kP, kL, Q, N = A.choose(c, f)
            res[name] = dict(n_mags=int(len(cg) if name == "congener" else len(di)),
                             pairs=int(n_le[cg].sum() if name == "congener" else n_le[di].sum()),
                             f=f.round(6).tolist(), Q=np.round(Q, 4).tolist(), t_P=G[kP],
                             t_L=(G[kL] if kL != kP else None))
        Qmin = np.minimum(c - 5 * fc, c - 5 * fd)
        kP = _argmax(Qmin)
        Nmin = {k: min((c[k] - c[kP]) - (f[k] - f[kP]) for f in (fc, fd)) for k in range(kP)}
        kL = max(Nmin, key=lambda k: (round(Nmin[k], 12), G[k])) if Nmin and max(Nmin.values()) > 0 else kP
        rng = np.random.default_rng(0)
        bP, bC = collections.Counter(), collections.Counter()
        for _ in range(1000):
            a = rng.choice(cg, cg.size)
            b = rng.choice(di, di.size)
            al = rng.integers(0, len(bm), len(bm))
            cb = own[al].sum(0) / n_own[al].sum()
            Fc, Fd = fal[a].sum(0) / n_le[a].sum(), fal[b].sum(0) / n_le[b].sum()
            bP[G[_argmax(np.minimum(cb - 5 * Fc, cb - 5 * Fd))]] += 1
            bC[G[_argmax(cb - 5 * Fc)]] += 1
        # concentration of the congener stratum's false pairs at 0.96
        k96 = G.index(0.96)
        fp = sorted(((int(fal[i, k96]), bm[i]["sample"], bm[i]["mag"], float(tani[i])) for i in cg), reverse=True)
        tot = sum(x[0] for x in fp)
        res.update(maxmin=dict(t_P=G[kP], t_L=(G[kL] if kL != kP else None), Qmin=np.round(Qmin, 4).tolist(),
                               bootstrap_t_P=dict(sorted(bP.items()))),
                   congener_bootstrap_t_P=dict(sorted(bC.items())),
                   congener_false_at_096=dict(total=tot, top1_share=round(fp[0][0] / tot, 3) if tot else None,
                                             top5_share=round(sum(x[0] for x in fp[:5]) / tot, 3) if tot else None,
                                             by_mag=[dict(false=x[0], sample=x[1], mag=x[2], target_ani=x[3])
                                                     for x in fp]))
        out["strata"][f"cut{cut}"] = res
        print(f"cut {cut}: congener {res['congener']['n_mags']} MAGs t_P {res['congener']['t_P']} t_L "
              f"{res['congener']['t_L']}; distant {res['distant']['n_mags']} t_P {res['distant']['t_P']} t_L "
              f"{res['distant']['t_L']}; max-min t_P {G[kP]} t_L {res['maxmin']['t_L']} bootstrap {dict(bP)}; "
              f"congener false@0.96 top1 {res['congener_false_at_096']['top1_share']} top5 "
              f"{res['congener_false_at_096']['top5_share']}")
    C.write_json(os.path.join(RES, "posthoc_strata.json"), out)


def _best_contig_of_pairs(S, ords):
    """{ordinal: (contig name, mate)} of the best-scoring mapping row of each pair (score, then columns, then lower
    contig id), from <campaign>/<S>.assembly.mappings.parquet."""
    import pyarrow.parquet as pq
    cd = C.read_json(f"{A.run_dir(S)}/run.json")["inputs"]["campaign_dir"]
    meta = C.read_json(f"{cd}/{S}.assembly.mappings.meta.json")
    names = [c.split("::", 1)[-1] for c in meta["contigs"]]
    T = pq.ParquetFile(f"{cd}/{S}.assembly.mappings.parquet").read(columns=["read_ordinal", "contig_id", "score",
                                                                             "columns"])
    ro = T.column("read_ordinal").to_numpy()
    keep = np.isin(ro, np.fromiter(ords, np.int64))
    ro = ro[keep]
    ci = T.column("contig_id").to_numpy()[keep]
    sc = T.column("score").to_numpy()[keep].astype(np.int64)
    co = T.column("columns").to_numpy()[keep].astype(np.int64)
    o = np.lexsort((ci, -co, -sc, ro))
    ro, ci = ro[o], ci[o]
    first = np.r_[True, ro[1:] != ro[:-1]]
    return {int(r): names[int(c)] for r, c in zip(ro[first], ci[first])}


def cmd_trace(_a):
    rows, per_mag = [], []
    for S in A.SAMPLES:
        sets = A.sets_of(S)
        _ho, _hm, lo, lm = A.load_labels(S)
        lab = dict(zip(lo.tolist(), lm.tolist()))
        F = A.RC.load_final(A.run_dir(S))
        contig_len = {C.split_contig_name(n)[1]: len(s) for m, recs in A.RC.mag_contigs(F["bins"]).items()
                      for n, s in recs}
        n_contigs = {m: len(recs) for m, recs in A.RC.mag_contigs(F["bins"]).items()}
        for arm in ("leaveA", "leaveB"):
            d = os.path.join(A.WORK, S, arm)
            leaf, mol = CR.leaf_maps(os.path.join(d, "recruit", "db"), os.path.join(d, "recruit", "plan.json"))
            setm = set(sets[arm[-1]])
            hits = []
            with gzip.open(os.path.join(d, "calls.reads.tsv.gz"), "rt") as fh:
                for line in fh:
                    if line[0] == "#":
                        continue
                    f = line.rstrip("\n").split("\t")
                    if f[0] != "C" or not f[4] or float(f[4]) < 0.80 or f[10].endswith(",..."):
                        continue
                    o = int(f[1])
                    if lab.get(o) not in setm:
                        continue
                    tied = [x for x in f[10].split(",") if x and x != "..."]
                    lv = {leaf.get(x) for x in tied + [f[14]]}
                    if len(lv) != 1:
                        continue
                    cm = mol.get(lv.pop())
                    if cm:
                        hits.append((o, float(f[4]), cm, "mag_contigs" if f[14] == cm else "grouped_ref", f[14]))
            ords = [h[0] for h in hits if h[1] >= 0.96]
            bc = _best_contig_of_pairs(S, ords) if ords else {}
            agg = collections.defaultdict(lambda: dict(n096=0, n0995=0, n080=0, via=collections.Counter(),
                                                       contigs=collections.Counter(), genomes=collections.Counter()))
            for o, ident, cm, via, bg in hits:
                k = (lab[o], cm)
                a = agg[k]
                a["n080"] += 1
                if ident >= 0.96:
                    a["n096"] += 1
                    a["via"][via] += 1
                    a["genomes"][bg] += 1
                    a["contigs"][bc.get(o, "?")] += 1
                if ident >= 0.995:
                    a["n0995"] += 1
            for (lm_, cm), a in agg.items():
                top = a["contigs"].most_common(3)
                n = a["n096"]
                rows.append(dict(sample=S, arm=arm, left_out=lm_, credited=cm, pairs_ge080=a["n080"], pairs_ge096=n,
                                 pairs_ge0995=a["n0995"], via_grouped_ref=a["via"]["grouped_ref"],
                                 via_mag_contigs=a["via"]["mag_contigs"], best_genomes=";".join(
                                     f"{g}:{c}" for g, c in a["genomes"].most_common(3)),
                                 contigs_hit=len(a["contigs"]), left_out_contigs=n_contigs.get(lm_, 0),
                                 top_contig_share=(round(top[0][1] / n, 3) if n else ""),
                                 top_contigs=";".join(f"{c}({contig_len.get(c, 0)}bp):{k}" for c, k in top)))
        C.log(f"{S}: traced", "posthoc")
    rows.sort(key=lambda r: -r["pairs_ge096"])
    cols = ("sample", "arm", "left_out", "credited", "pairs_ge080", "pairs_ge096", "pairs_ge0995", "via_grouped_ref",
            "via_mag_contigs", "best_genomes", "contigs_hit", "left_out_contigs", "top_contig_share", "top_contigs")
    C.write_tsv(os.path.join(RES, "posthoc_trace.tsv"), rows, cols)
    tot = sum(r["pairs_ge096"] for r in rows)
    conc = sum(r["pairs_ge096"] for r in rows if r["top_contig_share"] != "" and r["top_contig_share"] >= 0.5)
    via = sum(r["via_grouped_ref"] for r in rows)
    print(f"false pairs >= 0.96: {tot}; via grouped refs {via} ({via / tot:.1%}); in (left-out, credited) pairs with "
          f">= 50% on one contig: {conc} ({conc / tot:.1%})")
    for r in rows[:12]:
        print({k: r[k] for k in ("sample", "left_out", "credited", "pairs_ge096", "pairs_ge0995", "via_grouped_ref",
                                 "contigs_hit", "left_out_contigs", "top_contig_share", "top_contigs")})


def _prod_hist(s):
    run = f"{E.ROOT}/{s}.combined_031/recruit"
    leaf, mol = CR.leaf_maps(f"{run}/db", f"{run}/plan.json")
    cnt = np.zeros(len(G), np.int64)
    for _o, ident, m, _w in CR.iter_calls(E.raw_path(s), leaf, mol):
        if m:
            for k, t in enumerate(G):
                if ident >= t:
                    cnt[k] += 1
    return s, cnt.tolist()


def cmd_transfer(_a):
    from scipy.optimize import nnls
    r = C.read_json(os.path.join(RES, "arms_result.json"))
    c = np.array([g["c"] for g in r["grid"]])
    f = np.array([g["f"] for g in r["grid"]])
    ss = sorted(os.path.basename(p).split(".")[0] for p in glob.glob(f"{E.ROOT}/*.combined_031")
                if os.path.exists(f"{p}/recruit/read_assignments.parquet"))
    with cf.ProcessPoolExecutor(4) as ex:
        per = dict(ex.map(_prod_hist, ss))
    P = np.array([sum(v[k] for v in per.values()) for k in range(len(G))], float)
    pool = sum(C.read_json(f"{E.ROOT}/{s}.combined_031/recruit/reads/job/job.json")["unbinned_pairs"] for s in ss)
    i95, i96 = G.index(0.995), G.index(0.96)
    M2 = np.array([[c[i95], f[i95]], [c[i96], f[i96]]])
    a2, b2 = np.linalg.solve(M2, P[[i95, i96]])
    W = np.diag(1 / P)                         # relative error
    (a, b), _ = nnls(W @ np.c_[c, f], W @ P)
    fit = a * c + b * f
    res = dict(created=C.now_ct(), note="POST HOC", grid=G, production_credited=P.astype(int).tolist(),
               unbinned_pool=int(pool), two_point=dict(own=a2, foreign=b2),
               nnls_rel=dict(own=a, foreign=b, fit=fit.round(0).tolist(),
                             rel_resid=((fit - P) / P).round(4).tolist()))
    C.write_json(os.path.join(RES, "posthoc_transfer.json"), res)
    print(f"pool {pool:,}; production credited: " + " ".join(f"{t}:{int(p):,}" for t, p in zip(G, P)))
    print(f"two-point (0.995, 0.96): own {a2:,.0f}, foreign {b2:,.0f}")
    print(f"NNLS (relative): own {a:,.0f}, foreign {b:,.0f}; rel. residuals " +
          " ".join(f"{t}:{x:+.2f}" for t, x in zip(G, res['nnls_rel']['rel_resid'])))


def cmd_quant(_a):
    vals = collections.Counter()
    for S in A.SAMPLES:
        with gzip.open(os.path.join(A.WORK, S, "heldout", "calls.reads.tsv.gz"), "rt") as fh:
            for line in fh:
                if line[0] == "#":
                    continue
                f = line.split("\t")
                if f[0] == "C" and f[4] and float(f[4]) > 0.9934:
                    vals[f[4]] += 1
    C.write_json(os.path.join(RES, "posthoc_quant.json"), dict(created=C.now_ct(), above_09934=dict(vals)))
    print("best_identity values > 0.9934 in the held-out calls:", dict(sorted(vals.items())))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("strata", "trace", "transfer", "quant"))
    a = ap.parse_args()
    dict(strata=cmd_strata, trace=cmd_trace, transfer=cmd_transfer, quant=cmd_quant)[a.cmd](a)
