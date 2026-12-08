"""The §9 extension of the read-credit tier arms (option C; Andrew 2026-12-08 ~1:35 PM CST). Rule frozen in README §9
before any extension output (~1:40 PM CST).

  ext.py list        write /mnt/hot/read_credit_tiers/ext_samples.txt: the 33 runs beyond arms.SAMPLES with >= 2 test MAGs
  ext.py bymag S     per-MAG own / false / wrong-MAG counts of one sample (same semantics as arms.py score)
  ext.py support S   closest creditable (target-leaf) genome of each left-out MAG (support_target.py's definition)
  ext.py score       the frozen worst-case rule over all runs with arms (the 6 of §7 + the new ones) and the reports §9 lists
  ext.py trace       the relatives / shared-sequence trace of the new runs (posthoc.py trace)
Outputs under results/ext/.
"""
import argparse, collections, csv, os, sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "/home/freiburger/Documents/prFBA")
sys.path.insert(0, HERE)
from mag_pipeline import common as C  # noqa: E402
import arms as A  # noqa: E402

G = A.GRID
OUT = os.path.join(A.RESULTS, "ext")
LIST = os.path.join(A.WORK, "ext_samples.txt")
CUT, CUT_SENS, MIN_CONGENER = 85, 80, 20
BYMAG_COLS = ["sample", "mag", "n_own", "n_leave"] + [f"{x}@{t}" for x in ("own", "false", "wrong") for t in G]


def new_samples():
    return [l.strip() for l in open(LIST) if l.strip()]


def cmd_list(_a):
    sets = C.read_json(os.path.join(A.WORK, "sets.json"))
    new = [S for S in A.all_runs() if S not in A.SAMPLES]
    miss = [S for S in new if S not in sets]
    if miss:
        raise SystemExit(f"sets missing for {miss}: run arms.py sets first")
    keep = [S for S in new if len(sets[S]["M"]) >= 2]
    with open(LIST, "w") as fh:
        fh.write("".join(S + "\n" for S in keep))
    print(f"{len(keep)} runs with arms; {sum(len(sets[S]['M']) for S in keep)} test MAGs; without: "
          f"{[S for S in new if S not in keep]}")


def cmd_bymag(a):
    """arms.py cmd_score's per-MAG loop for one sample."""
    S = a.sample
    ho, hm, lo, lm = A.load_labels(S)
    st = A.sets_of(S)
    H_ = A.arm_calls(S, "heldout")
    cnt = {m: dict(n_own=0, own=np.zeros(len(G), int), wrong=np.zeros(len(G), int), n_leave=0,
                   false=np.zeros(len(G), int)) for m in st["M"]}
    for o, m in zip(ho.tolist(), hm.tolist()):
        r = cnt[m]
        r["n_own"] += 1
        v = H_.get(o)
        if v:
            ident, cm = v
            for k, t in enumerate(G):
                if ident >= t:
                    if cm == m:
                        r["own"][k] += 1
                    else:
                        r["wrong"][k] += 1
    for arm in ("leaveA", "leaveB"):
        L_ = A.arm_calls(S, arm)
        setm = set(st[arm[-1]])
        for o, m in zip(lo.tolist(), lm.tolist()):
            if m not in setm:
                continue
            r = cnt[m]
            r["n_leave"] += 1
            v = L_.get(o)
            if v:
                for k, t in enumerate(G):
                    if v[0] >= t:
                        r["false"][k] += 1
    rows = [dict(sample=S, mag=m, n_own=r["n_own"], n_leave=r["n_leave"],
                 **{f"own@{t}": int(r["own"][k]) for k, t in enumerate(G)},
                 **{f"false@{t}": int(r["false"][k]) for k, t in enumerate(G)},
                 **{f"wrong@{t}": int(r["wrong"][k]) for k, t in enumerate(G)}) for m, r in cnt.items()]
    os.makedirs(os.path.join(OUT, "by_mag"), exist_ok=True)
    C.write_tsv(os.path.join(OUT, "by_mag", f"{S}.tsv"), rows, BYMAG_COLS)
    A.log(f"{S}: by-MAG counts written ({len(rows)} MAGs)")


def cmd_support(a):
    import support_target as ST
    rows = ST.one(a.sample, "leaveA") + ST.one(a.sample, "leaveB")
    os.makedirs(os.path.join(OUT, "support"), exist_ok=True)
    C.write_tsv(os.path.join(OUT, "support", f"{a.sample}.tsv"), rows, ST.COLS)
    A.log(f"{a.sample}: support written ({sum(r['best_target_ani'] >= CUT for r in rows)} congener MAGs)")


def _load(samples_new):
    bm = list(csv.DictReader(open(os.path.join(A.RESULTS, "by_mag.tsv")), delimiter="\t"))
    st = list(csv.DictReader(open(os.path.join(A.RESULTS, "support_target.tsv")), delimiter="\t"))
    for S in samples_new:
        bm += list(csv.DictReader(open(os.path.join(OUT, "by_mag", f"{S}.tsv")), delimiter="\t"))
        st += list(csv.DictReader(open(os.path.join(OUT, "support", f"{S}.tsv")), delimiter="\t"))
    sup = {(r["sample"], r["mag"]): r for r in st}
    miss = [(r["sample"], r["mag"]) for r in bm if (r["sample"], r["mag"]) not in sup]
    if miss:
        raise SystemExit(f"support missing for {miss[:5]}")
    D = dict(sample=np.array([r["sample"] for r in bm]), mag=np.array([r["mag"] for r in bm]),
             own=np.array([[int(r[f"own@{t}"]) for t in G] for r in bm]),
             fal=np.array([[int(r[f"false@{t}"]) for t in G] for r in bm]),
             wr=np.array([[int(r[f"wrong@{t}"]) for t in G] for r in bm]),
             n_own=np.array([int(r["n_own"]) for r in bm]), n_le=np.array([int(r["n_leave"]) for r in bm]),
             tani=np.array([float(sup[(r["sample"], r["mag"])]["best_target_ani"]) for r in bm]))
    return D


def _argmax(v):
    return max(range(len(G)), key=lambda k: (round(float(v[k]), 12), G[k]))


def worst_case(c, fs):
    """§9: t_P = argmax min_s Q_s; t_L = argmax_{t<t_P} min_s N_s (None when max <= 0). Returns kP, kL, Qmin, Nmin."""
    Qmin = np.min([c - 5 * f for f in fs], axis=0)
    kP = _argmax(Qmin)
    Nmin = {k: min((c[k] - c[kP]) - (f[k] - f[kP]) for f in fs) for k in range(kP)}
    kL = None
    if Nmin and max(Nmin.values()) > 0:
        kL = max(Nmin, key=lambda k: (round(Nmin[k], 12), G[k]))
    return kP, kL, Qmin, Nmin


def _rates(D, idx, cut):
    c = D["own"][idx].sum(0) / D["n_own"][idx].sum()
    cg = idx[D["tani"][idx] >= cut]
    di = idx[D["tani"][idx] < cut]
    fc = D["fal"][cg].sum(0) / max(1, D["n_le"][cg].sum())
    fd = D["fal"][di].sum(0) / max(1, D["n_le"][di].sum())
    return c, fc, fd, cg, di


def _rule(D, idx, cut):
    c, fc, fd, cg, di = _rates(D, idx, cut)
    fs = [f for f, g in ((fc, cg), (fd, di)) if g.size]
    kP, kL, Qmin, Nmin = worst_case(c, fs)
    return dict(t_P=G[kP], t_L=(G[kL] if kL is not None else None), n_congener=int(cg.size), n_distant=int(di.size),
                congener_pairs=int(D["n_le"][cg].sum()), distant_pairs=int(D["n_le"][di].sum()),
                c=c.round(6).tolist(), f_congener=fc.round(6).tolist(), f_distant=fd.round(6).tolist(),
                Q_congener=(c - 5 * fc).round(4).tolist(), Q_distant=(c - 5 * fd).round(4).tolist(),
                Q_min=Qmin.round(4).tolist()), kP, cg, di


def cmd_score(_a):
    new = [S for S in new_samples() if os.path.exists(os.path.join(OUT, "by_mag", f"{S}.tsv"))
           and os.path.exists(os.path.join(OUT, "support", f"{S}.tsv"))]
    left_out = [S for S in new_samples() if S not in new]
    D = _load(new)
    allidx = np.arange(D["mag"].size)
    newidx = np.flatnonzero(np.isin(D["sample"], new))
    prim, kP, cg, di = _rule(D, allidx, CUT)
    rep = _rule(D, newidx, CUT)[0] if newidx.size else dict(t_P=None, t_L=None, n_congener=0, n_distant=0)
    sens, _, _, _ = _rule(D, allidx, CUT_SENS)
    # bootstrap: MAGs resampled within strata; c from all MAGs resampled
    rng = np.random.default_rng(0)
    bP, bL = collections.Counter(), collections.Counter()
    for _ in range(1000):
        a = rng.choice(cg, cg.size) if cg.size else cg
        b = rng.choice(di, di.size)
        al = rng.integers(0, allidx.size, allidx.size)
        cb = D["own"][al].sum(0) / D["n_own"][al].sum()
        fs = [D["fal"][x].sum(0) / D["n_le"][x].sum() for x in (a, b) if x.size]
        p, l_, _, _ = worst_case(cb, fs)
        bP[G[p]] += 1
        bL[G[l_] if l_ is not None else None] += 1
    near = {G[k] for k in (kP - 1, kP, kP + 1) if 0 <= k < len(G)}
    mass = sum(v for t, v in bP.items() if t in near) / 1000
    # leave one congener MAG out
    loo = collections.Counter()
    for i in cg:
        r, _, _, _ = _rule(D, allidx[allidx != i], CUT)
        loo[r["t_P"]] += 1
    # frozen §7 pooled rule on the same data
    c = D["own"].sum(0) / D["n_own"].sum()
    f = D["fal"].sum(0) / D["n_le"].sum()
    k7P, k7L, _, _ = A.choose(c, f)
    # concentration of the congener false pairs at t_P
    fp = sorted(((int(D["fal"][i, kP]), str(D["sample"][i]), str(D["mag"][i]), float(D["tani"][i])) for i in cg),
                reverse=True)
    tot = sum(x[0] for x in fp)
    guards = []
    if cg.size < MIN_CONGENER:
        guards.append(f"only {cg.size} congener MAGs (< {MIN_CONGENER}): congener stratum unsupported")
    if G[kP] in (G[0], G[-1]):
        guards.append(f"t_P at the grid edge ({G[kP]})")
    if mass < 0.5:
        guards.append(f"bootstrap mass on t_P and neighbours {mass:.2f} < 0.5")
    if rep["t_P"] is not None and abs(G.index(rep["t_P"]) - kP) > 1:
        guards.append(f"replication on the new runs gives t_P {rep['t_P']}, more than one grid step from {G[kP]}")
    res = dict(created=C.now_ct(), rule="README §9 (worst case over congener/distant strata, cut 85)",
               runs_with_arms=6 + len(new), new_runs=new, new_runs_left_out=left_out, n_mags=int(allidx.size),
               t_P=prim["t_P"], t_L=prim["t_L"], primary=prim,
               bootstrap=dict(t_P=dict(sorted(bP.items())), t_L={str(k): v for k, v in sorted(bL.items(), key=str)},
                              mass_on_t_P_and_neighbours=mass),
               replication_new_only=dict(t_P=rep["t_P"], t_L=rep["t_L"], n_congener=rep["n_congener"],
                                         n_distant=rep["n_distant"]),
               leave_one_congener_out_t_P=dict(sorted(loo.items())),
               sensitivity_cut80=dict(t_P=sens["t_P"], t_L=sens["t_L"], n_congener=sens["n_congener"]),
               frozen_pooled_rule_s7=dict(t_P=G[k7P], t_L=(G[k7L] if k7L != k7P else None)),
               congener_false_at_t_P=dict(total=tot, top1_share=round(fp[0][0] / tot, 3) if tot else None,
                                          top5_share=round(sum(x[0] for x in fp[:5]) / tot, 3) if tot else None,
                                          n_mags_with_any=sum(1 for x in fp if x[0])),
               held_out_wrong_mag=dict(zip(map(str, G), D["wr"].sum(0).tolist())),
               guards=guards)
    os.makedirs(OUT, exist_ok=True)
    C.write_json(os.path.join(OUT, "ext_result.json"), res)
    A.log(f"ext score: t_P {res['t_P']}, t_L {res['t_L']}; congener {prim['n_congener']}, distant {prim['n_distant']}; "
          f"replication {rep['t_P']}/{rep['t_L']}; bootstrap {dict(bP)}; LOO {dict(loo)}; §7 rule "
          f"{res['frozen_pooled_rule_s7']}; cut80 {sens['t_P']}/{sens['t_L']}; guards {guards}")


def cmd_trace(_a):
    import posthoc as PH
    PH.RES = OUT
    A.SAMPLES = [S for S in new_samples() if os.path.exists(os.path.join(OUT, "by_mag", f"{S}.tsv"))]
    PH.cmd_trace(None)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    sp.add_parser("list").set_defaults(fn=cmd_list)
    for nm, fn in (("bymag", cmd_bymag), ("support", cmd_support)):
        p = sp.add_parser(nm)
        p.add_argument("sample", choices=A.all_runs())
        p.set_defaults(fn=fn)
    sp.add_parser("score").set_defaults(fn=cmd_score)
    sp.add_parser("trace").set_defaults(fn=cmd_trace)
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    a.fn(a)
