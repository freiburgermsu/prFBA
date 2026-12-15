"""RULE.md amendment 9 (declared 2026-12-10 about 10:02 AM CST): what replaces k-means in the fold.

Arms (each folds once, through taxfold's matching cut to species and genus, onto the production fold targets):
  FG  genome units: amendment 8's (b), F-genus on the G1m genomes after the build
  FF  fragment units: each free informative fragment folds by step 8's best genome and identity, before the build
  FR  best-genome units: free informative fragments grouped by step 8's best genome, before the build
  FL  reference communities: Louvain on the step-8 top-hit co-occurrence graph, before the build
Measures 1-4 as declared. `run` does one half and a list of arms; `compare` adds half reproducibility.

Run from prFBA-taxfold/:
  python mag_pipeline/analysis/cpg_assign/amend9_folds.py run <pilot args> --labelled-from <parquet> --half even --arms FF
  python mag_pipeline/analysis/cpg_assign/amend9_folds.py compare --out <dir>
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

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..")))
from mag_pipeline import cluster as K         # noqa: E402
from mag_pipeline import cpg_algos as G       # noqa: E402
from mag_pipeline import cpg_assign as A      # noqa: E402

ARMS = ("FG", "FF", "FR", "FL")
EMPTY = (np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0))
KINDS = ("read_pair", "contig")
MAG_CLASSES = ("mag", "mag_pool", "mag_failed_qc")


def log(msg):
    print(f"[amend9 {time.strftime('%H:%M:%S')}] {msg}", flush=True)


class Tophits:
    """Step 8's top-hit record (status, best genome and identity, top-hit sets) on the context's genome ids."""

    def __init__(self, path, ctx):
        z = np.load(path, allow_pickle=True)
        gid = {g: i for i, g in enumerate(np.asarray(ctx.vocab, str))}
        tmap = np.array([gid.get(g, -1) for g in np.asarray(z["vocab"], str)], np.int64)
        assert len(z["status"]) == ctx.nfrag, (len(z["status"]), ctx.nfrag)
        self.status = np.asarray(z["status"])
        bg = np.asarray(z["best_g"]).astype(np.int64)
        self.best = np.where(bg >= 0, tmap[np.maximum(bg, 0)], -1)
        self.best_id = np.asarray(z["best_id"], np.float64)
        self.indptr = np.asarray(z["indptr"])
        self.gidx = tmap[np.asarray(z["gidx"]).astype(np.int64)]
        self.ok = (self.status == K.TH_OK) & (self.best >= 0)
        log(f"tophits: {int(self.ok.sum()):,} informative with a best genome; "
            f"{int((tmap < 0).sum())} tophits genomes not in the hits vocabulary")


class Matcher:
    """taxfold's matching of a unit (top genome, identity) to the fold targets, cached by (top, tier)."""

    def __init__(self, ctx, fin):
        self.T, self.lin, self.targets, _, self.own, tiers = fin
        self.t_lins = {x: [self.T.cap_lineage(self.lin.get(g), tiers.get(x)) for g in refs]
                       for x, refs in self.targets.items()}
        self.vocab = np.asarray(ctx.vocab, str)
        self.cache, self.split_cache = {}, {}

    def __call__(self, top, ident):
        tier = K.tier_of(ident)
        key = (int(top), tier)
        if key not in self.cache:
            top_lin = self.lin.get(self.vocab[top])
            ranks = tuple(r for r in self.T.allowed_ranks(tier) if r in G.GENUS_RANKS)
            rank, hit = self.T.match(top_lin, self.t_lins, ranks) if top_lin and ranks else (None, [])
            self.cache[key] = (rank, tuple(hit))
        return self.cache[key]

    def split(self, hit):
        if hit not in self.split_cache:
            self.split_cache[hit] = self.T.split(1.0, list(hit), self.own)
        return self.split_cache[hit]


def set_pins(ctx, pin):
    ctx.pinned = pin.copy()
    ctx.free = ctx.in_scope & ~ctx.pinned & ~ctx.ignored
    ctx.Hf = (sp.diags(ctx.free.astype(np.float32)) @ ctx.Hm).tocsr()
    ctx.Hf.eliminate_zeros()


def build(ctx, label):
    """G1m from scratch on the free fragments (as cpg_algos.run_variants)."""
    st = G.State(ctx, ctx.init_members)
    st.merge_sub = True
    cov_fixed = G.fixed_cover(ctx, st)
    elig = ctx.free & ctx.build & (ctx.omega > 0)
    picks = G.run_greedy(ctx, elig, np.where(elig, cov_fixed, 0.0), ~ctx.excluded, label)
    st.add_seeds([p["gid"] for p in picks], ctx.vocab)
    s0 = st.sims(ctx, True)
    cur = A.e_step(s0[0], s0[1], s0[3], EMPTY, st.nt)
    res = G.hard_em(ctx, st, cur, True, label)
    return st, res, len(picks)


def unit_identity_on_top(ctx, members, top):
    """Mean of Hm/Hc on the top genome over members that hit it (None if none)."""
    if not len(members):
        return None
    cols = np.full(len(members), top)
    m = np.asarray(ctx.Hm[members, cols]).ravel()
    c = np.asarray(ctx.Hc[members, cols]).ravel()
    hit = (m > 0) & (c > 0)
    return float((m[hit] / c[hit]).mean()) if hit.any() else None


def units_fr(ctx, th, okf):
    bm = okf & ctx.build
    unit_of = np.full(ctx.nfrag, -1, np.int64)
    unit_of[okf] = th.best[okf]
    s = np.bincount(th.best[bm], weights=th.best_id[bm], minlength=ctx.ng)
    n = np.bincount(th.best[bm], minlength=ctx.ng)
    units = {int(g): (int(g), (s[g] / n[g]) if n[g] else None) for g in np.unique(th.best[okf])}
    return unit_of, units, dict(units=len(units), units_without_build_members=int(sum(1 for g in units if not n[g])))


def units_fl(ctx, th, okf):
    import networkx as nx
    bm = okf & ctx.build
    rows = np.flatnonzero(bm)
    cnt = th.indptr[rows + 1] - th.indptr[rows]
    cols = np.concatenate([th.gidx[th.indptr[i]:th.indptr[i + 1]] for i in rows]) if len(rows) else np.zeros(0, int)
    rr = np.repeat(np.arange(len(rows)), cnt)
    keep = cols >= 0
    B = sp.csr_matrix((np.ones(int(keep.sum()), np.float64), (rr[keep], cols[keep])), shape=(len(rows), ctx.ng))
    B.sum_duplicates()
    B.data[:] = 1.0                                  # a genome once per fragment's top-hit set
    C = sp.triu(B.T @ B, k=1).tocoo()                # co-occurrence counts, each pair once
    gr = nx.Graph()
    gr.add_nodes_from(int(g) for g in np.unique(th.best[okf]))
    gr.add_weighted_edges_from(zip(C.row.tolist(), C.col.tolist(), C.data.tolist()))
    comms = sorted(nx.community.louvain_communities(gr, weight="weight", resolution=1.0, seed=0), key=min)
    comm_of = {g: ci for ci, cset in enumerate(comms) for g in cset}
    unit_of = np.full(ctx.nfrag, -1, np.int64)
    unit_of[okf] = np.array([comm_of[int(g)] for g in th.best[okf]], np.int64)
    best_cnt = collections.Counter(th.best[bm].tolist())
    units = {}
    for ci, cset in enumerate(comms):
        top = max(cset, key=lambda g: (best_cnt.get(g, 0), -int(ctx.gid_rank[g])))
        mem = np.flatnonzero(bm & (unit_of == ci))
        units[ci] = (int(top), unit_identity_on_top(ctx, mem, top))
    sizes = np.array([len(c) for c in comms])
    return unit_of, units, dict(units=len(comms), graph_nodes=gr.number_of_nodes(), graph_edges=gr.number_of_edges(),
                                community_size_p50_p90_p99_max=np.percentile(sizes, [50, 90, 99, 100]).tolist(),
                                singleton_communities=int((sizes == 1).sum()))


def run_arm(ctx0, arm, th, match):
    ctx = copy.copy(ctx0)                            # shallow: set_pins replaces masks and Hf, never mutates them
    t0 = time.time()
    info, unit_rows = {}, []
    if arm == "FG":
        set_pins(ctx, np.zeros(ctx.nfrag, bool))
        st, res, npk = build(ctx, arm)
        gsum, rows = G.fold_genus(ctx, st, res["sims"], G.fold_inputs(ctx))
        row_of = {n: i for i, n in enumerate(st.names)}
        folding = {row_of[r["genome"]]: r["fold_targets"].split(";") for r in rows if r["fold_rank"]}
        cf, ct, cw = st.cur
        folded = np.zeros(ctx.nfrag, bool)
        folded[cf[np.isin(ct, list(folding))]] = True
        f, t, w = G.move_to_folds(ctx, st, folding, match.own, match.T)
        live = [r for r in st.c_rows if st.alive[r] and st.mem[r]]
        genomes_after = len(live) - len(folding)
        info.update(picks=npk, genomes_before_fold=len(live), folding_units=len(folding),
                    fold_genus_by_rank=gsum["by_rank"], family_only_kept=gsum["family_only_kept"])
        unit_rows = [dict(unit=r["genome"], top=r["top"], tier=r["tier"], identity=r["identity"],
                          fold_rank=r["fold_rank"], fold_targets=r["fold_targets"]) for r in rows]
    else:
        okf = ctx.in_scope & ~ctx.ignored & th.ok
        t_of = {n: i for i, n in enumerate(ctx.tnames)}
        f_, t_, w_ = [], [], []
        if arm == "FF":                              # a fragment is its own unit
            idx = np.flatnonzero(okf)
            hits = [match(g, x)[1] for g, x in zip(th.best[idx], th.best_id[idx])]
            pin = np.zeros(ctx.nfrag, bool)
            for i, h in zip(idx, hits):
                if h:
                    pin[i] = True
                    for x, ww in match.split(h).items():
                        f_.append(i)
                        t_.append(t_of[x])
                        w_.append(ww)
            tiers = collections.Counter(K.tier_of(x) for x in th.best_id[idx])
            info.update(units=len(idx), folding_units=int(pin.sum()), unit_tiers=dict(tiers))
        else:
            unit_of, units, uinfo = (units_fr if arm == "FR" else units_fl)(ctx, th, okf)
            info.update(uinfo)
            utg = {}
            nfr = collections.Counter(unit_of[okf].tolist())
            for u, (top, ident) in units.items():
                rank, hit = match(top, ident)
                utg[u] = hit
                unit_rows.append(dict(unit=u, top=str(ctx.vocab[top]), tier=K.tier_of(ident), identity=ident,
                                      fold_rank=rank or "", fold_targets=";".join(hit), fragments=nfr.get(u, 0)))
            fold_units = np.array(sorted(u for u, h in utg.items() if h), np.int64)
            pin = okf & np.isin(unit_of, fold_units)
            for i in np.flatnonzero(pin):
                for x, ww in match.split(utg[int(unit_of[i])]).items():
                    f_.append(i)
                    t_.append(t_of[x])
                    w_.append(ww)
            info.update(folding_units=int(len(fold_units)),
                        unit_tiers=dict(collections.Counter(r["tier"] for r in unit_rows)))
        set_pins(ctx, pin)
        st, res, npk = build(ctx, arm)
        cf, ct, cw = st.cur
        f = np.concatenate([np.array(f_, np.int64), cf])
        t = np.concatenate([np.array(t_, np.int64), ct])
        w = np.concatenate([np.array(w_, np.float64), cw])
        folded = pin
        genomes_after = int(sum(1 for r in st.c_rows if st.alive[r] and st.mem[r]))
        info.update(picks=npk)
    info["converged"] = res.get("converged")
    info["em_iterations"] = res.get("iterations")
    return dict(st=st, f=f, t=t, w=w, folded=folded, genomes_after=genomes_after, info=info,
                unit_rows=unit_rows, seconds=round(time.time() - t0, 1))


def measures(r, ctx, th, match, kfold):
    st, f, t, w, folded = r["st"], r["f"], r["t"], r["w"], r["folded"]
    names = np.asarray(st.names, dtype=object)
    classes = np.asarray(st.classes, dtype=object)
    out = dict(genomes_after_fold=r["genomes_after"], seconds=r["seconds"], **r["info"])
    lab = ctx.labelled
    test = ctx.test & ~lab
    is_mag = np.isin(classes[t], MAG_CLASSES)

    # 1 labelled pairs (with step-8 hits): own MAG, other MAG, `_c` genome, unassigned
    lm = np.asarray(ctx.X["labelled_mag"], dtype=object)
    lh = lab & (ctx.omega > 0)
    nl = int(lh.sum())
    sel = lh[f]
    own_ = sel & (names[t] == lm[f])
    lab1 = dict(n=nl, own_mag=float(w[own_].sum()) / max(nl, 1),
                own_mag_via_fold=float(w[own_ & folded[f]].sum()) / max(nl, 1),
                other_mag=float(w[sel & is_mag & ~own_].sum()) / max(nl, 1),
                c_genome=float(w[sel & ~is_mag].sum()) / max(nl, 1),
                ignored_uninformative=int((lh & ctx.ignored).sum()))
    lab1["unassigned"] = 1.0 - lab1["own_mag"] - lab1["other_mag"] - lab1["c_genome"]
    lab1["by_mag"] = {}
    for m, n in collections.Counter(lm[lh].tolist()).most_common(3):
        sm = sel & (lm[f] == m)
        lab1["by_mag"][m] = dict(n=n, own=float(w[sm & (names[t] == m)].sum()) / n,
                                 other_mag=float(w[sm & is_mag & (names[t] != m)].sum()) / n,
                                 c_genome=float(w[sm & ~is_mag].sum()) / n)
    out["labelled"] = lab1

    # 2 unit purity: folded test fragments at species-tier best identity with a GTDB genus
    tgen = {m: {(match.lin.get(g) or {}).get("genus") for g in refs} - {None} for m, refs in match.targets.items()}
    fm = folded[f] & test[f] & is_mag
    vocab = np.asarray(ctx.vocab, str)
    bad = tot = 0.0
    for i, tt, ww in zip(f[fm], t[fm], w[fm]):
        if th.best[i] < 0 or th.best_id[i] < 0.95 - K.TIER_TOL:
            continue
        gen = (match.lin.get(vocab[th.best[i]]) or {}).get("genus")
        if not gen:
            continue
        tot += ww
        bad += ww * (gen not in tgen.get(names[tt], set()))
    out["purity"] = dict(weight=tot, wrong_genus_share=(bad / tot) if tot else None)

    # 3 reproducibility input: best genome -> majority fold-target set of its folded test fragments
    sets = collections.defaultdict(set)
    for i, tt in zip(f[fm], t[fm]):
        sets[int(i)].add(names[tt])
    per = collections.defaultdict(collections.Counter)
    for i, s_ in sets.items():
        if th.best[i] >= 0:
            per[vocab[th.best[i]]][";".join(sorted(s_))] += 1
    out["_repro"] = {g: sorted(c.items(), key=lambda kv: (-kv[1], kv[0]))[0][0] for g, c in per.items()}

    # 4 descriptive: folded, Ω share after the fold, k-means agreement
    sims = A.target_sims(ctx.Hm, A.incidence_matrix(st.mem, ctx.ng, st.nt))
    v = A.lookup(sims[0], sims[1], sims[2], f, t, st.nt)
    for k in KINDS:
        base = test & (ctx.kind == k) & (ctx.omega > 0)
        om = max(float(ctx.omega[base].sum()), 1.0)
        s_ = base[f]
        out[f"test_{k}_share_omega_after_fold"] = float((w[s_] * v[s_]).sum()) / om
        out[f"test_{k}_folded"] = dict(n=int((folded & base).sum()), of=int(base.sum()),
                                       omega_share=float(ctx.omega[folded & base].sum()) / om)
    if kfold is not None:
        kf, ktg = kfold
        m = kf & test
        agree = sum(ww for i, tt, ww in zip(f[fm], t[fm], w[fm]) if m[i] and names[tt] in ktg.get(int(i), ()))
        out["kmeans_fold"] = dict(kmeans_folded_test=int(m.sum()), arm_folded_test=int((folded & test).sum()),
                                  both_folded=int((m & folded).sum()),
                                  arm_sends_kmeans_folded_to_a_kmeans_target=agree / max(int(m.sum()), 1))
    return out


def kmeans_fold(a, half, nfrag):
    """(mask, {fid: fold targets}) of the k-means (taxfold) fold in the pilot context. Descriptive only."""
    aa = copy.copy(a)
    aa.prod, aa.no_kmeans, aa.labelled_from = False, False, None
    c = G.Ctx(aa, half)
    assert c.nfrag == nfrag, (c.nfrag, nfrag)
    f, t, _ = c.init_pinned
    fold = c.in_scope & np.isin(c.dest.astype(str), ("fold_pass", "fold_fail"))
    tg = collections.defaultdict(set)
    for i, tt in zip(f, t):
        if fold[i]:
            tg[int(i)].add(c.tnames[tt])
    log(f"k-means fold ({half}): {int(fold.sum()):,} fragments")
    return fold, tg


def cmd_run(a):
    os.makedirs(a.out, exist_ok=True)
    ap_ = copy.copy(a)
    ap_.prod, ap_.no_kmeans, ap_.taxfold_dir = True, False, None   # production fold targets
    ctx = G.Ctx(ap_, a.half)
    kfold = kmeans_fold(a, a.half, ctx.nfrag) if a.taxfold_dir else None
    th = Tophits(a.tophits, ctx)
    match = Matcher(ctx, G.fold_inputs(ctx))
    log(f"{a.half}: labelled {int(ctx.labelled.sum()):,} (with hits {int((ctx.labelled & (ctx.omega > 0)).sum()):,}), "
        f"fold targets {len(match.targets)}, free {int(ctx.free.sum()):,}, ignored {int(ctx.ignored.sum()):,}")
    for arm in a.arms.split(","):
        r = run_arm(ctx, arm, th, match)
        res = measures(r, ctx, th, match, kfold)
        res.update(arm=arm, half=a.half, c0=ctx.X.get("c0"), fold_targets=len(match.targets))
        json.dump(res, open(os.path.join(a.out, f"arm_{arm}_{a.half}.json"), "w"), indent=1, default=str)
        ctx.pd.DataFrame(r["unit_rows"]).to_csv(os.path.join(a.out, f"units_{arm}_{a.half}.tsv"), sep="\t",
                                                index=False)
        log(f"{arm} {a.half} done in {r['seconds']} s: "
            + json.dumps({k: v for k, v in res.items() if k != "_repro"}, default=str)[:900])


def cmd_compare(a):
    out = {}
    for arm in ARMS:
        d = {}
        for half in ("even", "odd"):
            p = os.path.join(a.out, f"arm_{arm}_{half}.json")
            if os.path.exists(p):
                d[half] = json.load(open(p))
        if len(d) < 2:
            continue
        e, o = d["even"]["_repro"], d["odd"]["_repro"]
        both = sorted(set(e) & set(o))
        same = sum(e[g] == o[g] for g in both)
        out[arm] = dict(best_genomes_folded_even=len(e), odd=len(o), in_both=len(both), same_target_set=same,
                        same_share=same / max(len(both), 1), folded_in_one_half_only=len(set(e) ^ set(o)))
    json.dump(out, open(os.path.join(a.out, "reproducibility.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    for k in ("--run-dir", "--work", "--out", "--tophits", "--labelled-from", "--half"):
        r.add_argument(k, required=True)
    for k in ("--taxfold-dir", "--cpg-dir", "--cpg-hits-dir", "--exclude-credited-from"):
        r.add_argument(k)
    r.add_argument("--mag-refs", default="groups")
    r.add_argument("--censor-n", type=int, default=1000)
    r.add_argument("--unpin-ranks", nargs="*", default=[])
    r.add_argument("--uninformative", default="ignore")
    r.add_argument("--subsample", type=float, default=None)
    r.add_argument("--min-n", type=int, default=None)
    r.add_argument("--min-bp", type=float, default=None)
    r.add_argument("--arms", default=",".join(ARMS))
    c = sub.add_parser("compare")
    c.add_argument("--out", required=True)
    a = ap.parse_args()
    {"run": cmd_run, "compare": cmd_compare}[a.cmd](a)


if __name__ == "__main__":
    main()
