"""Consistent assignment of step-8 pool fragments to genomes in sequence space
(analysis/cpg_assign/RULE.md, declared 2026-12-09 about 10:57 AM CST).

Read-only on the run dir and on the taxfold, cluster_pgenome and cpg_hits outputs; writes only --work and --out.
Never calls refdb.manifest_info() or fragments.estimate().

Stages (run from prFBA/):
  hits  step 8's PAFs (REFDB) + the new PAFs (28 MAGs + 22 step-1 references) -> <work>/hits.npz
  run   checks C0/C1, the static 2x2, the iterative E/M -> <out>/
"""
import argparse
import array
import collections
import json
import os
import time

import numpy as np
import scipy.sparse as sp

from . import common as C
from . import cluster as K

STAGE = "cpg_assign"
SUPPORT_REL, MAX_REFS, FLOOR = 0.5, 5, 0.01
STOP_SHARE, MAX_ITER = 0.001, 30


def log(msg):
    C.log(msg, STAGE)


# ============================================================================ hits
def iter_matches(paf, kind):
    """(pool index, {gid: (score, matches, cols)}) per fragment; read pairs r<j>/1, r<j>/2 merged."""
    if kind == "contig":
        for q, _, blocks in K.iter_paf_runs(paf):
            yield int(q[1:]), K.genome_hits(blocks)
        return
    cur, mates = None, []
    for q, _, blocks in K.iter_paf_runs(paf):
        j = int(q.rpartition("/")[0][1:])
        if j != cur:
            if cur is not None:
                yield cur, K.merge_mates(*mates)
            cur, mates = j, []
        mates.append(K.genome_hits(blocks))
    if cur is not None:
        yield cur, K.merge_mates(*mates)


def build_hits(sources, n_contigs, out_npz):
    """sources: [(paf, kind, source id)] -> npz with f, g, m, c, s and the gid vocabulary.
    f = pool contig index, or n_contigs + pool pair index."""
    vocab = {}
    buf = {k: array.array(t) for k, t in (("f", "l"), ("g", "l"), ("m", "f"), ("c", "f"), ("s", "b"))}
    for paf, kind, src in sources:
        t0, n = time.time(), 0
        for i, h in iter_matches(paf, kind):
            f = i if kind == "contig" else n_contigs + i
            n += 1
            for g, (_, m, c) in h.items():
                if m <= 0:
                    continue
                buf["f"].append(f)
                buf["g"].append(vocab.setdefault(g, len(vocab)))
                buf["m"].append(m)
                buf["c"].append(c)
                buf["s"].append(src)
        log(f"{os.path.basename(paf)} (source {src}): {n:,} fragments, {time.time() - t0:.0f} s")
    names = np.array(sorted(vocab, key=vocab.get), dtype=object)
    np.savez(out_npz, f=np.frombuffer(buf["f"], np.int64), g=np.frombuffer(buf["g"], np.int64),
             m=np.frombuffer(buf["m"], np.float32), c=np.frombuffer(buf["c"], np.float32),
             s=np.frombuffer(buf["s"], np.int8), vocab=names.astype(str))


# ============================================================================ core
def target_sims(Hm, inc, centrality=False):
    """Hm: CSR (fragments x gids) matched bases; inc: CSR (gids x targets) 0/1 membership.
    -> (f, t, v) sorted by f then t with v = max over the target's gids of Hm[f, g] (> 0 only).
    centrality=True (amendment 1, V2): inc holds c_t(g) in [0, 1] and v = max of Hm[f, g] + 0.5 c_t(g) in float64,
    so matched bases (integers) decide first and the realizing reference's centrality breaks exact ties;
    floor(v) is the similarity."""
    coo = Hm.tocoo()
    nt = inc.shape[1]
    starts = inc.indptr[coo.col]
    cnt = inc.indptr[coo.col + 1] - starts
    keep = cnt > 0
    rows, vals, starts, cnt = coo.row[keep], coo.data[keep], starts[keep], cnt[keep]
    if not len(rows):
        e = np.zeros(0, np.int64)
        return e, e, np.zeros(0, np.float64 if centrality else np.float32)
    tot = int(cnt.sum())
    offs = np.repeat(starts - np.concatenate([[0], np.cumsum(cnt)[:-1]]), cnt) + np.arange(tot)
    rt = inc.indices[offs].astype(np.int64)
    rf = np.repeat(rows.astype(np.int64), cnt)
    rv = np.repeat(vals, cnt)
    if centrality:
        rv = rv.astype(np.float64) + 0.5 * inc.data[offs].astype(np.float64)
    key = rf * nt + rt
    order = np.argsort(key, kind="stable")
    key, rv = key[order], rv[order]
    uk, first = np.unique(key, return_index=True)
    return uk // nt, uk % nt, np.maximum.reduceat(rv, first)


def run_starts(sorted_ids):
    """Start offsets of runs of equal values in a sorted array, and the run values."""
    if not len(sorted_ids):
        return np.zeros(0, np.int64), sorted_ids
    st = np.flatnonzero(np.concatenate([[True], sorted_ids[1:] != sorted_ids[:-1]]))
    return st, sorted_ids[st]


def best_and_ties(sf, st, sv):
    """Per fragment the best similarity and the tie mask over the (sf, st, sv) rows."""
    starts, frs = run_starts(sf)
    best = np.maximum.reduceat(sv, starts) if len(sv) else sv
    lens = np.diff(np.concatenate([starts, [len(sf)]]))
    best_row = np.repeat(best, lens)
    return frs, best, sv == best_row


def best_second(sf, sv, nfrag):
    """Per fragment the best and the runner-up target similarity (0 when there is no runner-up)."""
    o = np.lexsort((-sv, sf))
    f, v = sf[o], sv[o]
    starts, frs = run_starts(f)
    best, second = np.zeros(nfrag), np.zeros(nfrag)
    if len(f):
        best[frs] = v[starts]
        lens = np.diff(np.concatenate([starts, [len(f)]]))
        two = lens >= 2
        second[frs[two]] = v[starts[two] + 1]
    return best, second


def e_step(sf, st, sv, cur, nt):
    """Assign every fragment with a similarity to its argmax targets. Ties are sticky: when current targets are in the
    tie set, the fragment keeps them (weights renormalized); otherwise its weight is split uniformly over the tie set.
    cur = (f, t, w). Returns the new (f, t, w), sorted by f then t."""
    _, _, tie = best_and_ties(sf, st, sv)
    tf, tt = sf[tie], st[tie]
    tkey = tf * nt + tt
    cf, ct, cw = cur
    ckey = cf * nt + ct
    inside = np.isin(ckey, tkey)
    kf, kt, kw = cf[inside], ct[inside], cw[inside]
    kept_frags = np.unique(kf)
    if len(kf):
        o = np.argsort(kf, kind="stable")
        kf, kt, kw = kf[o], kt[o], kw[o]
        s, _ = run_starts(kf)
        tot = np.add.reduceat(kw, s)
        kw = kw / np.repeat(tot, np.diff(np.concatenate([s, [len(kf)]])))
    rest = ~np.isin(tf, kept_frags)
    rf, rt = tf[rest], tt[rest]
    s, _ = run_starts(rf)
    n = np.diff(np.concatenate([s, [len(rf)]]))
    rw = np.repeat(1.0 / np.maximum(n, 1), n)
    nf = np.concatenate([kf, rf])
    ntg = np.concatenate([kt, rt])
    nw = np.concatenate([kw, rw])
    o = np.lexsort((ntg, nf))
    return nf[o], ntg[o], nw[o]


def moved(old, new, nt, n_frag):
    """Per-fragment total-variation distance between two assignments; unassigned is its own target (nt)."""
    def full(a):
        f, t, w = a
        miss = np.setdiff1d(np.arange(n_frag), f)
        return (np.concatenate([f, miss]), np.concatenate([t, np.full(len(miss), nt)]),
                np.concatenate([w, np.ones(len(miss))]))
    of, ot, ow = full(old)
    nf, ntt, nw = full(new)
    key = np.concatenate([of * (nt + 1) + ot, nf * (nt + 1) + ntt])
    w = np.concatenate([-ow, nw])
    uk, inv = np.unique(key, return_inverse=True)
    d = np.zeros(len(uk))
    np.add.at(d, inv, w)
    dist = np.zeros(n_frag)
    np.add.at(dist, uk // (nt + 1), np.abs(d))
    return 0.5 * dist


def lookup(sf, st, sv, f, t, nt):
    """sim(f, t) for assignment pairs (0 where absent)."""
    key = sf * nt + st
    q = f * nt + t
    pos = np.searchsorted(key, q)
    pos = np.minimum(pos, max(len(key) - 1, 0))
    hit = (len(key) > 0) & (key[pos] == q) if len(key) else np.zeros(len(q), bool)
    return np.where(hit, sv[pos] if len(sv) else 0.0, 0.0)


def m_step(af, at, aw, use, c_rows, Hm, Hc, bp, excluded, gid_rank, exclusive=True,
           support_rel=SUPPORT_REL, max_refs=MAX_REFS, floor=FLOOR, return_scores=False):
    """Rebuild the `_c` genomes from members (assignment rows with use=True on fragment and target in c_rows).
    c_rows: target index of each `_c` genome (sorted by key). Returns ({row position: [gid indices]}, reasons) with
    reasons[row position] in kept / no_members / no_candidate / below_floor."""
    nC = len(c_rows)
    size = int(max(at.max() if len(at) else 0, c_rows.max() if nC else 0)) + 1
    pos_of = np.full(size, -1)
    pos_of[c_rows] = np.arange(nC)
    p = pos_of[at] if len(at) else at
    sel = use & (p >= 0)
    A = sp.csr_matrix((aw[sel], (p[sel], af[sel])), shape=(nC, Hm.shape[0]))
    den = np.asarray(A @ bp).ravel()
    num = (A @ Hm).tocsr()
    numc = (A @ Hc).tocsr()
    for x in (num, numc):
        x.sum_duplicates()
        x.sort_indices()
    if not (np.array_equal(num.indptr, numc.indptr) and np.array_equal(num.indices, numc.indices)):
        raise ValueError("matches and aligned-columns products differ in sparsity")
    nz = num.tocoo()
    r, g, m, cols = nz.row, nz.col, nz.data, numc.data
    ok = (~excluded[g]) & (m > 0)
    r, g, m, cols = r[ok], g[ok], m[ok], cols[ok]
    S = m / den[r]
    ident = np.where(cols > 0, m / np.maximum(cols, 1e-9), 0.0)
    if exclusive:
        o = np.lexsort((r, -S, g))                  # per gid: highest S first, then lowest row
        g_s = g[o]
        first = np.concatenate([[True], g_s[1:] != g_s[:-1]]) if len(g_s) else np.zeros(0, bool)
        win = o[first]
        r, g, S, ident = r[win], g[win], S[win], ident[win]
    o = np.lexsort((gid_rank[g], -ident, -S, r))
    r, g, S = r[o], g[o], S[o]
    out, reasons, scores = {}, {}, {}
    starts, rows = run_starts(r)
    ends = np.concatenate([starts[1:], [len(r)]])
    for a, b, row in zip(starts, ends, rows):
        top = S[a]
        if top < floor:
            reasons[int(row)] = "below_floor"
            continue
        thr = support_rel * top - 1e-12
        pairs = [(int(x), float(s)) for x, s in zip(g[a:b], S[a:b]) if s >= thr][:max_refs]
        out[int(row)] = [x for x, _ in pairs]
        scores[int(row)] = [s for _, s in pairs]
        reasons[int(row)] = "kept"
    has_members = den > 0
    for row in range(nC):
        if row not in reasons:
            reasons[row] = "no_candidate" if has_members[row] else "no_members"
    if return_scores:
        return out, reasons, scores
    return out, reasons


# ============================================================================ run
def incidence_matrix(mem, ng, nt, rows=None, weights=None):
    """CSR (gids x targets): 1 where target ti holds gid g (or weights[ti][k] for its k-th gid)."""
    rr, cc, vv = [], [], []
    for ti, gs in enumerate(mem):
        if rows is not None and ti not in rows:
            continue
        for k, g in enumerate(gs):
            rr.append(g)
            cc.append(ti)
            vv.append(1.0 if weights is None else weights[ti][k])
    return sp.csr_matrix((np.array(vv, np.float32), (rr, cc)), shape=(ng, nt))


def load_hits(work):
    z = np.load(os.path.join(work, "hits.npz"), allow_pickle=False)
    return {k: z[k] for k in z.files}


def summarize_assign(a, nt, frag_kind, mask, classes, sim=None):
    """Mass by target class over fragments in mask: {kind: {class: fragments}} (split weights)."""
    f, t, w = a
    out = collections.defaultdict(lambda: collections.Counter())
    m = mask[f]
    for k in ("read_pair", "contig"):
        mk = m & (frag_kind[f] == k)
        for cls in np.unique(classes):
            sel = mk & (classes[t] == cls)
            out[k][str(cls)] += float(w[sel].sum())
        assigned = np.zeros(len(mask), bool)
        assigned[f[mk]] = True
        out[k]["unassigned"] += float((mask & (frag_kind == k) & ~assigned).sum())
    return {k: dict(v) for k, v in out.items()}


def setup(a):
    """Everything run() and the amendment-1 variants share: fragments, hits, targets, iteration 0."""
    import pandas as pd
    from . import cluster_pgenome as P
    from . import cpg_hits as H
    from . import taxfold as T
    os.makedirs(a.out, exist_ok=True)
    run_dir = os.path.abspath(a.run_dir)
    work8 = os.path.join(run_dir, "clusters", "work")
    pool = np.load(os.path.join(work8, "pool.npz"), allow_pickle=False)
    nc = len(pool["contig_names"])
    nfrag = nc + len(pool["read_ordinal"])
    credited = P.credited_ordinals(a.exclude_credited_from)
    fc = H.classify_fragments(run_dir, "clusters", a.taxfold_dir, a.cpg_dir, credited)
    fc = fc[fc.idx >= 0].copy()
    fc["fid"] = np.where(fc.kind == "contig", fc.idx, nc + fc.idx).astype(np.int64)
    fc = fc.sort_values("fid").set_index("fid", drop=False)
    assert len(fc) == nfrag, (len(fc), nfrag)
    kind = fc.kind.to_numpy()
    dest = fc.dest.fillna("").to_numpy().astype(object)
    status = fc.status.to_numpy().astype(object)
    dest = np.where(dest == "", "unclustered:" + status.astype(str), dest)
    bp = fc.length.to_numpy(np.float64)
    in_scope = ~fc.credited.to_numpy(bool)
    parity = np.where(kind == "contig", fc.idx.to_numpy(), fc.read_ordinal.to_numpy()) % 2
    train = parity == 0

    # ---- hits
    h = load_hits(a.work)
    vocab = h["vocab"].astype(object)
    gid_of = {g: i for i, g in enumerate(vocab)}
    sel = json.load(open(os.path.join(run_dir, "final", "selection.json")))
    mags = sorted(sel)
    for m in mags + ["R2A_B_H2O__cluster.0027"]:
        if m not in gid_of:
            gid_of[m] = len(vocab)
            vocab = np.append(vocab, m)
    ng = len(vocab)
    is_mag_col = np.isin(vocab, mags)
    s = h["s"]
    use8 = (s == 0)
    usenew = (s == 1) & is_mag_col[h["g"]]
    keep = use8 | usenew
    Hm = sp.csr_matrix((h["m"][keep], (h["f"][keep], h["g"][keep])), shape=(nfrag, ng))
    Hc = sp.csr_matrix((h["c"][keep], (h["f"][keep], h["g"][keep])), shape=(nfrag, ng))
    Hm.sum_duplicates()
    Hc.sum_duplicates()
    scope_rows = sp.diags(in_scope.astype(np.float32))
    Hm, Hc = (scope_rows @ Hm).tocsr(), (scope_rows @ Hc).tocsr()
    Hm.eliminate_zeros()
    Hc.eliminate_zeros()
    omega = np.asarray(Hm.max(axis=1).todense()).ravel()
    gid_rank = np.argsort(np.argsort(vocab.astype(str)))

    # ---- C0 calibration on the 22 step-1 references
    refs22 = json.load(open(os.path.join(a.work, "mag_targets.json")))["refs"]
    r22 = np.isin(vocab[h["g"]], refs22)
    k8 = r22 & (s == 0)
    kn = r22 & (s == 1)
    key8 = pd.Series(h["m"][k8], index=h["f"][k8] * ng + h["g"][k8])
    keyn = pd.Series(h["m"][kn], index=h["f"][kn] * ng + h["g"][kn])
    both = key8.index.intersection(keyn.index)
    eq = int((key8.loc[both].to_numpy() == keyn.loc[both].to_numpy()).sum())
    c0 = dict(pairs_both=int(len(both)), equal=eq, share_equal=eq / max(len(both), 1),
              only_step8=int(len(key8.index.difference(keyn.index))),
              only_new=int(len(keyn.index.difference(key8.index))),
              median_abs_diff=float(np.median(np.abs(key8.loc[both].to_numpy() - keyn.loc[both].to_numpy())))
              if len(both) else None,
              passed=bool(eq >= 0.99 * len(both)) if len(both) else False)
    log(f"C0: {c0}")

    # ---- targets
    plan = json.load(open(os.path.join(run_dir, "recruit", "plan.json")))
    group_refs = collections.defaultdict(list)
    for ref, m in plan["groups"].items():
        group_refs[m].append(ref)
    manifest = json.load(open(os.path.join(run_dir, "pool", "manifest.json")))
    pool_members = {k for k in manifest if k != "_meta"}
    qc = {r["cluster"]: r for r in C.read_tsv(os.path.join(run_dir, "pool", "cluster_qc.tsv"))}
    pooled_refs = T.split_list(qc["27"].get("built_refs"))
    cg = C.read_tsv(os.path.join(a.cpg_dir, "genomes.tsv"))
    cg = sorted(cg, key=lambda r: r["genome_key"])
    tnames, tclass, members = [], [], []
    sel_refs = T.selected_refs(sel)
    for m in mags:
        tnames.append(m)
        tclass.append("mag_pool" if m in pool_members else "mag_failed_qc")
        mrefs = group_refs.get(m, []) if a.mag_refs == "groups" else sel_refs.get(m, [])
        members.append([gid_of[m]] + [gid_of[r] for r in mrefs if r in gid_of])
    tnames.append("R2A_B_H2O__cluster.0027")
    tclass.append("pooled")
    members.append([gid_of[r] for r in pooled_refs if r in gid_of])
    c0row = len(tnames)
    for r in cg:
        tnames.append(r["genome_key"])
        tclass.append("cgenome")
        members.append([gid_of[x] for x in T.split_list(r["selected"]) if x in gid_of])
    nt = len(tnames)
    tclass = np.array(tclass + ["unassigned"], dtype=object)
    c_rows = np.arange(c0row, nt)
    t_of = {n: i for i, n in enumerate(tnames)}
    excluded = is_mag_col.copy()
    for i in range(c0row):
        for g in members[i]:
            excluded[g] = True
    init_members = [list(x) for x in members]

    # ---- iteration 0: the current assignment
    tf = {int(r["cluster"]): T.split_list(r.get("fold_targets")) for r in
          C.read_tsv(os.path.join(a.taxfold_dir, "clusters.tsv")) if r.get("fold_rank")}
    f0, t0_, w0 = [], [], []
    cl = fc.cluster.to_numpy()
    own = fc.own_key.fillna("").to_numpy()
    fid = fc.fid.to_numpy()
    for i in np.flatnonzero(in_scope):
        d = dest[i]
        tg = []
        if d == "cgenome" and own[i] in t_of:
            tg = [t_of[own[i]]]
        elif d in ("fold_pass", "fold_fail"):
            tg = [t_of[x] for x in tf.get(int(cl[i]), []) if x in t_of]
        elif d == "pooled":
            tg = [t_of["R2A_B_H2O__cluster.0027"]]
        for x in tg:
            f0.append(fid[i])
            t0_.append(x)
            w0.append(1.0 / len(tg))
    cur = (np.array(f0, np.int64), np.array(t0_, np.int64), np.array(w0, np.float64))
    o = np.lexsort((cur[1], cur[0]))
    cur = tuple(x[o] for x in cur)
    init = cur
    log(f"iteration 0: {len(np.unique(cur[0])):,} assigned fragments of {int(in_scope.sum()):,} in scope")
    incidence = (lambda mem, rows=None: incidence_matrix(mem, ng, nt, rows))
    return dict(locals())


NEEDED = ("pd nc nfrag kind dest bp in_scope train Hm Hc omega gid_rank vocab ng is_mag_col c0 tnames tclass "
          "members c0row c_rows nt t_of excluded init_members incidence cur init fid mags run_dir").split()


def run(a):
    t_start = time.time()
    X = setup(a)
    (pd, nc, nfrag, kind, dest, bp, in_scope, train, Hm, Hc, omega, gid_rank, vocab, ng, is_mag_col, c0, tnames,
     tclass, members, c0row, c_rows, nt, t_of, excluded, init_members, incidence, cur, init, fid, mags,
     run_dir) = (X[k] for k in NEEDED)

    # ---- C1: the M-step reproduces the built sets (all members, no exclusion/exclusivity)
    mem1, why1 = m_step(cur[0], cur[1], cur[2], np.ones(len(cur[0]), bool), c_rows, Hm, Hc, bp,
                        is_mag_col, gid_rank, exclusive=False)
    same = sum(1 for j in range(len(c_rows)) if sorted(mem1.get(j, [])) == sorted(init_members[c0row + j]))
    c1 = dict(genomes=len(c_rows), identical_sets=same, share=same / len(c_rows),
              reasons=dict(collections.Counter(why1.values())))
    log(f"C1: {c1}")

    # ---- static 2x2
    def evaluate(sf, st, sv, label, base=init):
        frs, best, tie = best_and_ties(sf, st, sv)
        bestf = np.zeros(nfrag)
        bestf[frs] = best
        tkey = set((sf[tie] * nt + st[tie]).tolist())
        bf, bt, bw = base
        cons = np.zeros(nfrag, bool)
        for f_, t_ in zip(bf, bt):
            if int(f_ * nt + t_) in tkey:
                cons[f_] = True
        n_tie = np.bincount(sf[tie], minlength=nfrag)
        win = e_step(sf, st, sv, (np.zeros(0, np.int64),) * 2 + (np.zeros(0),), nt)
        rows = []
        for dname in sorted(set(dest[in_scope])):
            for k in ("read_pair", "contig"):
                mk = in_scope & (dest == dname) & (kind == k)
                n = int(mk.sum())
                if not n:
                    continue
                hit = mk & (bestf > 0)
                wf, wt, ww = win
                selw = mk[wf]
                cls = collections.Counter()
                for c_, w_ in zip(tclass[wt[selw]], ww[selw]):
                    cls[c_] += w_
                rows.append(dict(variant=label, dest=dname, kind=k, n=n, hit=int(hit.sum()),
                                 consistent=int((mk & cons).sum()),
                                 unique=int((mk & cons & (n_tie == 1)).sum()),
                                 sim_bases=float(bestf[mk].sum()),
                                 omega_bases=float(np.maximum(omega, bestf)[mk].sum()),
                                 **{f"win_{c_}": round(cls.get(c_, 0.0), 2) for c_ in
                                    ("mag_pool", "mag_failed_qc", "pooled", "cgenome")}))
        return rows, bestf

    inc0 = incidence(init_members)
    sB1 = target_sims(Hm, inc0)
    sA1 = target_sims(Hm, incidence(init_members, rows=set(c_rows.tolist())))
    rows_static = []
    rB1, best_B1 = evaluate(*sB1, "B1_whole_ref+MAG")
    rA1, _ = evaluate(*sA1, "A1_whole_ref")
    rows_static += rA1 + rB1
    # gene-set variants from cpg_hits (best genome by AS score; compared with MAGs on matched bases)
    gh = pd.read_parquet(os.path.join(a.cpg_hits_dir, "fragment_hits.parquet"),
                         columns=["kind", "idx", "best", "matches", "top"])
    gh = gh[gh.best.notna()]
    gfid = np.where(gh.kind == "contig", gh.idx, nc + gh.idx).astype(np.int64)
    gt = np.array([t_of.get(b, -1) for b in gh.best], np.int64)
    okg = gt >= 0
    sA0 = (gfid[okg], gt[okg], gh.matches.to_numpy(np.float32)[okg])
    o = np.argsort(sA0[0], kind="stable")
    sA0 = tuple(x[o] for x in sA0)
    rA0, _ = evaluate(*sA0, "A0_gene_set")
    fixed = set(range(c0row))
    sF = target_sims(Hm, incidence(init_members, rows=fixed))
    f_b0 = np.concatenate([sA0[0], sF[0]])
    t_b0 = np.concatenate([sA0[1], sF[1]])
    v_b0 = np.concatenate([sA0[2], sF[2]])
    o = np.lexsort((t_b0, f_b0))
    rB0, _ = evaluate(f_b0[o], t_b0[o], v_b0[o], "B0_gene_set+MAG")
    rows_static = rA0 + rA1 + rB0 + rB1
    pd.DataFrame(rows_static).to_csv(os.path.join(a.out, "static_2x2.tsv"), sep="\t", index=False)

    # ---- iterative E/M
    traj = []
    mem = [list(x) for x in init_members]
    sims = sB1
    alive = np.ones(nt, bool)
    dissolved_at = {}

    def objective(assign, sims_):
        f, t, w = assign
        v = lookup(*sims_, f, t, nt)
        out = {}
        for part, mpart in (("train", train), ("test", ~train)):
            for k in ("read_pair", "contig"):
                mk = in_scope & mpart & (kind == k)
                sel = mk[f]
                out[f"{part}_{k}_sim"] = float((w[sel] * v[sel]).sum())
                out[f"{part}_{k}_omega"] = float(omega[mk].sum())
        return out

    def record(it, assign, sims_, mv=None, note=""):
        ob = objective(assign, sims_)
        row = dict(iteration=it, note=note, live_cgenomes=int(alive[c_rows].sum()), **ob)
        for part, mpart in (("train", train), ("test", ~train)):
            for k in ("read_pair", "contig"):
                mk = in_scope & mpart & (kind == k)
                row[f"{part}_{k}_share_omega"] = ob[f"{part}_{k}_sim"] / max(ob[f"{part}_{k}_omega"], 1)
                if mv is not None:
                    row[f"{part}_{k}_moved"] = float(mv[mk].sum())
        traj.append(row)
        log(f"iter {it} {note}: live {row['live_cgenomes']}, train rp {row['train_read_pair_share_omega']:.4f}, "
            f"test rp {row['test_read_pair_share_omega']:.4f}, test contig {row['test_contig_share_omega']:.4f}"
            + (f", moved train {float(mv[in_scope & train].sum()):,.0f}" if mv is not None else ""))

    record(0, cur, sB1, note="current assignment")
    static_b1 = e_step(*sB1, cur, nt)
    record(0, static_b1, sB1, note="static B1 (argmax, initial targets)")
    n_train = float((in_scope & train).sum())
    converged = False
    max_iter, stop_share = a.max_iter, a.stop_share
    cycle_seen = {}
    for it in range(1, max_iter + 1):
        use = train[cur[0]]
        newmem, why = m_step(cur[0], cur[1], cur[2], use, c_rows, Hm, Hc, bp, excluded, gid_rank)
        for j, row in enumerate(c_rows):
            if why[j] == "kept":
                mem[row] = newmem[j]
            else:
                if alive[row]:
                    dissolved_at[int(row)] = (it, why[j])
                alive[row] = False
                mem[row] = []
        sims = target_sims(Hm, incidence(mem))
        new = e_step(*sims, cur, nt)
        mv = moved(cur, new, nt, nfrag)
        cur = new
        record(it, cur, sims, mv)
        sig = hash((cur[0].tobytes(), cur[1].tobytes(), np.round(cur[2], 6).tobytes()))
        if sig in cycle_seen:
            traj[-1]["note"] = f"repeats iteration {cycle_seen[sig]}"
        cycle_seen.setdefault(sig, it)
        n_moved = float(mv[in_scope & train].sum())
        if (stop_share > 0 and n_moved < stop_share * n_train) or n_moved < 1e-9:   # float noise = fixed point
            converged = True
            break
    pd.DataFrame(traj).to_csv(os.path.join(a.out, "trajectory.tsv"), sep="\t", index=False)

    # ---- final tables
    def cls_mass(assign):
        return summarize_assign(assign, nt, kind, in_scope, tclass[:-1])

    fin_f, fin_t, fin_w = cur
    agree = {}
    init_key = set((init[0] * nt + init[1]).tolist())
    fin_major = {}
    for f_, t_, w_ in zip(fin_f, fin_t, fin_w):
        if w_ > fin_major.get(f_, (None, -1))[1]:
            fin_major[f_] = (t_, w_)
    for dname in sorted(set(dest[in_scope])):
        for k in ("read_pair", "contig"):
            for part, mpart in (("train", train), ("test", ~train)):
                mk = in_scope & (dest == dname) & (kind == k) & mpart
                ids = np.flatnonzero(mk)
                if not len(ids):
                    continue
                same_t = sum(1 for f_ in fid[ids] if f_ in fin_major and int(f_ * nt + fin_major[f_][0]) in init_key)
                un = sum(1 for f_ in fid[ids] if f_ not in fin_major)
                agree[f"{dname}|{k}|{part}"] = dict(n=int(len(ids)), same_target=int(same_t), unassigned=int(un))
    gen_rows = []
    for j, row in enumerate(c_rows):
        a0, a1 = set(init_members[row]), set(mem[row])
        gen_rows.append(dict(genome_key=tnames[row], alive=bool(alive[row]),
                             dissolved=";".join(map(str, dissolved_at.get(int(row), ("", "")))),
                             initial_refs=";".join(vocab[list(sorted(a0))]) if a0 else "",
                             final_refs=";".join(vocab[list(sorted(a1))]) if a1 else "",
                             jaccard=round(len(a0 & a1) / len(a0 | a1), 4) if (a0 | a1) else ""))
    pd.DataFrame(gen_rows).to_csv(os.path.join(a.out, "genomes_final.tsv"), sep="\t", index=False)
    assigned = np.zeros(nfrag, bool)
    assigned[fin_f] = True

    def per_frag(assign, sims_):
        f, t, w = assign
        out = np.zeros(nfrag)
        np.add.at(out, f, w * lookup(*sims_, f, t, nt))
        return out

    def major(assign):
        f, t, w = assign
        o = np.lexsort((-w, f))
        f, t = f[o], t[o]
        first = np.concatenate([[True], f[1:] != f[:-1]]) if len(f) else np.zeros(0, bool)
        out = np.full(nfrag, "", dtype=object)
        out[f[first]] = np.array(tnames, dtype=object)[t[first]]
        return out

    ids = np.flatnonzero(in_scope & ((omega > 0) | np.isin(np.arange(nfrag), init[0])))
    b_fin, s_fin = best_second(sims[0], sims[2], nfrag)
    pd.DataFrame(dict(fid=ids, kind=kind[ids], dest=dest[ids], train=train[ids], omega=omega[ids],
                      sim_init=per_frag(init, sB1)[ids], sim_B1=best_B1[ids], sim_final=per_frag(cur, sims)[ids],
                      init_target=major(init)[ids], final_target=major(cur)[ids],
                      final_n_targets=np.bincount(fin_f, minlength=nfrag)[ids],
                      sim_best_final=b_fin[ids], sim_second_final=s_fin[ids])).to_parquet(
        os.path.join(a.out, "fragments.parquet"), index=False)
    orphan = in_scope & ~assigned & (omega > 0)
    summary = dict(
        stage=STAGE, created=time.strftime("%Y-%m-%d %H:%M:%S %Z"), run_dir=run_dir, work=a.work,
        taxfold_dir=a.taxfold_dir, cpg_dir=a.cpg_dir, cpg_hits_dir=a.cpg_hits_dir,
        exclude_credited_from=a.exclude_credited_from,
        mag_refs=a.mag_refs, max_iter=a.max_iter, stop_share=a.stop_share,
        train_with_hits={k: int((in_scope & train & (kind == k) & (omega > 0)).sum()) for k in ("read_pair", "contig")},
        n_fragments=int(nfrag), in_scope={k: int((in_scope & (kind == k)).sum()) for k in ("read_pair", "contig")},
        with_hits={k: int((in_scope & (kind == k) & (omega > 0)).sum()) for k in ("read_pair", "contig")},
        targets=dict(mags=len(mags), pool_mags=int(sum(1 for c_ in tclass if c_ == "mag_pool")),
                     cgenomes=int(len(c_rows)), excluded_gids=int(excluded.sum())),
        C0=c0, C1=c1, converged=converged, iterations=len(traj) - 2,
        dissolved=dict(collections.Counter(w for _, w in dissolved_at.values())),
        live_cgenomes_final=int(alive[c_rows].sum()),
        mass_initial=cls_mass(init), mass_static_B1=cls_mass(static_b1), mass_final=cls_mass(cur),
        orphan={k: int((orphan & (kind == k)).sum()) for k in ("read_pair", "contig")},
        agreement=agree, seconds=round(time.time() - t_start, 1))
    C.write_json(os.path.join(a.out, "summary.json"), summary)
    pd.DataFrame(dict(fid=fin_f, target=np.array(tnames, dtype=object)[fin_t], w=fin_w)).to_parquet(
        os.path.join(a.out, "final_assignment.parquet"), index=False)
    log(f"done in {time.time() - t_start:.0f} s")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    h = sub.add_parser("hits")
    h.add_argument("--run-dir", required=True)
    h.add_argument("--work", required=True)
    r = sub.add_parser("run")
    r.add_argument("--run-dir", required=True)
    r.add_argument("--work", required=True)
    r.add_argument("--out", required=True)
    r.add_argument("--taxfold-dir", required=True)
    r.add_argument("--cpg-dir", required=True)
    r.add_argument("--cpg-hits-dir", required=True)
    r.add_argument("--exclude-credited-from", required=True)
    r.add_argument("--mag-refs", choices=("groups", "selected"), default="groups",
                   help="MAG target references: step-6 group references (RULE) or all step-1 selected references")
    r.add_argument("--max-iter", type=int, default=MAX_ITER)
    r.add_argument("--stop-share", type=float, default=STOP_SHARE,
                   help="stop when moved train fragments < share x train fragments in scope; 0 = exact fixed point")
    a = ap.parse_args(argv)
    if a.cmd == "hits":
        w8 = os.path.join(os.path.abspath(a.run_dir), "clusters", "work")
        pool = np.load(os.path.join(w8, "pool.npz"), allow_pickle=False)
        build_hits([(os.path.join(w8, "contigs.paf.gz"), "contig", 0),
                    (os.path.join(w8, "reads.paf.gz"), "read_pair", 0),
                    (os.path.join(a.work, "contigs.paf.gz"), "contig", 1),
                    (os.path.join(a.work, "reads.paf.gz"), "read_pair", 1)],
                   len(pool["contig_names"]), os.path.join(a.work, "hits.npz"))
    else:
        run(a)


if __name__ == "__main__":
    main()
