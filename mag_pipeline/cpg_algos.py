"""Amendment 1 of analysis/cpg_assign/RULE.md (declared 2026-12-09 about 5:50 PM CST): Andrew's decisions (folded and
pooled reads pinned to their targets), shared references (V2 hard with a centrality tie-break, V3 soft by abundance),
greedy cover from scratch (V4) and orphan seeding (V5), against the current assignment (V0) and the first run's hard
exclusive E/M (V1), on free fragments.

The `_c` build (Andrew, 2026-12-09): BUILD = G1m. That is greedy cover from scratch, then hard E/M with shared
references, where identical reference sets merge and a genome whose reference set is a proper subset of another's
merges into it (about 11:45 PM CST: "if one reference set is a subset of another reference set, merge them"). Then
F-genus. k-means is retired (about 7:30 PM CST).

The fold is FG (Andrew, 2026-12-11 ~11:37 AM CST, after amendments 9 and 10: "it sounds like FG is slightly more
performant and also simpler ... yes implement this"): whole built genomes fold after the build (F-genus above;
amendment 8's (b), which `--prod` implies). The fragment-level fold before the build (FF) and the other arms exist only
in analysis/cpg_assign/amend9_folds.py and are not used by this build.

Read-only on the run dir and the taxfold, cluster_pgenome and cpg_hits outputs; writes only --out-root.
Never calls refdb.manifest_info() or fragments.estimate().

  run      one build half (even|odd), the chosen variants -> <out-root>/amend1_<variant>_<half>/
  compare  both halves -> <out-root>/amend1_compare.tsv (reproducibility, start dependence)
"""
import argparse
import collections
import heapq
import json
import os
import time

import numpy as np
import scipy.sparse as sp

from . import common as C
from . import cluster as K
from . import cpg_assign as A

STAGE = "cpg_algos"
AMB = 0.9                                  # step 8's ambiguity rule (runner-up >= 0.9 x best)
MIN_N, MIN_BP = K.MIN_MEMBERS // 2, K.MIN_BP / 2   # step 8's eligibility, halved for one build half: 10, 2,500 bp


def eligibility(a):
    """Greedy eligibility (min new winners, min bp). Explicit --min-n / --min-bp win. Otherwise a pilot build half
    (--half even|odd) uses step 8's rule halved (10 / 2,500 bp), and a whole-sample build (--half all, production)
    uses step 8's own 20 / 5,000 bp: Andrew, 2026-12-10 about 6:55 PM CST, after SF2_A_H2O at full depth (20 / 5,000:
    8,759 genomes; 10 / 2,500: 10,015, for +0.07 point of read-pair share)."""
    whole = getattr(a, "half", None) == "all"
    mn, mb = getattr(a, "min_n", None), getattr(a, "min_bp", None)
    return (int(K.MIN_MEMBERS if whole else MIN_N) if mn is None else int(mn),
            float(K.MIN_BP if whole else MIN_BP) if mb is None else float(mb))
SOFT_STOP, SOFT_MAX, STARVED = 1e-4, 50, 0.5
HARD_MAX = 30
CENSOR_N = 50
PINNED_DEST = ("fold_pass", "fold_fail", "pooled")
POOLED = "R2A_B_H2O__cluster.0027"                       # the pilot's pooled step-8 genome (a k-means cluster)
VARIANTS = ("V0", "V1c", "V1a", "V2c", "V2a", "V3", "V4", "V5", "V5a", "G2", "G1s", "G1m")   # V5a post hoc; G2
# amendment 2; G1s amendment 4 (greedy + shared E/M); G1m amendment 5 (G1s + subset genomes merge into a superset)
BUILD = "G1m"                                              # Andrew 2026-12-09 (see the module docstring)
SEED_SOURCE = {"V5": "V1c", "V5a": "V1a", "G2": "V4"}     # orphan reseed on the converged state of ...
GENUS_RANKS = ("species", "genus")                       # amendment 2: fold at genus or finer only
K_CHECKPOINTS = (250, 500, 1000, 1500, 2234)


def log(msg):
    C.log(msg, STAGE)


# ============================================================================ pieces (tested)
def soft_e_step(sf, st, sv, pi, amb=AMB):
    """Window = targets with sim >= amb x the fragment's best; weight split over the window in proportion to pi
    (uniformly when the window's pi sums to 0). (sf, st, sv) sorted by f. -> (f, t, w, window size per row)."""
    if not len(sf):
        e = np.zeros(0, np.int64)
        return e, e, np.zeros(0), e
    starts, _ = A.run_starts(sf)
    lens = np.diff(np.concatenate([starts, [len(sf)]]))
    best = np.maximum.reduceat(sv, starts)
    inw = sv >= amb * np.repeat(best, lens).astype(np.float64) - 1e-9
    f, t = sf[inw], st[inw]
    p = np.asarray(pi, np.float64)[t]
    s2, _ = A.run_starts(f)
    l2 = np.diff(np.concatenate([s2, [len(f)]]))
    tot = np.repeat(np.add.reduceat(p, s2), l2)
    n = np.repeat(l2, l2)
    w = np.where(tot > 0, p / np.where(tot > 0, tot, 1.0), 1.0 / n)
    keep = w > 0                                                 # a zero-abundance target in the window gets nothing
    return f[keep], t[keep], w[keep], n[keep]


def merge_identical(mem, alive, rows):
    """Live genomes (rows, in key order) with identical reference sets merge into the first. -> {row: survivor}."""
    seen, merged = {}, {}
    for r in rows:
        if not alive[r] or not mem[r]:
            continue
        key = tuple(sorted(mem[r]))
        if key in seen:
            merged[r] = seen[key]
        else:
            seen[key] = r
    return merged


def merge_subsets(mem, alive, rows):
    """Live genomes whose reference set is a proper subset of another live genome's merge into the smallest such
    superset (ties: the first in key order). Run after merge_identical. -> {row: superset row}."""
    live = [r for r in rows if alive[r] and mem[r]]
    sets = {r: frozenset(mem[r]) for r in live}
    by_ref = collections.defaultdict(list)
    for r in live:
        for g in sets[r]:
            by_ref[g].append(r)
    merged = {}
    for r in live:
        cand = set.intersection(*(set(by_ref[g]) for g in sets[r])) - {r}
        cand = [o for o in cand if len(sets[o]) > len(sets[r])]
        if cand:
            merged[r] = min(cand, key=lambda o: (len(sets[o]), list(rows).index(o)))
    return merged


def greedy_cover(M, cover0, cand, bp, is_contig, gid_rank, min_n=MIN_N, min_bp=MIN_BP, amb=AMB):
    """Lazy greedy for max sum_f max(cover0_f, max_{r in S} M[f, r]) (monotone submodular facility location).
    M: CSC (fragments x gids) matched bases over the eligible fragments; cand: bool per gid.
    A candidate opens only if its new winners (cover_f < amb x M[f, r]) number >= min_n or hold >= min_bp; winners only
    shrink as cover grows, so a failing candidate is dropped for good. -> (picks, final cover)."""
    M = M.tocsc()
    cover = np.asarray(cover0, np.float64).copy()
    ip, ix, dv = M.indptr, M.indices, M.data.astype(np.float64)

    def evaluate(g):
        a, b = ip[g], ip[g + 1]
        rows, m = ix[a:b], dv[a:b]
        pos = np.maximum(0.0, m - cover[rows])
        win = cover[rows] < amb * m
        return float(pos.sum()), rows, m, win, pos

    heap = []
    for g in np.flatnonzero(cand):
        if ip[g + 1] > ip[g]:
            gain = float(np.maximum(0.0, dv[ip[g]:ip[g + 1]] - cover[ix[ip[g]:ip[g + 1]]]).sum())
            if gain > 0:
                heap.append((-gain, int(gid_rank[g]), int(g)))
    heapq.heapify(heap)
    picks = []
    while heap:
        _, rk, g = heapq.heappop(heap)
        gain, rows, m, win, pos = evaluate(g)
        n_new, bp_new = int(win.sum()), float(bp[rows][win].sum())
        if gain <= 0 or (n_new < min_n and bp_new < min_bp):
            continue                                            # dropped for good (monotone)
        if heap and gain < -heap[0][0]:
            heapq.heappush(heap, (-gain, rk, g))                # stale: re-queue with its exact gain
            continue
        picks.append(dict(gid=g, gain=gain, n_new=n_new, bp_new=bp_new,
                          contig_gain=float(pos[is_contig[rows]].sum())))
        cover[rows] = np.maximum(cover[rows], m)
    return picks, cover


def adjusted_rand(a, b):
    """Adjusted Rand index of two labelings (equal-length arrays of hashables)."""
    if len(a) < 2:
        return float("nan")
    _, ia = np.unique(np.asarray(a, dtype=str), return_inverse=True)
    _, ib = np.unique(np.asarray(b, dtype=str), return_inverse=True)
    n = len(a)
    ct = sp.coo_matrix((np.ones(n), (ia, ib))).tocsr()
    ct.sum_duplicates()
    comb = lambda x: x * (x - 1) / 2.0                          # noqa: E731
    s_ij = comb(ct.data).sum()
    s_a = comb(np.asarray(ct.sum(axis=1)).ravel()).sum()
    s_b = comb(np.asarray(ct.sum(axis=0)).ravel()).sum()
    exp = s_a * s_b / comb(n)
    mx = 0.5 * (s_a + s_b)
    return float((s_ij - exp) / (mx - exp)) if mx != exp else 1.0


# ============================================================================ context
class Ctx:
    """Shared state for one build half."""

    def __init__(self, a, half):
        self.prod = bool(getattr(a, "prod", False))
        if self.prod:                               # amendment 8: a production run, no step-8 clusters
            from . import cpg_prod as P
            X = P.setup_prod(a)
        else:
            X = A.setup(a)
        self.X = X
        self.a = a
        self.pd = X["pd"]
        for k in ("nc nfrag kind dest bp in_scope Hm Hc omega gid_rank vocab ng is_mag_col tnames tclass members "
                  "c0row c_rows nt t_of excluded init_members init fid mags run_dir parity").split():
            setattr(self, k, X[k])
        self.tclass = np.asarray(self.tclass[:-1], dtype=object)   # drop the trailing "unassigned"
        self.half = half
        if half == "all":                           # production: build on everything; "test" = the same set
            self.build = self.in_scope.copy()
            self.test = self.in_scope.copy()
        else:
            self.build = (self.parity == (0 if half == "even" else 1)) & self.in_scope
            self.test = (self.parity == (1 if half == "even" else 0)) & self.in_scope
        self.labelled = np.asarray(X.get("labelled", np.zeros(self.nfrag, bool)), bool)
        if self.labelled.any():                     # amendment 9: test-only, never built on
            self.build &= ~self.labelled
            self.test |= self.labelled
        self.pinned = self.in_scope & np.isin(self.dest.astype(str), PINNED_DEST)
        self.unpinned = np.zeros(self.nfrag, bool)
        unpin = set(getattr(a, "unpin_ranks", None) or [])
        if unpin:                                   # amendment 3: free taxfold's folds at these ranks
            rank_of = {int(r["cluster"]): r.get("fold_rank") or "" for r in
                       C.read_tsv(os.path.join(a.taxfold_dir, "clusters.tsv"))}
            cl = X["fc"].cluster.to_numpy()
            folded = self.pinned & np.isin(self.dest.astype(str), ("fold_pass", "fold_fail"))
            for i in np.flatnonzero(folded):
                if rank_of.get(int(cl[i]), "") in unpin:
                    self.unpinned[i] = True
            self.pinned &= ~self.unpinned
            log(f"amendment 3: unpinned {int(self.unpinned.sum()):,} fragments folded at {sorted(unpin)}")
        self.no_kmeans = bool(getattr(a, "no_kmeans", False))
        if self.no_kmeans and not self.prod:                          # amendment 8, option (b): step 8 stops at top hits
            self.unpinned = self.unpinned | self.pinned  # no k-means clusters, so nothing folds or pools first
            self.pinned = np.zeros(self.nfrag, bool)
            prow = list(self.tnames).index(POOLED)  # the pooled genome is a k-means cluster's consensus
            self.init_members[prow] = []
            self.excluded = np.asarray(X["is_mag_col"], bool).copy()
            for i in range(self.c0row):             # only MAGs' references stay out of _c candidacy
                if i != prow:
                    self.excluded[X["members"][i]] = True
            log(f"amendment 8: no k-means; {int(self.unpinned.sum()):,} fragments unpinned, {POOLED} dropped "
                f"(its {len(X['members'][prow])} references are candidates)")
        self.ignored = np.zeros(self.nfrag, bool)
        if (getattr(a, "uninformative", None) or "assign") == "ignore":   # amendment 7 (decision 3)
            tp = getattr(a, "tophits", None)
            if self.prod:                           # setup_prod read step 8's own (-N 1000) tophits.npz
                unin = np.asarray(X["status"]) == K.TH_UNINFORMATIVE
            elif tp:                                # step 8's top-hit status from a re-run (e.g. -N 1000)
                unin = np.asarray(np.load(tp, allow_pickle=True)["status"]) == K.TH_UNINFORMATIVE
                assert len(unin) == self.nfrag, (len(unin), self.nfrag)
            else:                                   # the run's own step 8
                if (getattr(a, "censor_n", None) or CENSOR_N) != CENSOR_N:
                    raise SystemExit("--uninformative ignore with re-run hits (--censor-n != 50) needs --tophits: "
                                     "the run's own step-8 status is from -N 50")
                unin = self.dest.astype(str) == "unclustered:" + K.FRAGMENT_STATUS[K.TH_UNINFORMATIVE]
            self.ignored = self.in_scope & ~self.pinned & unin
            log(f"amendment 7: {int(self.ignored.sum()):,} free uninformative fragments left unassigned "
                f"({int((self.ignored & (self.omega > 0)).sum()):,} with hits)")
        self.free = self.in_scope & ~self.pinned & ~self.ignored
        self.is_contig = self.kind == "contig"
        rows = sp.diags(self.free.astype(np.float32))
        self.Hf = (rows @ self.Hm).tocsr()
        self.Hf.eliminate_zeros()
        f, t, w = self.init
        fr, ig = self.free[f], self.ignored[f]
        self.init_free = (f[fr], t[fr], w[fr])
        self.init_pinned = (f[~fr & ~ig], t[~fr & ~ig], w[~fr & ~ig])
        hz = A.load_hits(a.work)
        k8 = hz["s"] == 0
        n8 = np.bincount(hz["f"][k8], minlength=self.nfrag)
        self.censored = n8 >= (getattr(a, "censor_n", None) or CENSOR_N)
        self.n_with_step8 = int((n8 > 0).sum())
        self.fixed_rows = list(range(self.c0row))
        log(f"ctx {half}: free {int(self.free.sum()):,} (with hits {int((self.free & (self.omega > 0)).sum()):,}), "
            f"pinned {int(self.pinned.sum()):,}, censored {int(self.censored.sum()):,} of {self.n_with_step8:,}")


class State:
    """Targets (names, classes, reference sets, centralities, alive) and the free assignment."""

    def __init__(self, ctx, mem, cent=None, alive=None, names=None, classes=None):
        self.names = list(names if names is not None else ctx.tnames)
        self.classes = np.asarray(classes if classes is not None else ctx.tclass, dtype=object)
        self.mem = [list(x) for x in mem]
        self.cent = [list(x) for x in cent] if cent is not None else [[1.0] * len(x) for x in mem]
        self.alive = np.array(alive if alive is not None else [True] * len(mem), bool)
        self.why = {}
        self.cur = None
        self.c_rows = np.array([i for i, c in enumerate(self.classes) if c in ("cgenome", "seed")], np.int64)

    @property
    def nt(self):
        return len(self.names)

    def add_seeds(self, gids, vocab):
        for g in gids:
            self.names.append(f"seed.{vocab[g]}")
            self.mem.append([int(g)])
            self.cent.append([1.0])
        self.classes = np.concatenate([self.classes, np.array(["seed"] * len(gids), dtype=object)])
        self.alive = np.concatenate([self.alive, np.ones(len(gids), bool)])
        self.c_rows = np.array([i for i, c in enumerate(self.classes) if c in ("cgenome", "seed")], np.int64)

    def sims(self, ctx, shared):
        """(f, t, v, key): v similarity, key = v plus the centrality tie-break when shared (V2)."""
        if shared:
            inc = A.incidence_matrix(self.mem, ctx.ng, self.nt, weights=self.cent)
            f, t, key = A.target_sims(ctx.Hf, inc, centrality=True)
            return f, t, np.floor(key), key
        f, t, v = A.target_sims(ctx.Hf, A.incidence_matrix(self.mem, ctx.ng, self.nt))
        return f, t, v, v


def initial_centrality(ctx, st):
    """c_j(r) = S_j(r) / max S_j over the genome's initial set, from its build-half initial members."""
    f, t, w = ctx.init_free
    use = ctx.build[f]
    nt = st.nt
    pos_of = np.full(nt, -1)
    pos_of[st.c_rows] = np.arange(len(st.c_rows))
    p = pos_of[t]
    sel = use & (p >= 0)
    Am = sp.csr_matrix((w[sel], (p[sel], f[sel])), shape=(len(st.c_rows), ctx.nfrag))
    den = np.asarray(Am @ ctx.bp).ravel()
    num = (Am @ ctx.Hm).tocsr()
    for j, row in enumerate(st.c_rows):
        gs = st.mem[row]
        if not gs or den[j] <= 0:
            st.cent[row] = [1.0] * len(gs)
            continue
        s = np.array([num[j, g] for g in gs]) / den[j]
        st.cent[row] = list(s / s.max()) if s.max() > 0 else [1.0] * len(gs)


# ============================================================================ algorithms
def apply_m_step(ctx, st, af, at, aw, use, shared, it, starved=None):
    res = A.m_step(af, at, aw, use, st.c_rows, ctx.Hm, ctx.Hc, ctx.bp, ctx.excluded, ctx.gid_rank,
                   exclusive=not shared, return_scores=True)
    newmem, why, scores = res
    for j, row in enumerate(st.c_rows):
        if not st.alive[row]:
            continue
        reason = why[j]
        if starved is not None and starved[row]:
            reason = "starved"
        if reason == "kept":
            st.mem[row] = newmem[j]
            s = np.array(scores[j])
            st.cent[row] = list(s / s.max()) if len(s) and s.max() > 0 else [1.0] * len(s)
        else:
            st.alive[row] = False
            st.mem[row], st.cent[row] = [], []
            st.why[int(row)] = (it, reason)
    if shared:
        for r, into in merge_identical(st.mem, st.alive, st.c_rows).items():
            st.alive[r] = False
            st.mem[r], st.cent[r] = [], []
            st.why[int(r)] = (it, f"merged:{st.names[into]}")
        if getattr(st, "merge_sub", False):                       # G1m (amendment 5)
            for r, into in merge_subsets(st.mem, st.alive, st.c_rows).items():
                st.alive[r] = False
                st.mem[r], st.cent[r] = [], []
                st.why[int(r)] = (it, f"subset_merged:{st.names[into]}")


def objective_row(ctx, st, assign, v_sims, it, note, mv=None, extra=None):
    f, t, w = assign
    v = A.lookup(v_sims[0], v_sims[1], v_sims[2], f, t, st.nt)
    row = dict(iteration=it, note=note, live_c=int(st.alive[st.c_rows].sum()),
               live_seeds=int(st.alive[st.classes == "seed"].sum()))
    for part, mpart in (("build", ctx.build), ("test", ctx.test)):
        for k in ("read_pair", "contig"):
            mk = ctx.free & mpart & (ctx.kind == k)
            sel = mk[f]
            row[f"{part}_{k}_share_omega"] = float((w[sel] * v[sel]).sum()) / max(float(ctx.omega[mk].sum()), 1.0)
            if mv is not None:
                row[f"{part}_{k}_moved"] = float(mv[mk].sum())
    row.update(extra or {})
    return row


def hard_stop(n_moved, n_hits, tol, repeat):
    """Why hard E/M stops after a round, or None to go on (amendment 11, Andrew 2026-12-15: "when the benefit of a
    subsequent cycle is below a threshold of improvement ... the cycling stops automatically and the last round
    orientation is kept"). An exact fixed point always stops. With a tolerance, a round that moves less than tol of
    the free build fragments with hits stops too, and so does a round that repeats an earlier state (the loop would
    only cycle). Without one (tol None, the validated default) only the fixed point or HARD_MAX stops."""
    if n_moved < 1e-9:
        return "fixed_point"
    if tol is not None:
        if n_moved < tol * n_hits:
            return "tolerance"
        if repeat:
            return "cycle"
    return None


def hard_em(ctx, st, cur, shared, label, max_iter=HARD_MAX):
    """Hard E/M from assignment cur (free fragments only): M-step (build half), then E-step, to an exact fixed
    point. Exclusive references unless shared (V2: centrality tie-break, identical sets merge). With ctx.stop_tol
    (--stop-tol, amendment 11) it also stops as hard_stop says; the last round's assignment is kept either way."""
    traj, seen = [], {}
    tol = getattr(ctx, "stop_tol", None)
    n_hits = float((ctx.free & ctx.build & (ctx.omega > 0)).sum())
    sims = st.sims(ctx, shared)
    traj.append(objective_row(ctx, st, cur, sims[:3], 0, f"{label} start"))
    converged = False
    stop, n_moved = "limit", None
    for it in range(1, max_iter + 1):
        apply_m_step(ctx, st, cur[0], cur[1], cur[2], ctx.build[cur[0]], shared, it)
        sims = st.sims(ctx, shared)
        new = A.e_step(sims[0], sims[1], sims[3], cur, st.nt)
        mv = A.moved(cur, new, st.nt, ctx.nfrag)
        cur = new
        row = objective_row(ctx, st, cur, sims[:3], it, "", mv)
        sig = hash((cur[0].tobytes(), cur[1].tobytes(), np.round(cur[2], 6).tobytes(),
                    tuple(tuple(m) for m in st.mem)))
        repeat = sig in seen
        if repeat:
            row["note"] = f"repeats iteration {seen[sig]}"
        seen.setdefault(sig, it)
        traj.append(row)
        n_moved = float(mv[ctx.free & ctx.build].sum())
        log(f"{label} iter {it}: live {row['live_c']} (seeds {row['live_seeds']}), moved {n_moved:,.1f}, "
            f"test rp {row['test_read_pair_share_omega']:.4f}, contig {row['test_contig_share_omega']:.4f}"
            + (f", moved share {n_moved / max(n_hits, 1.0):.5f} (stop below {tol})" if tol is not None else ""))
        why = hard_stop(n_moved, n_hits, tol, repeat)
        if why:
            converged, stop = why == "fixed_point", why
            break
    st.cur = cur
    out = dict(traj=traj, converged=converged, iterations=len(traj) - 1, sims=sims)
    if tol is not None:                    # recorded only with a tolerance, so tol None writes what it always did
        out.update(stop_reason=stop, stop_tol=tol,
                   moved_share_last=None if n_moved is None else n_moved / max(n_hits, 1.0))
    return out


def soft_em(ctx, st, label, max_iter=SOFT_MAX):
    """V3: window at AMB x best, split by abundance pi; pi and the `_c` sets rebuilt from build responsibilities."""
    traj = []
    pi = np.where(st.alive, 1.0, 0.0)
    pi /= pi.sum()
    sims = st.sims(ctx, False)
    f, t, w, n = soft_e_step(sims[0], sims[1], sims[2], pi)
    cur = (f, t, w)
    n_build = float((ctx.free & ctx.build & (ctx.omega > 0)).sum())
    traj.append(objective_row(ctx, st, cur, sims[:3], 0, f"{label} start (pi uniform)"))
    converged = False
    for it in range(1, max_iter + 1):
        b = ctx.build[cur[0]]
        resp = np.bincount(cur[1][b], weights=cur[2][b], minlength=st.nt)
        starved = np.zeros(st.nt, bool)
        starved[st.c_rows] = resp[st.c_rows] < STARVED
        apply_m_step(ctx, st, cur[0], cur[1], cur[2], b, True, it, starved=starved)
        merged = {r for r, (i, why) in st.why.items() if i == it and str(why).startswith("merged:")}
        for r in merged:                                    # a merged genome's abundance goes to its survivor
            into = st.names.index(st.why[r][1].split(":", 1)[1])
            resp[into] += resp[r]
        resp[~st.alive] = 0.0
        pi = resp / max(n_build, 1.0)
        sims = st.sims(ctx, False)
        f, t, w, n = soft_e_step(sims[0], sims[1], sims[2], pi)
        new = (f, t, w)
        mv = A.moved(cur, new, st.nt, ctx.nfrag)
        cur = new
        n_moved = float(mv[ctx.free & ctx.build].sum())
        row = objective_row(ctx, st, cur, sims[:3], it, "", mv, dict(pi_live=int((pi > 0).sum())))
        traj.append(row)
        log(f"{label} iter {it}: live {row['live_c']}, moved {n_moved:,.2f}, test rp {row['test_read_pair_share_omega']:.4f}")
        if n_moved < SOFT_STOP * n_build:
            converged = True
            break
    st.cur = cur
    st.pi = pi
    return dict(traj=traj, converged=converged, iterations=len(traj) - 1, sims=sims)


def cover_matrix(ctx, rows_mask, cols_mask=None):
    """CSC of matched bases restricted to fragments in rows_mask (and gids in cols_mask)."""
    M = (sp.diags(rows_mask.astype(np.float32)) @ ctx.Hm).tocsr()
    if cols_mask is not None:
        M = (M @ sp.diags(cols_mask.astype(np.float32))).tocsr()
    M.eliminate_zeros()
    return M.tocsc()


def fixed_cover(ctx, st):
    """Per fragment the best similarity to the fixed MAG and pooled targets."""
    inc = A.incidence_matrix(st.mem, ctx.ng, st.nt, rows=set(ctx.fixed_rows))
    f, t, v = A.target_sims(ctx.Hf, inc)
    out = np.zeros(ctx.nfrag)
    np.maximum.at(out, f, v)
    return out


def run_greedy(ctx, eligible, cover0, cand, label):
    M = cover_matrix(ctx, eligible)
    t0 = time.time()
    mn, mb = eligibility(ctx.a)
    picks, cover = greedy_cover(M, cover0, cand, ctx.bp, ctx.is_contig, ctx.gid_rank, min_n=mn, min_bp=mb)
    log(f"{label}: greedy picked {len(picks):,} in {time.time() - t0:.0f} s")
    return picks


def cover_curve(ctx, picks, cover0_test, test_mask, ks):
    """Test-half facility objective (share of Omega, read pairs and contigs) after the first k picks."""
    M = cover_matrix(ctx, test_mask)
    ip, ix, dv = M.indptr, M.indices, M.data.astype(np.float64)
    cover = cover0_test.copy()
    ks = sorted(set(k for k in ks if k <= len(picks)) | {len(picks)})
    out, nxt = [], 0
    om = {k: max(float(ctx.omega[test_mask & (ctx.kind == k)].sum()), 1.0) for k in ("read_pair", "contig")}

    def snap(k):
        return dict(k=k, **{f"test_{kk}_share_omega": float(cover[test_mask & (ctx.kind == kk)].sum()) / om[kk]
                            for kk in ("read_pair", "contig")})
    if ks and ks[0] == 0:
        out.append(snap(0))
        nxt = 1
    for i, p in enumerate(picks, 1):
        g = p["gid"]
        rows = ix[ip[g]:ip[g + 1]]
        cover[rows] = np.maximum(cover[rows], dv[ip[g]:ip[g + 1]])
        while nxt < len(ks) and ks[nxt] == i:
            out.append(snap(i))
            nxt += 1
    return out


# ============================================================================ evaluation
def near_duplicates(st, overlap=0.5):
    """Live `_c` genomes whose reference set is a proper-or-equal subset of another live genome's (subset), or shares
    >= overlap of the smaller set with another (overlap; includes subset). Counts genomes, not pairs."""
    live = [int(r) for r in st.c_rows if st.alive[r] and st.mem[r]]
    sets = {r: set(st.mem[r]) for r in live}
    by_ref = collections.defaultdict(list)
    for r in live:
        for g in sets[r]:
            by_ref[g].append(r)
    sub, ovl, shared_refs = set(), set(), sum(1 for g, rs in by_ref.items() if len(rs) > 1)
    for r in live:
        cnt = collections.Counter(o for g in sets[r] for o in by_ref[g] if o != r)
        for o, k in cnt.items():
            if k == len(sets[r]):
                sub.add(r)
            if k >= overlap * min(len(sets[r]), len(sets[o])):
                ovl.add(r)
    return dict(live=len(live), subset_of_another=len(sub), overlap_ge_half=len(ovl),
                references_in_several_genomes=shared_refs, references_held=len(by_ref))


def metrics(ctx, st, res, soft=False):
    f, t, w = st.cur
    sims = res["sims"]
    v = A.lookup(sims[0], sims[1], sims[2], f, t, st.nt)
    best, second = A.best_second(sims[0], sims[2].astype(np.float64), ctx.nfrag)
    _, bst, tie = A.best_and_ties(sims[0], sims[1], sims[2])
    n_vtie = np.bincount(sims[0][tie], minlength=ctx.nfrag)
    assigned_w = np.zeros(ctx.nfrag)
    np.add.at(assigned_w, f, w)
    simf = np.zeros(ctx.nfrag)
    np.add.at(simf, f, w * v)
    o = np.lexsort((t, -w, f))                                  # MAP: highest weight, then lowest row
    fo, to = f[o], t[o]
    first = np.concatenate([[True], fo[1:] != fo[:-1]]) if len(fo) else np.zeros(0, bool)
    map_sim = np.zeros(ctx.nfrag)
    map_sim[fo[first]] = A.lookup(sims[0], sims[1], sims[2], fo[first], to[first], st.nt)
    nwin = np.bincount(f, minlength=ctx.nfrag)
    out = {}
    init_key = ctx.init_free[0] * st.nt + ctx.init_free[1]
    held = collections.Counter(g for r in st.c_rows if st.alive[r] for g in st.mem[r])
    out["live_c"] = int(st.alive[st.c_rows].sum())
    out["live_seeds"] = int(st.alive[st.classes == "seed"].sum())
    out["seeds_total"] = int((st.classes == "seed").sum())
    out["refs_held"] = len(held)
    out["refs_shared"] = int(sum(1 for c in held.values() if c > 1))
    out["iterations"] = res.get("iterations")
    out["converged"] = res.get("converged")
    for k in ("stop_reason", "stop_tol", "moved_share_last"):          # amendment 11, only with --stop-tol
        if k in res:
            out[k] = res[k]
    for part, mpart in (("test", ctx.test), ("build", ctx.build)):
        for k in ("read_pair", "contig"):
            mk = ctx.free & mpart & (ctx.kind == k) & (ctx.omega > 0)
            n = int(mk.sum())
            asg = mk & (assigned_w > 0)
            na = int(asg.sum())
            pre = f"{part}_{k}_"
            om = float(ctx.omega[mk].sum())
            out[pre + "n_with_hits"] = n
            out[pre + "assigned_share"] = na / max(n, 1)
            out[pre + "share_omega"] = float(simf[mk].sum()) / max(om, 1.0)
            out[pre + "map_share_omega"] = float(map_sim[mk].sum()) / max(om, 1.0)
            out[pre + "ambiguous_share"] = float((asg & (second >= AMB * best) & (second > 0)).sum()) / max(na, 1)
            out[pre + "tie_decided_share"] = float((asg & (n_vtie >= 2)).sum()) / max(na, 1)
            if soft:
                out[pre + "split_share"] = float((asg & (nwin >= 2)).sum()) / max(na, 1)
            out[pre + "orphans"] = int((mk & (assigned_w == 0)).sum())
            out[pre + "censored_assigned_share"] = float((asg & ctx.censored).sum()) / max(na, 1)
            sel = mk[f]
            same = np.isin(f[sel] * st.nt + t[sel], init_key)
            out[pre + "same_target_as_current"] = float(w[sel][same].sum()) / max(na, 1)
    return out


def fold_inputs(ctx):
    from . import taxfold as T
    lin = T.gtdb_lineages(os.path.join(C.CACHE_ROOT, "refdb", "lineages.tsv"))
    if ctx.prod and not getattr(ctx.a, "taxfold_dir", None):
        # amendment 8 in production: no pool QC ran, so every MAG with step-1 references is a fold target (no
        # pool/non-pool order); a fold to several MAGs splits by their credited pairs (equally if none)
        sel = json.load(open(os.path.join(ctx.run_dir, "final", "selection.json")))
        refs = T.selected_refs(sel)
        targets = {m: r for m, r in refs.items() if r}
        own = dict(T.credited_pairs(os.path.join(ctx.run_dir, "recruit", "read_assignments.parquet"))["per_mag"])
        tiers = {m: v.get("tier") for m, v in sel.items()}
        return T, lin, targets, {}, own, tiers
    trows = C.read_tsv(os.path.join(ctx.a.taxfold_dir, "targets.tsv"))
    targets, nonpool, own = {}, {}, {}
    for r in trows:
        refs = T.split_list(r.get("references"))
        own[r["target"]] = float(r.get("own_pairs") or 0.0)
        if not refs:
            continue
        if str(r.get("kind", "")).startswith("mag:nonpool"):
            nonpool[r["target"]] = refs
        else:
            targets[r["target"]] = refs
    sel = json.load(open(os.path.join(ctx.run_dir, "final", "selection.json")))
    tiers = {m: v.get("tier") for m, v in sel.items()}
    qc = {r["cluster"]: r for r in C.read_tsv(os.path.join(ctx.run_dir, "pool", "cluster_qc.tsv"))}
    tiers[POOLED] = qc["27"].get("tier")
    if getattr(ctx, "no_kmeans", False) or ctx.prod:   # amendment 8: no pooled step-8 genome to fold onto
        targets.pop(POOLED, None)
    return T, lin, targets, nonpool, own, tiers


def check_c2(ctx, fin):
    T, lin, targets, nonpool, own, tiers = fin
    if not getattr(ctx.a, "taxfold_dir", None):
        return dict(skipped="no taxfold run (production: no step-8 clusters)")
    rows = C.read_tsv(os.path.join(ctx.a.taxfold_dir, "clusters.tsv"))
    recs = [dict(cluster=int(r["cluster"]), outcome=r["outcome"], tier=r["tier"] or None, top=r["top"] or None,
                 n_sampled=int(r["n_sampled"])) for r in rows]
    out, _ = T.fold(recs, lin, targets, nonpool, own, 1.0, tiers, nonpool_fold=True)
    by = {o["cluster"]: o for o in out}
    bad = 0
    for r in rows:
        o = by.get(int(r["cluster"]))
        got = (o["fold_rank"] or "", ";".join(o["fold_targets"])) if o else ("", "")
        want = (r.get("fold_rank") or "", r.get("fold_targets") or "")
        bad += got != want
    return dict(rows=len(rows), mismatches=bad, passed=bad == 0)


def genome_top_tier(ctx, st, row):
    """(top gid, mean member identity on it, tier, member mass by kind) of a live `_c` genome (all its members)."""
    f, t, w = st.cur
    top = st.mem[row][0]
    sel = t == row
    ff, ww = f[sel], w[sel]
    m = np.asarray(ctx.Hm[ff, top].todense()).ravel() if len(ff) else np.zeros(0)
    c = np.asarray(ctx.Hc[ff, top].todense()).ravel() if len(ff) else np.zeros(0)
    hit = (m > 0) & (c > 0)
    ident = float((ww[hit] * m[hit] / c[hit]).sum() / ww[hit].sum()) if hit.any() else None
    k = ctx.kind[ff]
    mass = dict(rp=float(ww[k == "read_pair"].sum()), contig=float(ww[k == "contig"].sum()),
                test_rp=float(ww[(k == "read_pair") & ctx.test[ff]].sum()))
    return top, ident, K.tier_of(ident), mass


def move_to_folds(ctx, st, folding, own, T):
    """Assignment with every folding genome's mass sent to its fold targets (split by own pairs, as taxfold)."""
    f, t, w = st.cur
    t_of = {n: i for i, n in enumerate(st.names)}
    nf, ntt, nw = [], [], []
    for f_, t_, w_ in zip(f, t, w):
        if int(t_) in folding:
            tg = [x for x in folding[int(t_)] if x in t_of]
            for x, ww_ in T.split(w_, tg, own).items():
                nf.append(f_)
                ntt.append(t_of[x])
                nw.append(ww_)
        else:
            nf.append(f_)
            ntt.append(t_)
            nw.append(w_)
    return np.array(nf, np.int64), np.array(ntt, np.int64), np.array(nw)


def fold_genus(ctx, st, sims, fin, ranks_ok=GENUS_RANKS):
    """Amendment 2 (F-genus): taxfold's matching (top reference lineage, tier ranks, MAG lineages capped by their
    step-1 tier, pool targets first) with the allowed ranks cut to species and genus. A genome whose only match is at
    family rank stays separate. Returns (summary, rows)."""
    T, lin, targets, nonpool, own, tiers = fin
    t_lins = {x: [T.cap_lineage(lin.get(g), tiers.get(x)) for g in refs] for x, refs in targets.items()}
    n_lins = {x: [T.cap_lineage(lin.get(g), tiers.get(x)) for g in refs] for x, refs in nonpool.items()}
    rows, folding, fam_only = [], {}, []
    masses = {}
    for row in st.c_rows:
        if not st.alive[row] or not st.mem[row]:
            continue
        top, ident, tier, mass = genome_top_tier(ctx, st, row)
        masses[int(row)] = mass
        top_lin = lin.get(str(ctx.vocab[top]))
        full = T.allowed_ranks(tier)
        ranks = tuple(r for r in full if r in ranks_ok)
        rank, hit, kind_ = None, [], None
        if top_lin and ranks:
            rank, hit = T.match(top_lin, t_lins, ranks)
            kind_ = "pool" if rank else None
            if not rank:
                rank, hit = T.match(top_lin, n_lins, ranks)
                kind_ = "nonpool" if rank else None
        frank = None
        if not rank and top_lin and full:
            frank, _ = T.match(top_lin, t_lins, full)
            if not frank:
                frank, _ = T.match(top_lin, n_lins, full)
        if rank:
            folding[int(row)] = hit
            outcome = "fold"
        elif frank:
            fam_only.append(int(row))
            outcome = f"kept_separate:{frank}_only"
        else:
            outcome = "no_match" if top_lin else "no_gtdb_lineage"
        rows.append(dict(genome=st.names[row], cls=st.classes[row], top=str(ctx.vocab[top]), tier=tier,
                         identity=ident, genus=(top_lin or {}).get("genus"), family=(top_lin or {}).get("family"),
                         outcome=outcome, fold_rank=rank or "", fold_kind=kind_ or "", fold_targets=";".join(hit),
                         free_read_pairs=mass["rp"], free_contigs=mass["contig"]))
    nf, ntt, nw = move_to_folds(ctx, st, folding, own, T)
    f, t, w = st.cur
    v = A.lookup(sims[0], sims[1], sims[2], f, t, st.nt)
    full_s = A.target_sims(ctx.Hf, A.incidence_matrix(st.mem, ctx.ng, st.nt))
    v2 = A.lookup(full_s[0], full_s[1], full_s[2], nf, ntt, st.nt)
    summ = dict(rule="species|genus only", genomes=len(rows), folding=len(folding),
                folding_seeds=int(sum(1 for r in folding if st.classes[r] == "seed")),
                by_rank=dict(collections.Counter(r["fold_rank"] for r in rows if r["fold_rank"])),
                by_kind=dict(collections.Counter(r["fold_kind"] for r in rows if r["fold_kind"])),
                family_only_kept=len(fam_only),
                no_gtdb_lineage=int(sum(1 for r in rows if r["outcome"] == "no_gtdb_lineage")),
                free_rp_on_folding=float(sum(masses[r]["rp"] for r in folding)),
                free_contigs_on_folding=float(sum(masses[r]["contig"] for r in folding)),
                free_rp_on_family_only=float(sum(masses[r]["rp"] for r in fam_only)))
    for k in ("read_pair", "contig"):
        mk = ctx.free & ctx.test & (ctx.kind == k)
        om = max(float(ctx.omega[mk & (ctx.omega > 0)].sum()), 1.0)
        summ[f"test_{k}_share_omega_before"] = float((w[mk[f]] * v[mk[f]]).sum()) / om
        summ[f"test_{k}_share_omega_after_fold"] = float((nw[mk[nf]] * v2[mk[nf]]).sum()) / om
    return summ, rows


def load_saved_state(ctx, root, v, half):
    """A State rebuilt from <root>/amend1_<v>_<half>/ (genomes.tsv, assignment.parquet), with its similarity table."""
    import pandas as pd
    d = os.path.join(root, f"amend1_{v}_{half}")
    g = pd.read_csv(os.path.join(d, "genomes.tsv"), sep="\t", keep_default_na=False)
    gid = {x: i for i, x in enumerate(ctx.vocab)}
    names = list(g.genome)
    alive = g.alive.astype(str).str.lower().eq("true").to_numpy()
    mem = [[gid[x] for x in str(r).split(";") if x in gid] if al else [] for r, al in zip(g.refs, alive)]
    st = State(ctx, mem, alive=list(alive), names=names, classes=list(g.cls))
    st.c_rows = np.array([i for i, c in enumerate(st.classes) if c in ("cgenome", "seed")], np.int64)
    asg = pd.read_parquet(os.path.join(d, "assignment.parquet"))
    t_of = {n: i for i, n in enumerate(names)}
    st.cur = (asg.fid.to_numpy(np.int64), np.array([t_of[x] for x in asg.target], np.int64), asg.w.to_numpy())
    o = np.lexsort((st.cur[1], st.cur[0]))
    st.cur = tuple(x[o] for x in st.cur)
    sims = A.target_sims(ctx.Hf, A.incidence_matrix(st.mem, ctx.ng, st.nt))
    return st, sims


def fold_check(ctx, st, res, fin):
    """Every live `_c` genome through taxfold's fold() as a cluster: top = its highest-S reference, tier = tier_of of
    its members' mean identity on it. Reports the genomes that would fold and the free mass they carry."""
    T, lin, targets, nonpool, own, tiers = fin
    f, t, w = st.cur
    recs, mass = [], {}
    Hm, Hc = ctx.Hm, ctx.Hc
    for row in st.c_rows:
        if not st.alive[row] or not st.mem[row]:
            continue
        top = st.mem[row][0]
        sel = t == row
        ff, ww = f[sel], w[sel]
        m = np.asarray(Hm[ff, top].todense()).ravel() if len(ff) else np.zeros(0)
        c = np.asarray(Hc[ff, top].todense()).ravel() if len(ff) else np.zeros(0)
        hit = (m > 0) & (c > 0)
        ident = float((ww[hit] * m[hit] / c[hit]).sum() / ww[hit].sum()) if hit.any() else None
        rp = float(ww[ctx.kind[ff] == "read_pair"].sum())
        recs.append(dict(cluster=int(row), outcome="FAILED_QC", tier=K.tier_of(ident), top=str(ctx.vocab[top]),
                         n_sampled=rp))
        mass[int(row)] = dict(identity=ident, rp=rp, contig=float(ww[ctx.kind[ff] == "contig"].sum()),
                              test_rp=float(ww[(ctx.kind[ff] == "read_pair") & ctx.test[ff]].sum()))
    out, _ = T.fold(recs, lin, targets, nonpool, own, 1.0, tiers, nonpool_fold=True)
    rows_out = []
    folding = {}
    for o in out:
        mrec = mass[o["cluster"]]
        rows_out.append(dict(genome=st.names[o["cluster"]], top=o["top"], tier=o["tier"],
                             identity=mrec["identity"], fold_rank=o["fold_rank"] or "",
                             fold_kind=o["fold_kind"] or "", fold_targets=";".join(o["fold_targets"]),
                             reason=o["reason"] or "", free_read_pairs=mrec["rp"], free_contigs=mrec["contig"]))
        if o["fold_rank"]:
            folding[o["cluster"]] = o["fold_targets"]
    # test similarity before and after sending the folding genomes' mass to their fold targets
    sims = res["sims"]
    t_of = {n: i for i, n in enumerate(st.names)}
    v = A.lookup(sims[0], sims[1], sims[2], f, t, st.nt)
    nf, ntt, nw = [], [], []
    for f_, t_, w_ in zip(f, t, w):
        if int(t_) in folding:
            tg = [x for x in folding[int(t_)] if x in t_of]
            sw = T.split(w_, tg, own)
            for x, ww_ in sw.items():
                nf.append(f_)
                ntt.append(t_of[x])
                nw.append(ww_)
        else:
            nf.append(f_)
            ntt.append(t_)
            nw.append(w_)
    nf, ntt, nw = np.array(nf, np.int64), np.array(ntt, np.int64), np.array(nw)
    full = A.target_sims(ctx.Hf, A.incidence_matrix(st.mem, ctx.ng, st.nt))
    v2 = A.lookup(full[0], full[1], full[2], nf, ntt, st.nt)
    summ = dict(genomes=len(out), folding=len(folding),
                folding_seeds=int(sum(1 for r in folding if st.classes[r] == "seed")),
                by_rank=dict(collections.Counter(o["fold_rank"] for o in out if o["fold_rank"])),
                by_kind=dict(collections.Counter(o["fold_kind"] for o in out if o["fold_rank"])),
                free_rp_on_folding=float(sum(mass[r]["rp"] for r in folding)),
                free_contigs_on_folding=float(sum(mass[r]["contig"] for r in folding)))
    for k in ("read_pair", "contig"):
        mk = ctx.free & ctx.test & (ctx.kind == k)
        om = max(float(ctx.omega[mk & (ctx.omega > 0)].sum()), 1.0)
        summ[f"test_{k}_share_omega_before"] = float((w[mk[f]] * v[mk[f]]).sum()) / om
        summ[f"test_{k}_share_omega_after_fold"] = float((nw[mk[nf]] * v2[mk[nf]]).sum()) / om
    return summ, rows_out


# ============================================================================ driver
def save(ctx, st, res, out_dir, extra):
    pd = ctx.pd
    os.makedirs(out_dir, exist_ok=True)
    pd.DataFrame(res["traj"]).to_csv(os.path.join(out_dir, "trajectory.tsv"), sep="\t", index=False)
    f, t, w = st.cur
    pd.DataFrame(dict(fid=f, target=np.array(st.names, dtype=object)[t], w=w)).to_parquet(
        os.path.join(out_dir, "assignment.parquet"), index=False)
    gen = []
    for row in st.c_rows:
        gen.append(dict(genome=st.names[row], cls=st.classes[row], alive=bool(st.alive[row]),
                        refs=";".join(ctx.vocab[st.mem[row]]) if st.mem[row] else "",
                        centrality=";".join(f"{c:.4f}" for c in st.cent[row]),
                        dissolved=";".join(map(str, st.why.get(int(row), ("", ""))))))
    for row in ctx.fixed_rows:
        gen.append(dict(genome=st.names[row], cls=st.classes[row], alive=True,
                        refs=";".join(ctx.vocab[st.mem[row]]), centrality="", dissolved=""))
    pd.DataFrame(gen).to_csv(os.path.join(out_dir, "genomes.tsv"), sep="\t", index=False)
    C.write_json(os.path.join(out_dir, "metrics.json"), extra)


def ignored_summary(ctx):
    """Amendment 7: the uninformative fragments left unassigned, and their share of Omega among free + ignored
    fragments with hits (the build and test shares elsewhere are over the free fragments only)."""
    out = {}
    for part, pm in (("build", ctx.build), ("test", ctx.test)):
        for k in ("read_pair", "contig"):
            mk = pm & (ctx.kind == k) & (ctx.omega > 0)
            ig, fr = float(ctx.omega[mk & ctx.ignored].sum()), float(ctx.omega[mk & ctx.free].sum())
            out[f"{part}_{k}"] = dict(n=int((mk & ctx.ignored).sum()), omega_share=ig / max(ig + fr, 1.0))
    return out


def run_variants(a):
    t_all = time.time()
    ctx = Ctx(a, a.half)
    ctx.stop_tol = getattr(a, "stop_tol", None)                 # amendment 11 (hard_stop); None: exact fixed point
    fin = fold_inputs(ctx)
    c2 = check_c2(ctx, fin)
    log(f"C2: {c2}")
    variants = a.variants.split(",")
    base = dict(half=a.half, C2=c2, free=int(ctx.free.sum()), pinned=int(ctx.pinned.sum()),
                pinned_by_dest={d: int((ctx.pinned & (ctx.dest == d)).sum()) for d in PINNED_DEST},
                censored=int(ctx.censored.sum()), with_step8_hits=ctx.n_with_step8,
                min_n=eligibility(a)[0], min_bp=eligibility(a)[1], amb=AMB, prod=ctx.prod,
                c0=ctx.X.get("c0"), uninformative=getattr(a, "uninformative", "assign"),
                ignored_uninformative=ignored_summary(ctx))
    states = {}
    empty = (np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0))
    for v in variants:
        t0 = time.time()
        out_dir = os.path.join(a.out_root, f"amend1_{v}_{a.half}{a.tag}")
        st = State(ctx, ctx.init_members)
        soft = False
        extra = {}
        if v == "V0":
            st.cur = ctx.init_free
            res = dict(traj=[], sims=st.sims(ctx, False), iterations=0, converged=None)
        elif v in ("V1c", "V1a"):
            cur = ctx.init_free
            if v == "V1a":
                s0 = st.sims(ctx, False)
                cur = A.e_step(s0[0], s0[1], s0[3], empty, st.nt)
            res = hard_em(ctx, st, cur, False, v)
        elif v in ("V2c", "V2a"):
            initial_centrality(ctx, st)
            cur = ctx.init_free
            if v == "V2a":
                s0 = st.sims(ctx, True)
                cur = A.e_step(s0[0], s0[1], s0[3], empty, st.nt)
            res = hard_em(ctx, st, cur, True, v)
        elif v == "V3":
            soft = True
            res = soft_em(ctx, st, v)
        elif v in ("V4", "G1s", "G1m"):                            # G1s: shared references (amendment 4)
            shared = v in ("G1s", "G1m")                             # G1m: + subset merge (amendment 5)
            st.merge_sub = v == "G1m"
            for row in st.c_rows:                                   # from scratch: no step-8 genomes
                st.alive[row] = False
                st.mem[row], st.cent[row] = [], []
                st.why[int(row)] = (0, "replaced_by_greedy")
            cov_fixed = fixed_cover(ctx, st)
            elig = ctx.free & ctx.build & (ctx.omega > 0)
            picks = run_greedy(ctx, elig, np.where(elig, cov_fixed, 0.0), ~ctx.excluded, v)
            tmask = ctx.free & ctx.test & (ctx.omega > 0)
            k_v1 = (int(states["V1c"].alive[states["V1c"].c_rows].sum()),) if "V1c" in states else ()
            curve = cover_curve(ctx, picks, np.where(tmask, cov_fixed, 0.0), tmask, (0,) + K_CHECKPOINTS
                                + tuple(a.k_extra) + k_v1)
            st.add_seeds([p["gid"] for p in picks], ctx.vocab)
            s0 = st.sims(ctx, shared)
            cur = A.e_step(s0[0], s0[1], s0[3], empty, st.nt)
            res = hard_em(ctx, st, cur, shared, v)
            os.makedirs(out_dir, exist_ok=True)
            ctx.pd.DataFrame([dict(rank=i + 1, gid=ctx.vocab[p["gid"]], **{k: p[k] for k in p if k != "gid"})
                              for i, p in enumerate(picks)]).to_csv(os.path.join(out_dir, "cover.tsv"),
                                                                    sep="\t", index=False)
            extra["cover_curve"] = curve
            extra["picks"] = len(picks)
            extra["picks_contig_gain_share"] = (sum(p["contig_gain"] for p in picks)
                                                / max(sum(p["gain"] for p in picks), 1.0))
        elif v in SEED_SOURCE:
            src = SEED_SOURCE[v]
            st1 = states.get(src)
            if st1 is None:
                raise SystemExit(f"{v} needs {src} in the same call (run {src} first)")
            st = State(ctx, st1.mem, st1.cent, st1.alive, st1.names, st1.classes)
            st.why = dict(st1.why)
            cur = st1.cur
            assigned = np.zeros(ctx.nfrag, bool)
            assigned[cur[0]] = True
            orph = ctx.free & ctx.build & (ctx.omega > 0) & ~assigned
            picks = run_greedy(ctx, orph, np.zeros(ctx.nfrag), ~ctx.excluded, v)
            st.add_seeds([p["gid"] for p in picks], ctx.vocab)
            s0 = st.sims(ctx, False)                            # seeds get members before the first M-step
            cur = A.e_step(s0[0], s0[1], s0[3], cur, st.nt)
            res = hard_em(ctx, st, cur, False, v)
            os.makedirs(out_dir, exist_ok=True)
            ctx.pd.DataFrame([dict(rank=i + 1, gid=ctx.vocab[p["gid"]], **{k: p[k] for k in p if k != "gid"})
                              for i, p in enumerate(picks)]).to_csv(os.path.join(out_dir, "cover.tsv"),
                                                                    sep="\t", index=False)
            extra["picks"] = len(picks)
            extra["orphans_before_seeding_build"] = {k: int((orph & (ctx.kind == k)).sum())
                                                     for k in ("read_pair", "contig")}
            tm = ctx.free & ctx.test & (ctx.omega > 0)
            prev = set(st1.cur[0].tolist())
            torph = tm & ~np.isin(np.arange(ctx.nfrag), list(prev))
            now = np.zeros(ctx.nfrag, bool)
            now[st.cur[0]] = True
            extra["test_orphans_given_a_genome"] = {k: [int((torph & now & (ctx.kind == k)).sum()),
                                                        int((torph & (ctx.kind == k)).sum())]
                                                    for k in ("read_pair", "contig")}
        else:
            raise SystemExit(f"unknown variant {v}")
        states[v] = st
        met = metrics(ctx, st, res, soft=soft)
        fsum, frows = fold_check(ctx, st, res, fin)
        gsum, grows = fold_genus(ctx, st, res["sims"], fin)
        met.update(extra)
        met["fold_check"] = fsum
        met["fold_genus"] = gsum
        met["dissolved"] = dict(collections.Counter(str(w_).split(":")[0] for _, w_ in st.why.values()))
        met["near_duplicates"] = near_duplicates(st)
        if ctx.unpinned.any():
            f_, t_, w_ = st.cur
            u = ctx.unpinned[f_]
            dest_cls = collections.Counter()
            for c_, ww in zip(st.classes[t_[u]], w_[u]):
                dest_cls[str(c_)] += float(ww)
            n_u = {k: int((ctx.unpinned & (ctx.kind == k)).sum()) for k in ("read_pair", "contig")}
            tot = np.bincount(t_, weights=w_, minlength=st.nt)
            umass = np.bincount(t_[u], weights=w_[u], minlength=st.nt)
            live = [r for r in st.c_rows if st.alive[r] and tot[r] > 0]
            mostly = [r for r in live if umass[r] > 0.5 * tot[r]]
            met["unpinned"] = dict(fragments=n_u, assigned_by_class=dict(dest_cls),
                                   unassigned=float(ctx.unpinned.sum() - w_[u].sum()),
                                   genomes_mostly_unpinned=len(mostly),
                                   genomes_with_any_unpinned=int(sum(1 for r in live if umass[r] > 0)))
        met["seconds"] = round(time.time() - t0, 1)
        met.update(base)
        os.makedirs(out_dir, exist_ok=True)
        ctx.pd.DataFrame(frows).to_csv(os.path.join(out_dir, "fold_check.tsv"), sep="\t", index=False)
        ctx.pd.DataFrame(grows).to_csv(os.path.join(out_dir, "fold_genus.tsv"), sep="\t", index=False)
        save(ctx, st, res, out_dir, met)
        log(f"{v} done in {met['seconds']} s: live {met['live_c']}, test rp {met['test_read_pair_share_omega']:.4f}, "
            f"amb {met['test_read_pair_ambiguous_share']:.3f}, fold {fsum['folding']}")
    log(f"all done in {time.time() - t_all:.0f} s")


def compare(a):
    import pandas as pd
    rows = []
    gens, asg = {}, {}
    for v in VARIANTS:
        for half in ("even", "odd"):
            d = os.path.join(a.out_root, f"amend1_{v}_{half}")
            if not os.path.isfile(os.path.join(d, "metrics.json")):
                continue
            m = json.load(open(os.path.join(d, "metrics.json")))
            flat = {k: x for k, x in m.items() if not isinstance(x, (dict, list))}
            flat.update({f"fold_{k}": x for k, x in m["fold_check"].items() if not isinstance(x, dict)})
            rows.append(dict(variant=v, **flat))
            g = pd.read_csv(os.path.join(d, "genomes.tsv"), sep="\t", keep_default_na=False)
            gens[(v, half)] = {r.genome: set(str(r.refs).split(";")) - {""} for r in g.itertuples()}
            asg[(v, half)] = pd.read_parquet(os.path.join(d, "assignment.parquet"))
    rep = []

    def agree(x, y, gx, gy, label):
        mx = x.sort_values(["fid", "w"], ascending=[True, False]).drop_duplicates("fid").set_index("fid").target
        my = y.sort_values(["fid", "w"], ascending=[True, False]).drop_duplicates("fid").set_index("fid").target
        both = mx.index.intersection(my.index)
        ari = adjusted_rand(mx.loc[both].to_numpy(), my.loc[both].to_numpy())
        j = x[x.fid.isin(both)].merge(y[y.fid.isin(both)], on="fid", suffixes=("_x", "_y"))
        pair_ok = {}
        for tx, ty in set(zip(j.target_x, j.target_y)):
            pair_ok[(tx, ty)] = bool(tx == ty or (gx.get(tx, set()) & gy.get(ty, set())))
        ww = (j.w_x * j.w_y).to_numpy()
        okm = np.array([pair_ok[(tx, ty)] for tx, ty in zip(j.target_x, j.target_y)], bool)
        tot, ok = float(ww.sum()), float(ww[okm].sum())
        n_any = len(mx.index.union(my.index))
        return dict(comparison=label, fragments_both=int(len(both)), fragments_either=int(n_any),
                    ari_major=ari, reference_overlap_agreement=ok / max(tot, 1e-12))
    for v in VARIANTS:
        if (v, "even") in asg and (v, "odd") in asg:
            rep.append(dict(variant=v, **agree(asg[(v, "even")], asg[(v, "odd")], gens[(v, "even")],
                                               gens[(v, "odd")], "even_vs_odd_build")))
    for c_, a_ in (("V1c", "V1a"), ("V2c", "V2a")):
        for half in ("even", "odd"):
            if (c_, half) in asg and (a_, half) in asg:
                rep.append(dict(variant=f"{c_}|{a_}", **agree(asg[(c_, half)], asg[(a_, half)], gens[(c_, half)],
                                                             gens[(a_, half)], f"start_current_vs_argmax_{half}")))
    pd.DataFrame(rows).to_csv(os.path.join(a.out_root, "amend1_compare.tsv"), sep="\t", index=False)
    pd.DataFrame(rep).to_csv(os.path.join(a.out_root, "amend1_reproducibility.tsv"), sep="\t", index=False)
    log(f"compare: {len(rows)} variant rows, {len(rep)} agreement rows")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    for k in ("--run-dir", "--work", "--out-root"):
        r.add_argument(k, required=True)
    for k in ("--taxfold-dir", "--cpg-dir", "--cpg-hits-dir", "--exclude-credited-from"):
        r.add_argument(k, help="pilot inputs (required without --prod)")
    r.add_argument("--prod", action="store_true",
                   help="amendment 8: a run whose step 8 stopped at top hits (cpg_prod.setup_prod; implies "
                        "--no-kmeans); --work holds cpg_prod's hits.npz and mag_targets.json")
    r.add_argument("--subsample", type=float, help="--prod only: keep this share of fragments (nested hash)")
    r.add_argument("--min-n", type=int, help="greedy eligibility: members (default: 10 for a pilot half, 20 for "
                                             "--half all)")
    r.add_argument("--min-bp", type=float, help="greedy eligibility: bp (default: 2,500 for a pilot half, 5,000 for "
                                                "--half all)")
    r.add_argument("--half", choices=("even", "odd", "all"), required=True)
    r.add_argument("--variants", default=",".join(VARIANTS))
    r.add_argument("--k-extra", type=int, nargs="*", default=[])
    r.add_argument("--mag-refs", choices=("groups", "selected"), default="groups")
    r.add_argument("--unpin-ranks", nargs="*", default=[], help="amendment 3: free taxfold folds at these ranks")
    r.add_argument("--tag", default="", help="suffix for the output directories")
    r.add_argument("--uninformative", choices=("ignore", "assign"), default="ignore",
                   help="amendment 7 (Andrew, decision 3): free fragments step 8 calls uninformative stay "
                        "unassigned (ignore); runs before amendment 7 assigned them (assign)")
    r.add_argument("--tophits", help="step 8's top-hit status for --work's hits (tophits_n1000.npz); default: the "
                                     "run's own step-8 status")
    r.add_argument("--no-kmeans", action="store_true",
                   help="amendment 8, option (b): no step-8 clusters, so no fold/pool pins and no pooled genome")
    r.add_argument("--censor-n", type=int, default=CENSOR_N,
                   help="step-8 -N of the hits in --work (amendment 5: 1000); fragments with that many are censored")
    r.add_argument("--stop-tol", type=float, default=None,
                   help="amendment 11: hard E/M also stops once a round moves less than this share of the free build "
                        "fragments with hits, or repeats an earlier state; the last round is kept (production 0.001). "
                        "Default: run to an exact fixed point or HARD_MAX, as validated")
    c = sub.add_parser("compare")
    c.add_argument("--out-root", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "run":
        a.out = a.out_root
        run_variants(a)
    else:
        compare(a)


if __name__ == "__main__":
    main()
