import itertools

import numpy as np
import scipy.sparse as sp

from mag_pipeline import cpg_algos as G
from mag_pipeline import cpg_assign as A


def test_soft_e_step_window_and_abundance():
    # fragment 0: targets 0 (100), 1 (95), 2 (50); window at 0.9 -> {0, 1}, split by pi 3:1
    # fragment 1: targets 2 (10), 3 (10) with pi 0 on both -> uniform
    sf = np.array([0, 0, 0, 1, 1])
    st = np.array([0, 1, 2, 2, 3])
    sv = np.array([100, 95, 50, 10, 10], np.float32)
    f, t, w, n = G.soft_e_step(sf, st, sv, np.array([0.6, 0.2, 0.0, 0.0]))
    got = {(int(a), int(b)): round(float(c), 6) for a, b, c in zip(f, t, w)}
    assert got == {(0, 0): 0.75, (0, 1): 0.25, (1, 2): 0.5, (1, 3): 0.5}
    # a zero-abundance target inside a window with positive mass gets nothing
    f, t, w, _ = G.soft_e_step(np.array([0, 0]), np.array([0, 1]), np.array([10, 10], np.float32),
                               np.array([1.0, 0.0]))
    assert list(t) == [0] and list(w) == [1.0]


def test_centrality_breaks_exact_ties_only():
    # gid 0 held by targets 0 (centrality 0.4) and 1 (centrality 1.0); gid 1 only by target 0
    Hm = sp.csr_matrix(np.array([[50, 0], [50, 51]], np.float32))
    inc = A.incidence_matrix([[0, 1], [0]], 2, 2, weights=[[0.4, 1.0], [1.0]])
    f, t, key = A.target_sims(Hm, inc, centrality=True)
    win = A.e_step(f, t, key, (np.zeros(0, np.int64),) * 2 + (np.zeros(0),), 2)
    # fragment 0 ties on 50 bases: target 1 holds gid 0 more centrally -> target 1
    # fragment 1: 51 bases on target 0 beats 50 on target 1 whatever the centrality
    assert dict(zip(win[0].tolist(), win[1].tolist())) == {0: 1, 1: 0}
    assert np.array_equal(np.floor(key), np.array([50, 50, 51, 50]))


def test_merge_identical():
    mem = [[3], [1, 2], [2, 1], [4], [1, 2]]
    alive = np.array([True, True, True, True, False])
    assert G.merge_identical(mem, alive, [0, 1, 2, 3, 4]) == {2: 1}


def _naive_greedy(M, cover0, cand, bp, min_n, min_bp, amb):
    M = M.toarray().astype(float)
    cover = cover0.astype(float).copy()
    alive = set(np.flatnonzero(cand).tolist())
    picks = []
    while True:
        best = None
        for g in sorted(alive):
            col = M[:, g]
            gain = np.maximum(0, col - cover).sum()
            win = (cover < amb * col) & (col > 0)
            if gain <= 0 or (win.sum() < min_n and bp[win].sum() < min_bp):
                continue
            if best is None or gain > best[0]:
                best = (gain, g)
        if best is None:
            return picks
        picks.append(best[1])
        cover = np.maximum(cover, M[:, best[1]])
        alive.discard(best[1])


def test_greedy_cover_matches_naive():
    rng = np.random.default_rng(7)
    for trial in range(20):
        nf, ng = 40, 12
        dense = rng.integers(0, 150, (nf, ng)) * (rng.random((nf, ng)) < 0.3)
        M = sp.csc_matrix(dense.astype(np.float32))
        cover0 = rng.integers(0, 60, nf) * (rng.random(nf) < 0.3)
        bp = np.full(nf, 300.0)
        cand = rng.random(ng) < 0.9
        rank = np.arange(ng)
        picks, cover = G.greedy_cover(M, cover0, cand, bp, np.zeros(nf, bool), rank, min_n=3, min_bp=1e9)
        got = [p["gid"] for p in picks]
        want = _naive_greedy(M, cover0, cand, bp, 3, 1e9, 0.9)
        # same gains in the same order (ties may pick different but equal-gain columns)
        assert len(got) == len(want), (trial, got, want)
        assert np.allclose(cover, np.maximum(cover0, dense[:, got].max(axis=1) if got else cover0))
        assert all(p["n_new"] >= 3 for p in picks)


def test_greedy_size_rule_and_bp():
    # one column wins 2 fragments (below min_n 3) but holds 3,000 bp -> opens on bp
    M = sp.csc_matrix(np.array([[100, 0], [100, 0], [0, 10]], np.float32))
    bp = np.array([1500.0, 1500.0, 300.0])
    picks, _ = G.greedy_cover(M, np.zeros(3), np.array([True, True]), bp, np.zeros(3, bool), np.arange(2),
                              min_n=3, min_bp=2500)
    assert [p["gid"] for p in picks] == [0]


def test_adjusted_rand():
    a = np.array(list("aabbcc"))
    assert G.adjusted_rand(a, np.array(list("xxyyzz"))) == 1.0
    assert abs(G.adjusted_rand(a, np.array(list("xyzxyz")))) < 0.5
    for p in itertools.permutations("abc"):
        assert G.adjusted_rand(a, np.array([p["abc".index(c)] for c in a])) == 1.0


def test_merge_subsets_amendment5():
    from mag_pipeline import cpg_algos as G
    mem = [[1], [1, 2], [1, 2, 3], [4], [5, 6], [6], []]
    alive = [True, True, True, True, True, True, False]
    m = G.merge_subsets(mem, alive, [0, 1, 2, 3, 4, 5, 6])
    assert m == {0: 1, 1: 2, 5: 4}          # smallest superset; 3 and the dead row stay
    alive[2] = False
    assert G.merge_subsets(mem, alive, [0, 1, 2, 3, 4, 5, 6]) == {0: 1, 5: 4}


def test_build_is_g1m():
    from mag_pipeline import cpg_algos as G
    assert G.BUILD == "G1m" and G.BUILD in G.VARIANTS


def test_uninformative_ignored_by_default_amendment7():
    import types
    ap_args = ["run"] + sum([[k, "x"] for k in ("--run-dir", "--work", "--taxfold-dir", "--cpg-dir", "--cpg-hits-dir",
                                                 "--exclude-credited-from", "--out-root")], []) + ["--half", "even"]
    seen = {}
    G_run = G.run_variants
    try:
        G.run_variants = lambda args: seen.setdefault("a", args)
        G.main(ap_args)
    finally:
        G.run_variants = G_run
    assert seen["a"].uninformative == "ignore" and seen["a"].tophits is None
    # ignored_summary: Omega share of the ignored fragments among free + ignored, per part and kind
    ctx = types.SimpleNamespace(
        build=np.array([1, 1, 1, 0, 0, 0], bool), test=np.array([0, 0, 0, 1, 1, 1], bool),
        kind=np.array(["read_pair"] * 6, object), omega=np.array([100., 300., 0., 50., 150., 10.]),
        ignored=np.array([1, 0, 1, 0, 1, 0], bool), free=np.array([0, 1, 0, 1, 0, 1], bool))
    s = G.ignored_summary(ctx)
    assert s["build_read_pair"] == dict(n=1, omega_share=0.25)            # fragment 2 has no hits
    assert s["test_read_pair"]["n"] == 1 and abs(s["test_read_pair"]["omega_share"] - 150 / 210) < 1e-12
    assert s["test_contig"] == dict(n=0, omega_share=0.0)


def test_eligibility_full_sample_keeps_step8_rule():
    """Andrew 2026-12-10: a whole-sample build keeps step 8's 20 / 5,000 bp; pilot halves stay halved."""
    import argparse
    from mag_pipeline import cpg_algos as G
    ns = argparse.Namespace
    assert G.eligibility(ns(half="all", min_n=None, min_bp=None)) == (20, 5000.0)
    assert G.eligibility(ns(half="even", min_n=None, min_bp=None)) == (10, 2500.0)
    assert G.eligibility(ns(half="all", min_n=10, min_bp=2500)) == (10, 2500.0)


def test_hard_stop_tolerance_amendment11():
    # an exact fixed point always stops, with or without a tolerance
    assert G.hard_stop(0.0, 1000, None, False) == "fixed_point"
    assert G.hard_stop(0.0, 1000, 0.001, True) == "fixed_point"
    # without a tolerance (the validated default) only the fixed point stops, even on a repeated state
    assert G.hard_stop(0.5, 1000, None, False) is None
    assert G.hard_stop(0.5, 1000, None, True) is None
    # with tol 0.001 of 1,000,000 fragments with hits: below 1,000 moved stops, at or above goes on
    assert G.hard_stop(999.0, 1_000_000, 0.001, False) == "tolerance"
    assert G.hard_stop(1000.0, 1_000_000, 0.001, False) is None
    # a repeated state above the tolerance would only cycle: stop
    assert G.hard_stop(5000.0, 1_000_000, 0.001, True) == "cycle"


def _drive_hard_em(monkeypatch, assigns, moves, tol, max_iter=G.HARD_MAX, ctx=None):
    """hard_em with its M-step, sims, E-step and move count stubbed: round i returns assigns[i-1] and moves[i-1]
    (a number, put on fragment 0, or a per-fragment vector), so only the stop logic of the loop is exercised."""
    import types
    script = iter(zip(assigns, moves))
    state = {}

    def e_step(*a, **k):
        nxt, mv = next(script)
        state["mv"] = mv
        return nxt

    def moved(cur, new, nt, nfrag):
        if np.ndim(state["mv"]):
            return np.asarray(state["mv"], float)
        out = np.zeros(nfrag)
        out[0] = state["mv"]
        return out

    monkeypatch.setattr(G, "apply_m_step", lambda *a, **k: None)
    monkeypatch.setattr(G, "objective_row", lambda *a, **k: dict(
        live_c=2, live_seeds=2, test_read_pair_share_omega=0.0, test_contig_share_omega=0.0, note=""))
    monkeypatch.setattr(G, "log", lambda msg: None)
    monkeypatch.setattr(G.A, "e_step", e_step)
    monkeypatch.setattr(G.A, "moved", moved)
    if ctx is None:
        n = 4
        ctx = types.SimpleNamespace(free=np.ones(n, bool), build=np.ones(n, bool), omega=np.ones(n), nfrag=n)
    ctx.stop_tol = tol
    n = ctx.nfrag
    st = types.SimpleNamespace(nt=2, mem=[[0], [1]], sims=lambda ctx, shared: (None, None, None, None))
    start = (np.arange(n), np.zeros(n, np.int64), np.ones(n))
    return G.hard_em(ctx, st, start, False, "t", max_iter=max_iter), st


def _assign(targets):
    t = np.array(targets, np.int64)
    return (np.arange(len(t)), t, np.ones(len(t)))


def test_hard_em_tolerance_stop_keeps_last_round(monkeypatch):
    # 4 fragments with hits, tol 0.3: stop once a round moves under 1.2; round 2 moves 1.0
    a1, a2, a3 = _assign([1, 0, 0, 0]), _assign([1, 1, 0, 0]), _assign([1, 1, 1, 0])
    out, st = _drive_hard_em(monkeypatch, [a1, a2, a3], [2.0, 1.0, 1.0], 0.3)
    assert out["iterations"] == 2 and out["converged"] is False
    assert out["stop_reason"] == "tolerance" and out["stop_tol"] == 0.3
    assert abs(out["moved_share_last"] - 0.25) < 1e-12
    assert (st.cur[1] == a2[1]).all()                      # the stopping round's assignment is what is kept


def test_hard_em_cycle_stop(monkeypatch):
    # A, B, A: round 3 repeats round 1 while moving above tol -> cycle
    a, b = _assign([1, 0, 0, 0]), _assign([0, 1, 0, 0])
    out, st = _drive_hard_em(monkeypatch, [a, b, a, b], [2.0, 2.0, 2.0, 2.0], 0.01)
    assert out["iterations"] == 3 and out["stop_reason"] == "cycle" and out["converged"] is False
    assert out["traj"][3]["note"] == "repeats iteration 1"


def test_hard_em_without_tolerance_unchanged(monkeypatch):
    # tol None: the same repeating, slowly moving rounds run to the exact fixed point, and no amendment-11 keys
    a, b = _assign([1, 0, 0, 0]), _assign([0, 1, 0, 0])
    out, _ = _drive_hard_em(monkeypatch, [a, b, a, a], [2.0, 2.0, 0.5, 0.0], None)
    assert out["iterations"] == 4 and out["converged"] is True
    assert not {"stop_reason", "stop_tol", "moved_share_last"} & set(out)
    # and the limit still ends a build that never settles
    out, _ = _drive_hard_em(monkeypatch, [a, b, a], [2.0, 2.0, 2.0], None, max_iter=3)
    assert out["iterations"] == 3 and out["converged"] is False and "stop_reason" not in out


def test_hard_em_moved_share_denominator(monkeypatch):
    # 6 fragments: 0-2 free build with hits, 3 free build without hits (omega 0), 4 free test-only, 5 pinned.
    # Moves outside free & build (fragments 4 and 5) must not count; the denominator is 3 (free & build & omega > 0).
    import types
    ctx = types.SimpleNamespace(free=np.array([1, 1, 1, 1, 1, 0], bool), build=np.array([1, 1, 1, 1, 0, 1], bool),
                                omega=np.array([5., 5., 5., 0., 5., 5.]), nfrag=6)
    a1, a2 = _assign([1, 0, 0, 0, 0, 0]), _assign([1, 1, 0, 0, 0, 0])
    mv1 = [1.0, 1.0, 0.0, 0.0, 9.0, 9.0]               # build moves 2.0 = 0.667 of 3: above tol 0.4
    mv2 = [0.0, 1.0, 0.0, 0.0, 9.0, 9.0]               # build moves 1.0 = 0.333 of 3: below tol 0.4
    out, _ = _drive_hard_em(monkeypatch, [a1, a2], [mv1, mv2], 0.4, ctx=ctx)
    assert out["iterations"] == 2 and out["stop_reason"] == "tolerance"
    assert abs(out["moved_share_last"] - 1.0 / 3.0) < 1e-12


def test_hard_em_limit_under_tolerance(monkeypatch):
    # with a tolerance, a build that keeps moving above it without repeating runs to max_iter and says "limit"
    assigns = [_assign([1, 0, 0, 0]), _assign([1, 1, 0, 0]), _assign([1, 1, 1, 0])]
    out, _ = _drive_hard_em(monkeypatch, assigns, [2.0, 2.0, 2.0], 0.1, max_iter=3)
    assert out["iterations"] == 3 and out["stop_reason"] == "limit" and out["converged"] is False
    assert abs(out["moved_share_last"] - 0.5) < 1e-12


def test_hard_stop_tolerance_before_cycle():
    # a repeated state that also moves below the tolerance is reported as a tolerance stop
    assert G.hard_stop(500.0, 1_000_000, 0.001, True) == "tolerance"
