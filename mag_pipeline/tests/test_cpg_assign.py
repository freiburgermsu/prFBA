"""cpg_assign core: target similarity by max over members, sticky ties, exclusive M-step, moved mass."""
import numpy as np
import scipy.sparse as sp

from mag_pipeline import cpg_assign as A


def _H(rows, nf, ng):
    f, g, v = zip(*rows)
    return sp.csr_matrix((np.array(v, np.float32), (f, g)), shape=(nf, ng))


def test_target_sims_max_over_members():
    # fragment 0 hits gid 0 (100) and gid 1 (80); fragment 1 hits gid 1 (50)
    Hm = _H([(0, 0, 100), (0, 1, 80), (1, 1, 50)], 2, 3)
    # target 0 = {0, 1}, target 1 = {1}, target 2 = {2}
    inc = sp.csr_matrix((np.ones(3), ([0, 1, 1], [0, 0, 1])), shape=(3, 3))
    f, t, v = A.target_sims(Hm, inc)
    got = {(int(a), int(b)): float(c) for a, b, c in zip(f, t, v)}
    assert got == {(0, 0): 100.0, (0, 1): 80.0, (1, 0): 50.0, (1, 1): 50.0}


def test_e_step_sticky_ties_and_split():
    # fragment 0: tie between targets 0 and 1, currently on 1 -> stays on 1
    # fragment 1: tie between 0 and 1, currently on 2 (not in the tie) -> split 0.5/0.5
    # fragment 2: unique best 2, currently unassigned -> 2
    sf = np.array([0, 0, 1, 1, 1, 2, 2])
    st = np.array([0, 1, 0, 1, 2, 0, 2])
    sv = np.array([10, 10, 7, 7, 3, 1, 5], np.float32)
    cur = (np.array([0, 1]), np.array([1, 2]), np.array([1.0, 1.0]))
    nf, nt_, nw = A.e_step(sf, st, sv, cur, 3)
    got = {(int(a), int(b)): round(float(c), 3) for a, b, c in zip(nf, nt_, nw)}
    assert got == {(0, 1): 1.0, (1, 0): 0.5, (1, 1): 0.5, (2, 2): 1.0}


def test_moved_counts_unassigned_as_a_target():
    old = (np.array([0, 1]), np.array([0, 1]), np.array([1.0, 1.0]))
    new = (np.array([0, 1, 1, 2]), np.array([0, 0, 1, 1]), np.array([1.0, 0.5, 0.5, 1.0]))
    mv = A.moved(old, new, 2, 4)
    assert np.allclose(mv, [0.0, 0.5, 1.0, 0.0])


def test_m_step_exclusive_window_floor():
    # 3 fragments of 100 bp; gids 0..3; gid 3 is excluded (MAG-owned)
    Hm = _H([(0, 0, 90), (0, 1, 60), (1, 0, 80), (1, 3, 99), (2, 1, 70), (2, 2, 1)], 3, 4)
    Hc = _H([(0, 0, 95), (0, 1, 70), (1, 0, 85), (1, 3, 100), (2, 1, 75), (2, 2, 2)], 3, 4)
    bp = np.full(3, 100.0)
    excluded = np.array([False, False, False, True])
    gid_rank = np.arange(4)
    # targets: 5 = genome A (fragments 0, 1), 6 = genome B (fragment 2), 7 = genome C (no members)
    af, at, aw = np.array([0, 1, 2]), np.array([5, 5, 6]), np.ones(3)
    c_rows = np.array([5, 6, 7])
    out, why = A.m_step(af, at, aw, np.ones(3, bool), c_rows, Hm, Hc, bp, excluded, gid_rank)
    # A: S(0) = 170/200 = 0.85, S(1) = 60/200 = 0.30 -> gid 1 below 0.5 x 0.85, and B has S(1) = 0.70 > 0.30
    # B: owns gid 1 (0.70) and gid 2 (0.01, below the window)
    assert out[0] == [0] and out[1] == [1]
    assert why == {0: "kept", 1: "kept", 2: "no_members"}
    # without exclusivity A would still drop gid 1 by the window; B keeps gid 1 only
    out2, _ = A.m_step(af, at, aw, np.ones(3, bool), c_rows, Hm, Hc, bp, excluded, gid_rank, exclusive=False)
    assert out2[0] == [0] and out2[1] == [1]


def test_m_step_floor_dissolves():
    Hm = _H([(0, 0, 0.5)], 1, 1)
    Hc = _H([(0, 0, 1.0)], 1, 1)
    out, why = A.m_step(np.array([0]), np.array([0]), np.ones(1), np.ones(1, bool), np.array([0]), Hm, Hc,
                        np.array([100.0]), np.array([False]), np.arange(1))
    assert out == {} and why == {0: "below_floor"}
