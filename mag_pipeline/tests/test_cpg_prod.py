import numpy as np

from mag_pipeline import cpg_prod as P


def test_subsample_nested_and_sized():
    ords = np.arange(0, 400_000, 2)                     # read ordinals need not be contiguous
    small, big = P.subsample_mask(1000, ords, 0.1), P.subsample_mask(1000, ords, 0.4)
    assert len(small) == 1000 + len(ords)
    assert not (small & ~big).any()                     # nested
    assert abs(small.mean() - 0.1) < 0.01 and abs(big.mean() - 0.4) < 0.01
    assert P.subsample_mask(1000, ords, 1.0).all()


def test_selected_step1_refs():
    sel = {"m1": {"decisions": [{"genome_id": "b", "disposition": "selected"},
                                {"genome_id": "c", "disposition": "rejected"}]},
           "m2": {"decisions": [{"genome_id": "a", "disposition": "selected"},
                                {"genome_id": "b", "disposition": "selected"}]}}
    assert P.selected_step1_refs(sel) == ["a", "b"]


def test_flags_are_step8s():
    """The greedy stage's code move (2026-12-15): cpg_prod maps with cluster's step-8 flags, which equal the values it
    hard-coded before (-c -N 1000 -p 0.2, plus --secondary=yes --frag=no for reads, in that order)."""
    from mag_pipeline import cluster as K
    assert tuple(P.CONTIG_EXTRA) == ("-c", "-N", "1000", "-p", "0.2") == tuple(K.CONTIG_MM_EXTRA)
    assert tuple(P.READ_EXTRA) == (*P.CONTIG_EXTRA, "--secondary=yes", "--frag=no") == tuple(K.READ_MM_EXTRA)
    assert (P.N_CAP, P.STEP8_P) == ("1000", "0.2")


def _hits(rows):
    """rows: (fragment, gid index, matched bases, source)."""
    f, g, m, s = (np.array(x) for x in zip(*rows))
    return dict(f=f.astype(np.int64), g=g.astype(np.int64), m=m.astype(np.float32), c=m.astype(np.float32),
                s=s.astype(np.int8))


def test_c0_check():
    vocab = np.array(["r1", "r2", "x", "MAG"], dtype=object)
    rows = [(0, 0, 100, 0), (0, 0, 100, 1),          # agree
            (1, 1, 90, 0), (1, 1, 80, 1),            # disagree
            (2, 0, 50, 0),                           # step 8 only: not shared
            (3, 2, 70, 0), (3, 2, 60, 1)]            # not a step-1 reference
    c0 = P.c0_check(_hits(rows), vocab, len(vocab), ["r1", "r2"])
    assert c0 == dict(pairs_both=2, equal=1, share_equal=0.5, passed=False)
    c0 = P.c0_check(_hits(rows), vocab, len(vocab), ["r1"])
    assert c0 == dict(pairs_both=1, equal=1, share_equal=1.0, passed=True)
    assert P.c0_check(_hits(rows), vocab, len(vocab), ["r1", "r2"], min_share=0.5)["passed"]
    assert P.c0_check(_hits(rows), vocab, len(vocab), [])["passed"] is False      # no shared pair: not passed
