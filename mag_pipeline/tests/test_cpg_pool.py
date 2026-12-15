import numpy as np

from mag_pipeline import cpg_pool as P


def test_hard_labels_max_weight_and_build_order_ties():
    fid = [0, 0, 1, 1, 2, 3, 3]
    tgt = ["seed.b", "seed.a", "seed.x", "seed.y", "MAG1", "seed.c", "seed.d"]
    w = [0.3, 0.7, 0.5, 0.5, 1.0, 0.5, 0.5]
    lab, tied = P.hard_labels(fid, tgt, w)
    assert lab == {0: "seed.a", 1: "seed.x", 2: "MAG1", 3: "seed.c"}   # a tie goes to the first row in build order
    assert tied == {1, 3}


def test_live_genomes_only_alive_seeds_in_order():
    rows = [dict(genome="seed.2", cls="seed", alive="True", refs="g2;g3"),
            dict(genome="M", cls="mag", alive="True", refs="g9"),
            dict(genome="seed.1", cls="seed", alive="False", refs="g1"),
            dict(genome="seed.0", cls="seed", alive="True", refs="g0")]
    assert P.live_genomes(rows) == [("seed.2", ["g2", "g3"]), ("seed.0", ["g0"])]


def test_hard_labels_empty():
    lab, tied = P.hard_labels(np.zeros(0, np.int64), np.zeros(0, object), np.zeros(0))
    assert lab == {} and tied == set()
