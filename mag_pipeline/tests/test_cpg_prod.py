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
