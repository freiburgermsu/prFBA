#!/usr/bin/env python
"""check_port_vs_official.py: GPU port vs the official tool on the keys the official run covers.
Usage: check_port_vs_official.py INPUTS GPU_DIR OFFICIAL_DIR METHOD PANEL THR"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench_common as BC  # noqa: E402
import score_all as S  # noqa: E402

inputs, gdir, odir, m, panel, thr = sys.argv[1:7]
thr = float(thr)
refs = BC.Refs(inputs)
N = S.Names()
leafname = np.array([[N.id(p[r]) for p in refs.leaf_path] for r in range(7)], np.int64)
k1, gi, gc = S.load_pred(os.path.join(gdir, f"{m}_{panel}_include.npz"), refs, N, leafname, None)
k2, oi, oc = S.load_pred(os.path.join(odir, f"{m}_official_{panel}_include.npz"), refs, N, leafname, None)
o = pd.Index(k2).get_indexer(k1)
oi, oc = oi[o], oc[o]
have = (oc > 0).all(1)  # keys whose official line is complete
print(f"{m} {panel}: {have.sum()} keys with official output")
gi, gc, oi, oc = gi[have], gc[have], oi[have], oc[have]
print(" same name per rank       ", (gi == oi).mean(0).round(4).tolist())
print(" mean |conf diff| per rank", np.abs(gc - oc).mean(0).round(4).tolist())
print(" share |conf diff|<=0.05  ", (np.abs(gc - oc) <= 0.0501).mean(0).round(4).tolist())
a1, a2 = S.apply_threshold(gi, gc, thr), S.apply_threshold(oi, oc, thr)
print(f" same call at {thr:g} per rank ", (a1 == a2).mean(0).round(4).tolist())
