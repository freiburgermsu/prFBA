#!/usr/bin/env python
"""extract_prfba_hits.py: stream a panel's depth-100 prFBA hit records into a compact npz.

Used as the canary for the exclusion sets (every prFBA hit with identity >= tau must be
in the classifier's exclusion set) and to report how deep each record was.

Out: inputs/prfba_hits_<panel>.npz with
  keys      (n,)  amplicon keys, order of the hits JSON
  offsets   (n+1,) int64 into the flat arrays
  ref_idx   int32  index into ref_meta.tsv (-1 if the md5 is not in the reference)
  identity  float32, score float32, rank int16
"""
import json, os, sys
import ijson
import numpy as np

R = "/home/freiburger/Documents/prFBA"
OUT = os.path.join(R, "classifier_benchmark", "inputs")
PANELS = {
    "original": "region_validation_d100",
    "kmeans": "region_validation_kmeans_d100",
    "random": "region_validation_random_d100",
}


def main(panel):
    md5_idx = {}
    with open(os.path.join(OUT, "ref_meta.tsv")) as fh:
        next(fh)
        for line in fh:
            i, md5 = line.split("\t", 2)[:2]
            md5_idx[md5] = int(i)
    path = os.path.join(R, PANELS[panel], "data", "hits", "asv_top20_alignment_hits.json")
    keys, offs, ri, ident, score, rank = [], [0], [], [], [], []
    with open(path, "rb") as fh:
        for key, rec in ijson.kvitems(fh, "", use_float=True):
            for h in rec.get("top20") or []:
                ri.append(md5_idx.get(h.get("md5"), -1))
                ident.append(h.get("identity") or 0.0)
                score.append(h.get("align_score") or 0.0)
                rank.append(h.get("rank") or 0)
            keys.append(key)
            offs.append(len(ri))
    np.savez_compressed(os.path.join(OUT, f"prfba_hits_{panel}.npz"), keys=np.array(keys),
                        offsets=np.array(offs, dtype=np.int64), ref_idx=np.array(ri, dtype=np.int32),
                        identity=np.array(ident, dtype=np.float32), score=np.array(score, dtype=np.float32),
                        rank=np.array(rank, dtype=np.int16))
    print(panel, len(keys), len(ri), "missing md5:", int((np.array(ri) < 0).sum()), flush=True)


if __name__ == "__main__":
    for p in sys.argv[1:] or list(PANELS):
        main(p)
