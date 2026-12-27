"""skeptic2: benchmark unfiltered best-identity bands (stage-1 bi_before), per query and per archaeal cell."""
import gzip, json, os
import numpy as np, orjson, pandas as pd
B2 = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2")
S = {}
for f in range(5):
    S.update(orjson.loads(gzip.open(os.path.join(B2, "sel", "d100", f"f{f}.json.gz")).read())["queries"])
def bands(x):
    x = np.asarray([np.nan if v is None else v for v in x], float); nn = int(np.isnan(x).sum()); x = x[~np.isnan(x)]
    m = lambda a, b: float(((x >= a) & (x < b)).mean())
    return {"n": int(len(x)), "nan": nn, "median": float(np.median(x)), "ge_0.987": m(0.987, 9), "0.945_0.987": m(0.945, 0.987),
            "0.865_0.945": m(0.865, 0.945), "lt_0.865": m(-9, 0.865), "0.865_0.90": m(0.865, 0.90)}
c = pd.read_parquet(os.path.join(B2, "out", "cells_joined_d100.parquet"), columns=["md5", "domain"])
R = {"queries": bands([q["bi_before"] for q in S.values()]), "archaeal_cells": bands(c[c.domain == "Archaea"].md5.map(lambda m: S[m]["bi_before"]))}
json.dump(R, open(os.path.join(B2, "verify", "skeptic2", "b2_bands.json"), "w"), indent=1)
print(json.dumps(R, indent=1))
