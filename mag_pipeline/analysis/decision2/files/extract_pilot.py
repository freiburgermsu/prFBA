"""GPU-equivalence gate for decision 2: re-extract the pilot's step-6 unbinned pairs exactly as recruit_reads did
(recruit.extract_pairs with the run's saved pool mask) so poplar's GPU backend classifies the same pairs."""
import json, os, sys, hashlib
import numpy as np
sys.path.insert(0, "/home/freiburger/Documents/prFBA")
from mag_pipeline import recruit as R, common as C
run = "/home/freiburger/Documents/prFBA/mag_pipeline/runs/R2A_B_H2O.v2"
inp = C.read_json(f"{run}/run.json")["inputs"]
summ = C.read_json(f"{run}/recruit/summary.json")["reads"]
packed = np.load(f"{run}/recruit/reads/unbinned.mask.npy")
assert hashlib.sha256(packed.tobytes()).hexdigest() == summ["pool_mask_sha256"]
n = summ["pool"]["pairs"]
mask = np.unpackbits(packed)[:n].astype(bool)
out = "/mnt/warm/magp_gpu_gate/R2A_B_H2O"
w = R.extract_pairs(inp["reads1"], inp["reads2"], mask, f"{out}/unbinned_all_1.fq.gz", f"{out}/unbinned_all_2.fq.gz")
assert w == summ["pairs_written"], (w, summ["pairs_written"])
json.dump(dict(pairs=int(w), mask_sha256=summ["pool_mask_sha256"], reads1=inp["reads1"], reads2=inp["reads2"],
               created=C.now_ct()), open(f"{out}/extract.json", "w"), indent=1)
print("pairs", w)
