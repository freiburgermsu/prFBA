"""Write the step-6 read pool of S (recruit/read_assignments.parquet: every pair of the own library that is
unassembled or maps only outside final MAGs; read_ordinal = 0-based pair index in rollout reads/<S>/map_{1,2}.fq.gz)
as PILOT/reasm/pool_{1,2}.fq.gz, and the residual subset (status not RECRUITED, i.e. no step-6 credit) counts.
usage: reasm_extract.py S"""
import gzip, json, os, sys
import numpy as np
import pandas as pd
S = sys.argv[1]
P = f"/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/{S}/reasm"
os.makedirs(P, exist_ok=True)
RUN = os.path.expanduser(f"~/Documents/prFBA/mag_pipeline/runs/salterns_all/{S}.combined_031")
R = os.path.expanduser(f"~/Documents/salterns_rollout_local/rollout/reads/{S}")
t = pd.read_parquet(f"{RUN}/recruit/read_assignments.parquet", columns=["read_ordinal", "status"])
keep = np.zeros(int(t.read_ordinal.max()) + 2_000_000, dtype=bool)
keep[t.read_ordinal.to_numpy()] = True
n = bp = 0
for m in (1, 2):
    with gzip.open(f"{R}/map_{m}.fq.gz", "rt") as f, gzip.open(f"{P}/pool_{m}.fq.gz", "wt", compresslevel=1) as o:
        i = 0
        while True:
            rec = [f.readline() for _ in range(4)]
            if not rec[0]:
                break
            if keep[i]:
                o.writelines(rec)
                if m == 1:
                    n += 1
                bp += len(rec[1]) - 1
            i += 1
json.dump(dict(pairs=n, bases=bp, pool_rows=len(t), status=t.status.value_counts().to_dict()),
          open(f"{P}/pool.json", "w"), indent=1)
print(n, bp)
