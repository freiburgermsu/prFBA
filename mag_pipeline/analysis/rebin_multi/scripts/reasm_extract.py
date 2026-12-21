"""Re-assembly input for one sample: the step-6 read pool (every pair of the own library that is unassembled or maps
only outside final MAGs; recruit/read_assignments.parquet, read_ordinal = 0-based pair index in rollout
reads/<S>/map_{1,2}.fq.gz), written as REASM/pool_{1,2}.fq.gz. Also writes the pool's step-8 fate per pair
(no_hit route or step-8 status; RECRUITED pairs = step-6 credit) from the snapshotted fragment_clusters.parquet,
so yield can be reported against the no-hit subset. Reads only the snapshots in REASM/inputs and the rollout reads.
usage: reasm_extract.py S"""
import gzip, json, os, sys
import numpy as np
import pandas as pd
S = sys.argv[1]
P = f"/mnt/hot/prfba_taxfold_runs/explore_ab/reasm/{S}"
R = os.path.expanduser(f"~/Documents/salterns_rollout_local/rollout/reads/{S}")
t = pd.read_parquet(f"{P}/inputs/read_assignments.parquet", columns=["read_ordinal", "status"])
fc = pd.read_parquet(f"{P}/inputs/fragment_clusters.parquet", columns=["fragment", "kind", "status", "nohit_route"])
fc = fc[fc.kind == "read_pair"]
fc = fc.assign(read_ordinal=fc.fragment.str.split("|").str[1].astype(np.int64))
fate = t.merge(fc[["read_ordinal", "status", "nohit_route"]].rename(columns={"status": "s8"}), on="read_ordinal", how="left")
fate["fate"] = np.where(fate.status == "RECRUITED", "S6_RECRUITED",
                np.where(fate.s8 == "no_hit", "S8_NOHIT_" + fate.nohit_route.fillna("NA").astype(str), "S8_" + fate.s8.fillna("NA").astype(str)))
assert fate.read_ordinal.is_unique
fate[["read_ordinal", "fate"]].to_parquet(f"{P}/pool_fate.parquet", index=False)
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
                rec[0] = f"@r{i}/{m}\n"          # read ordinal kept in the name, for later accounting
                rec[2] = "+\n"
                o.writelines(rec)
                if m == 1:
                    n += 1
                bp += len(rec[1]) - 1
            i += 1
        lib_pairs = i
json.dump(dict(sample=S, pool_pairs=n, pool_bases=bp, library_pairs=lib_pairs, pool_rows=len(t),
               step6_status=t.status.value_counts().to_dict(), fate=fate.fate.value_counts().to_dict()),
          open(f"{P}/pool.json", "w"), indent=1)
print(n, bp, lib_pairs)
