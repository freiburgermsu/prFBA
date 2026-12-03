#!/usr/bin/env python3
"""GPU pass 0 vs Bowtie2 on a salterns pilot sample: index the sample's assembly with gpusw.seedmap,
map the 1 M pilot pairs, and compare 'assembled' (a mate aligned over >= qcov of its length at
>= min identity) with the pilot's Bowtie2 end-to-end alignments (aln.tsv.gz).
usage: validate_gpu_pass0.py SAMPLE OUTDIR"""
import gzip, json, os, sys, time
import numpy as np
from gpusw import seedmap

S, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
asm = os.path.expanduser(f"~/Documents/salterns_rollout_local/rollout/{S}/asm/contigs.fa")
pil = f"/mnt/hot/kaiju/pilot/{S}"
idx_dir = f"{OUT}/idx"
t0 = time.time()
if not os.path.exists(f"{idx_dir}/index.json"):
    seedmap.build_index_from_fasta([asm], idx_dir, genome_of_path=lambda p: S, part_bp=400_000_000)
t_idx = time.time() - t0
idx = seedmap.SeedIndex(idx_dir, keep_on_gpu=True)
sch = dict(match=2, mismatch=-4, gap_open=-6, gap_extend=-2)
best_cov = {}           # pair -> best (columns/len) over mates and candidates, with identity
t1 = time.time(); t_map = 0; n = 0
for b in seedmap.iter_batches(f"{pil}/sub_1.fq.gz", f"{pil}/sub_2.fq.gz", batch=250_000):
    tm = time.time()
    res = seedmap.map_batch(idx, b["codes"], b["offs"], b["lens"], sch)
    t_map += time.time() - tm
    if res["read"].size:
        unit = res["read"] % b["n"]
        cov = res["columns"] / b["lens"][res["read"]]
        for u, c, i in zip(unit, cov, res["identity"]):
            key = b["ids"][u]
            if key not in best_cov or c > best_cov[key][0]:
                best_cov[key] = (float(c), float(i))
    n += b["n"]
t_all = time.time() - t1
bt_m, allq = set(), set()
for line in gzip.open(f"{pil}/aln.tsv.gz", "rt"):
    q, fl, _ = line.rstrip("\n").split("\t"); allq.add(q)
    if not int(fl) & 4: bt_m.add(q)
bt_un = allq - bt_m
rows = []
for qc in (0.5, 0.7, 0.8, 0.9):
    for mi in (0.0, 0.85, 0.9):
        m = {q for q, (c, i) in best_cov.items() if c >= qc and i >= mi}
        un = allq - m
        rows.append(dict(qcov=qc, min_id=mi, unassembled=round(len(un) / len(allq), 4),
                         jaccard=round(len(un & bt_un) / len(un | bt_un), 4)))
res = dict(sample=S, pairs=n, bowtie2_unassembled=round(len(bt_un) / len(allq), 4), index_seconds=round(t_idx, 1),
           seconds_total=round(t_all, 1), seconds_gpu_map=round(t_map, 1),
           pairs_per_second=round(n / t_all), rules=rows)
json.dump(res, open(f"{OUT}/validation.json", "w"), indent=1)
print(json.dumps({k: v for k, v in res.items() if k != "rules"}))
for r in rows: print(r)
