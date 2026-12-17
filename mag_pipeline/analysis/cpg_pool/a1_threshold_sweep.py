"""A1 credit at identity thresholds from 0.80 up (Andrew, 2026-12-17 ~7:50 AM CST).

Question: the pros and cons, with numbers, of the proposed A1 bars (read pairs: >= 80% of the pair aligned to the placed
MAG at identity m/c >= 0.96; contigs: >= 500 columns, identity floor 0.95 proposed) against a lower identity such as 0.80,
step 8's own abstention floor (fragsearch.py: t_family 0.80; below it a fragment abstains; tiers species 0.95, genus
0.85, family 0.80).

Population: step-8 no-hit fragments that the old production greedy build placed on a MAG target (placed_on_mag in
placed_on_mag_evidence.py; same 27 samples and evidence: hits.npz source-1 rows to the placed MAG, m and c summed over
mates). Per threshold: credited fragments and bp, distinct (sample, MAG) pairs and MAGs credited, and how concentrated
the credit is (share of the top 1 and top 3 (sample, MAG) pairs). Also the identity histograms (0.01 bins) of the pairs
with coverage >= 0.8 and of the contigs with >= 500 columns. Read-only on the runs; writes production/a1_threshold_sweep.*.

  python -m mag_pipeline.analysis.cpg_pool.a1_threshold_sweep [--samples S ...]
"""
import argparse
import glob
import json
import os

import numpy as np
import pandas as pd

from mag_pipeline.analysis.cpg_pool.placed_on_mag_evidence import PROD, OUT, placed_on_mag, evidence

IDS = [None, 0.80, 0.85, 0.90, 0.93, 0.95, 0.96, 0.97, 0.98, 0.99]
BINS = np.round(np.arange(0.70, 1.0001, 0.01), 2)


def frame(s):
    j = evidence(s, placed_on_mag(s))
    j = j[["kind", "target", "length", "m", "c"]].copy()
    j["m"], j["c"] = j["m"].fillna(0).astype(float), j["c"].fillna(0).astype(float)
    j["idn"] = np.where(j["c"] > 0, j["m"] / j["c"].where(j["c"] > 0, 1), 0.0)
    j["sample"] = s
    pair = j["kind"] == "read_pair"
    j["base"] = np.where(pair, j["c"] >= 0.8 * j["length"], j["c"] >= 500)   # the coverage / column part of each bar
    return j


def sweep(j):
    out = {}
    for kind in ("read_pair", "contig"):
        k = j[(j["kind"] == kind)]
        n_all = len(k)
        rows = []
        for t in IDS:
            sel = k[k["base"] & ((k["idn"] >= t - 1e-12) if t is not None else True)]
            per = sel.groupby(["sample", "target"]).size().sort_values(ascending=False)
            n = len(sel)
            rows.append(dict(identity=t, credited=n, share_of_placed=round(n / n_all, 6) if n_all else None,
                             bp=int(sel["length"].sum()), sample_mag_pairs=int(len(per)),
                             mags=int(sel["target"].nunique()),
                             top1_share=round(per.iloc[0] / n, 4) if n else None,
                             top1=(f"{per.index[0][0]}:{per.index[0][1]}" if n else None),
                             top3_share=round(per.iloc[:3].sum() / n, 4) if n else None,
                             top3=[f"{a}:{b}" for a, b in per.index[:3]] if n else []))
        base = k[k["base"]]
        h, _ = np.histogram(base["idn"].clip(0.70, 1.0), bins=np.append(BINS, 1.0001))
        out[kind] = dict(placed=n_all, passing_coverage_part=int(len(base)), sweep=rows,
                         hist_bins=[float(b) for b in BINS], hist=[int(x) for x in h],
                         below_070=int((base["idn"] < 0.70).sum()))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samples", nargs="*")
    a = ap.parse_args(argv)
    samples = a.samples or sorted(os.path.basename(os.path.dirname(p)) for p in glob.glob(f"{PROD}/*/hits.npz")
                                  if os.path.exists(f"{os.path.dirname(p)}/build/amend1_G1m_all/assignment.parquet"))
    parts = []
    per_sample = {}
    for s in samples:
        j = frame(s)
        parts.append(j)
        per_sample[s] = {kind: {str(t): int((j["base"] & (j["kind"] == kind) &
                                             ((j["idn"] >= t - 1e-12) if t is not None else True)).sum()) for t in IDS}
                         for kind in ("read_pair", "contig")}
        print(json.dumps({"sample": s, **per_sample[s]}), flush=True)
    j = pd.concat(parts, ignore_index=True)
    res = dict(samples=len(samples), bars=dict(read_pair="cov >= 0.8 and identity >= t", contig="cols >= 500 and identity >= t"),
               tiers=dict(species=0.95, genus=0.85, family=0.80, abstain_below=0.80), **sweep(j), per_sample=per_sample)
    tag = "" if not a.samples else "_subset"
    json.dump(res, open(os.path.join(OUT, f"a1_threshold_sweep{tag}.json"), "w"), indent=1)
    rows = [dict(kind=k, **r) for k in ("read_pair", "contig") for r in res[k]["sweep"]]
    pd.DataFrame(rows).drop(columns=["top3"]).to_csv(os.path.join(OUT, f"a1_threshold_sweep{tag}.tsv"), sep="\t", index=False)
    print(pd.DataFrame(rows).drop(columns=["top3"]).to_string(index=False))


if __name__ == "__main__":
    main()
