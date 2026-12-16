"""Alignment evidence of the step-8 no-hit fragments that the greedy build placed on MAG targets (point 5, A1).

Andrew 2026-12-16 (~12:45 PM CST) chose A1: such placements are credited to the MAG as a separate, flagged count when
the alignment to the placed MAG has at least 500 bp aligned; credited fragments leave the clearinghouse. 500 bp is a
contig bar: a read pair is ~300 bp, so this script measures what a read-pair bar would admit.

Per production sample (old taxfold chain outputs, read-only): the build's hard placement (assignment.parquet, the
fragment's highest-weight target), step 8's status and length (shadow clusters/fragment_clusters.parquet), and the
MAG-target alignment of that fragment to that MAG (hits.npz rows with source 1 and gid = the MAG name; m = matched
bases, c = alignment columns, mates summed). Writes placed_on_mag_evidence.tsv (per sample and kind) and .json.

  python -m mag_pipeline.analysis.cpg_pool.placed_on_mag_evidence [--samples S ...]
"""
import argparse
import glob
import json
import os

import numpy as np
import pandas as pd

PROD = "/mnt/hot/prfba_taxfold_runs/_cpg_prod"
POOL = "/mnt/hot/prfba_taxfold_runs/_cpg_pool"
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "production")
PAIR_BARS = [("cols>=100", lambda c, m, L: c >= 100), ("cols>=150", lambda c, m, L: c >= 150),
             ("cov>=0.5", lambda c, m, L: c >= 0.5 * L), ("cov>=0.8", lambda c, m, L: c >= 0.8 * L),
             ("cov>=0.5&id>=0.95", lambda c, m, L: (c >= 0.5 * L) & (m >= 0.95 * c)),
             ("cov>=0.8&id>=0.95", lambda c, m, L: (c >= 0.8 * L) & (m >= 0.95 * c)),
             ("cov>=0.8&id>=0.96", lambda c, m, L: (c >= 0.8 * L) & (m >= 0.96 * c)),
             ("cov>=0.8&id>=0.97", lambda c, m, L: (c >= 0.8 * L) & (m >= 0.97 * c))]
CONTIG_BARS = [("cols>=500", lambda c, m, L: c >= 500), ("cols==127", lambda c, m, L: c == 127)]


def placed_on_mag(s):
    b = f"{PROD}/{s}/build/amend1_G1m_all"
    gen = pd.read_csv(f"{b}/genomes.tsv", sep="\t", usecols=["genome", "cls"])
    mags = set(gen.loc[gen["cls"] == "mag", "genome"])
    a = pd.read_parquet(f"{b}/assignment.parquet")
    a = a.sort_values(["fid", "w"], ascending=[True, False]).drop_duplicates("fid")        # hard label
    a = a[a["target"].isin(mags)]
    fc = pd.read_parquet(f"{POOL}/{s}/shadow/clusters/fragment_clusters.parquet",
                         columns=["kind", "length", "status"])
    st = fc["status"].to_numpy()[a["fid"].to_numpy()]
    a = a[st == "no_hit"].copy()
    a["kind"] = fc["kind"].to_numpy()[a["fid"].to_numpy()]
    a["length"] = fc["length"].to_numpy()[a["fid"].to_numpy()].astype(float)
    return a


def evidence(s, a):
    """hits.npz fragment index: contigs first, then pairs (cpg_assign.build_hits); the parquet fid is the same."""
    z = np.load(f"{PROD}/{s}/hits.npz")
    vocab = {str(n): i for i, n in enumerate(z["vocab"])}
    src1 = z["s"] == 1
    f, g, m, c = z["f"][src1], z["g"][src1], z["m"][src1], z["c"][src1]
    key = pd.DataFrame({"fid": f, "gi": g, "m": m, "c": c}).groupby(["fid", "gi"], sort=False).sum()
    a = a.assign(gi=a["target"].map(vocab).astype("Int64"))
    j = a.merge(key, left_on=["fid", "gi"], right_index=True, how="left")
    return j


def summarise(s, j):
    rows = []
    for kind, bars in (("read_pair", PAIR_BARS), ("contig", CONTIG_BARS)):
        k = j[j["kind"] == kind]
        c, m, L = k["c"].fillna(0).to_numpy(), k["m"].fillna(0).to_numpy(), k["length"].to_numpy()
        r = dict(sample=s, kind=kind, n=len(k), no_alignment=int((c == 0).sum()))
        if len(k):
            cov = np.divide(c, L, out=np.zeros_like(c), where=L > 0)
            ident = np.divide(m, c, out=np.zeros_like(m), where=c > 0)
            r.update(cols_median=float(np.median(c)), cov_median=float(np.median(cov)),
                     id_median=float(np.median(ident[c > 0])) if (c > 0).any() else None,
                     length_median=float(np.median(L)))
            for name, fn in bars:
                r[name] = int(fn(c, m, L).sum())
        rows.append(r)
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samples", nargs="*")
    ap.add_argument("--out", default=os.path.join(OUT, "placed_on_mag_evidence.tsv"))
    a = ap.parse_args(argv)
    samples = a.samples or sorted(os.path.basename(os.path.dirname(p))
                                  for p in glob.glob(f"{POOL}/*/shadow") if os.path.exists(f"{p}/pool/cluster_qc.tsv"))
    samples = [s for s in samples if os.path.exists(f"{PROD}/{s}/chain.log")
               and "chain done" in open(f"{PROD}/{s}/chain.log").read()]
    rows = []
    for s in samples:
        rs = summarise(s, evidence(s, placed_on_mag(s)))
        rows += rs
        print(json.dumps(rs), flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(a.out, sep="\t", index=False)
    tot = {}
    for kind, bars in (("read_pair", PAIR_BARS), ("contig", CONTIG_BARS)):
        k = df[df["kind"] == kind]
        tot[kind] = dict(samples=len(k), n=int(k["n"].sum()), no_alignment=int(k["no_alignment"].sum()),
                         **{name: int(k[name].sum()) for name, _ in bars if name in k})
    json.dump(tot, open(a.out.replace(".tsv", ".json"), "w"), indent=1)
    print(json.dumps(tot, indent=1))


if __name__ == "__main__":
    main()
