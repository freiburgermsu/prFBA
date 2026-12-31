"""Q1 rebuild, PLAN.md "A second reading, reported only": class A again, with the 12-23 gap sweep's resolution
route (`analysis/map67_2026-12-30/gap_sweep_2026-12-23/classA.py`): an independent qualifying reference of a class-B
MAG counts as resolved when the clearinghouse RAST table (`per_genome.parquet`) matches it to a BV-BRC genome at the
medium level (exact accession, BioSample plus length, or identical sequence), that BV-BRC genome has the same length,
and BV-BRC's dump gives it PATRIC CDS. It decides no membership.

Control first: the same code on the 12-08 folder must give the gap sweep's 67 MAGs (52 KEEP, 23 HQ). Then the 553 of
the new folder, reading the full-search rows (clearinghouse_all) for the 99 residual queries only, as classify did.
Writes runs/novel_mag_db_adopted/evidence/class_a2/{class_a2.json,refs.tsv}."""
import collections
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", ".."))
from mag_pipeline import common as C, novel_db as N  # noqa: E402

NEW = os.path.join(os.path.dirname(N.OUT), "novel_mag_db_adopted")
EV = os.path.join(NEW, "evidence", "class_a2")
PER_GENOME = "/mnt/hot/prfba_funcvote/clearinghouse_rast/per_genome.parquet"
BVBRC = "/mnt/hot/prfba_funcvote/clearinghouse_rast/inputs/bvbrc_prok_genomes.tsv"
DBS = ("gtdb_r232", "novel_reps", "clearinghouse_keep")


def norm(x):
    x = str(x)
    for p in ("GB_", "RS_"):
        x = x[3:] if x.startswith(p) else x
    for e in (".fasta", ".fa", ".fna", ".gz"):
        x = x[:-len(e)] if x.endswith(e) else x
    return x


def indep_refs(out, extra=None):
    """Every independent qualifying reference (not self-derived, not excluded) of each class-B query."""
    prov = N.read_provenance(out)
    selfs, excl = N.self_refs(prov), N.excluded_refs(out)
    rows = []
    for r in C.read_tsv(os.path.join(out, "final", "classes.tsv")):
        if r["class"] != "B":
            continue
        for h in N.qualifying([h for h in N._hits(out, r["sha256"], DBS, extra) if h[1] not in excl]):
            if h[1] not in selfs:
                rows.append(dict(sample=r["sample"], mag=r["mag"], sha256=r["sha256"], keep=r["keep"], hq=r["hq"],
                                 db=h[0], ref=h[1], ani=h[2], af_mag=h[3], self_derived=prov[h[1]]["self_derived"]))
    return pd.DataFrame(rows), sum(1 for r in C.read_tsv(os.path.join(out, "final", "classes.tsv")))


P = pd.read_parquet(PER_GENOME, columns=["genome_id", "genome_size", "tier", "bvbrc_genome_id", "medium_i"])
P["k"] = P.genome_id.map(norm)
B = pd.read_csv(BVBRC, sep="\t", dtype=str)
idc = [c for c in B.columns if "genome_id" in c][0]
lc = [c for c in B.columns if "length" in c][0]
cc = [c for c in B.columns if "patric_cds" in c][0]
B = B.set_index(idc)


def reading(out, extra=None):
    R, n_all = indep_refs(out, extra)
    R["k"] = R.ref.map(norm)
    Q = P[P.k.isin(set(R.k)) & P.medium_i & (P.bvbrc_genome_id != "")].copy()
    Bq = B[B.index.isin(set(Q.bvbrc_genome_id))]
    Q["blen"] = Q.bvbrc_genome_id.map(lambda g: float(Bq.loc[g, lc]) if g in Bq.index else np.nan)
    Q["cds"] = Q.bvbrc_genome_id.map(lambda g: float(Bq.loc[g, cc]) if g in Bq.index and pd.notna(Bq.loc[g, cc]) else 0)
    ok = Q[(Q.blen == Q.genome_size) & (Q.cds > 0)]
    res_k = dict(zip(ok.k, ok.bvbrc_genome_id))
    tier_k = dict(zip(ok.k, ok.tier))
    R["bvbrc_genome_id"] = R.k.map(res_k)
    R["match_tier"] = R.k.map(tier_k)
    M = R[R.bvbrc_genome_id.notna()]
    u = M.drop_duplicates("mag")
    classes = pd.DataFrame(C.read_tsv(os.path.join(out, "final", "classes.tsv")))
    b = classes[classes["class"] == "B"]
    return R, dict(queries=n_all, class_b=len(b), class_b_keep=int((b.keep == "1").sum()), class_b_hq=int((b.hq == "1").sum()),
                   independent_refs=int(R.ref.nunique()), refs_resolved=int(M.ref.nunique()),
                   bvbrc_genomes=int(M.bvbrc_genome_id.nunique()),
                   match_tiers=dict(collections.Counter(M.drop_duplicates("ref").match_tier)),
                   mags_resolved=len(u), keep=int((u.keep == "1").sum()), hq=int((u.hq == "1").sum()))


os.makedirs(EV, exist_ok=True)
_, ctrl = reading(N.OUT)
ctrl["expected_12_23"] = dict(mags_resolved=67, keep=52, hq=23, independent_refs=163, refs_resolved=53, bvbrc_genomes=41)
ctrl["reproduced"] = all(ctrl[k] == v for k, v in ctrl["expected_12_23"].items())
extra = N.read_extra("clearinghouse_all=" + os.path.join(NEW, "clearinghouse_full", "clearinghouse_all_queries.txt"))
R, new = reading(NEW, extra)
R.drop(columns=["k"]).sort_values(["sample", "mag", "ani"], ascending=[True, True, False]).to_csv(
    os.path.join(EV, "refs.tsv"), sep="\t", index=False)
rec = dict(control_12_08=ctrl, adopted_553=new, rule="classA.py of 2026-12-23: medium_i match, same length, PATRIC CDS > 0",
           inputs=dict(per_genome=PER_GENOME, bvbrc=BVBRC), dbs=list(DBS), extra=dict(name=extra[0], queries=len(extra[1])),
           created=C.now_ct())
C.write_json(os.path.join(EV, "class_a2.json"), rec)
print(json.dumps(rec, indent=1))
