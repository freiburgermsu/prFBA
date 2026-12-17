"""Independent recount of contig A1 under the identity floor and the gate-reverted exclusion (12-17).

The pipeline owner's format v2 (landing 2) carries two switches for contig A1, pending Andrew's answer:
A1_CONTIG_MIN_IDENTITY (default None) and A1_EXCLUDE_GATE_REVERTED (default False). Its source for gate-reverted
status is <run>/recruit/contig_assignments.tsv, rows with status GATE_REVERTED, matched on (contig, mag): the same
contig and the MAG it was placed on. This script recounts both from taxfold's own code (placed_on_mag and evidence
in placed_on_mag_evidence.py: the old production build's hard label, step 8's no_hit status, hits.npz source-1 rows
summed per fragment and MAG), so the two implementations can be checked against each other per sample.

Per sample: contigs placed on a MAG target; those with >= 500 alignment columns (the A1 bar); of those, identity
m/c >= 0.95; gate-reverted on the same MAG (all, and among the >= 0.95 ones); gate-reverted on any MAG (to locate
the design's figure of 125). Read-only on the runs. Writes production/a1_contig_recount.tsv and .json.

Result (2026-12-17, 5:49 AM CST, 27 samples): 49,592 placed contigs, 30,481 pass 500 columns, 734 of those reach
identity 0.95. 125 pass the bar and were gate-reverted from the same MAG (the design's 125; none was reverted from a
different MAG, and every gate-reverted placed contig passes the bar). 116 of the 125 also reach 0.95, so the floor
without the exclusion credits 116 contigs step 6's gate rejected (15.8% of the 734); floor plus exclusion credits
618 contigs, 1,488,938 bp. Per sample, the comparison script's own count (old_vs_new/compare_old_new.py,
a1_credited_contigs, new-build labels) gives the same numbers on R2_C_D2, R2_B_D2, R2_A_D1 and R1_B_H2O.

  python -m mag_pipeline.analysis.cpg_pool.a1_contig_recount [--samples S ...]
"""
import argparse
import glob
import json
import os

import pandas as pd

from mag_pipeline.analysis.cpg_pool.placed_on_mag_evidence import PROD, OUT, placed_on_mag, evidence

RUNS = os.path.expanduser("~/Documents/prFBA/mag_pipeline/runs/salterns_all")
COLS, FLOOR = 500, 0.95


def gate_reverted(s):
    t = pd.read_csv(f"{RUNS}/{s}.combined_031/recruit/contig_assignments.tsv", sep="\t",
                    usecols=["contig", "mag", "status"], dtype=str)
    t = t[t["status"] == "GATE_REVERTED"]
    return set(zip(t["contig"], t["mag"])), set(t["contig"])


def recount(s):
    j = evidence(s, placed_on_mag(s))
    j = j[j["kind"] == "contig"].copy()
    names = pd.read_parquet(f"/mnt/hot/prfba_taxfold_runs/_cpg_pool/{s}/shadow/clusters/fragment_clusters.parquet",
                            columns=["fragment"])["fragment"].to_numpy()
    j["contig"] = names[j["fid"].to_numpy()]
    c, m = j["c"].fillna(0).to_numpy(), j["m"].fillna(0).to_numpy()
    bar = c >= COLS
    floor = bar & (m >= FLOOR * c)
    same, anyc = gate_reverted(s)
    gr_same = pd.Series([(x, t) in same for x, t in zip(j["contig"], j["target"])], index=j.index).to_numpy()
    gr_any = j["contig"].isin(anyc).to_numpy()
    return dict(sample=s, placed=len(j), bar=int(bar.sum()), bar_floor=int(floor.sum()),
                bar_gate_reverted_same_mag=int((bar & gr_same).sum()),
                bar_floor_gate_reverted_same_mag=int((floor & gr_same).sum()),
                bar_gate_reverted_any_mag=int((bar & gr_any).sum()),
                placed_gate_reverted_same_mag=int(gr_same.sum()),
                credited_floor_excl=int((floor & ~gr_same).sum()),
                credited_floor_excl_bp=int(j.loc[floor & ~gr_same, "length"].sum()))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samples", nargs="*")
    a = ap.parse_args(argv)
    samples = a.samples or sorted(os.path.basename(os.path.dirname(p)) for p in glob.glob(f"{PROD}/*/hits.npz")
                                  if os.path.exists(f"{os.path.dirname(p)}/build/amend1_G1m_all/assignment.parquet"))
    rows = []
    for s in samples:
        r = recount(s)
        print(json.dumps(r), flush=True)
        rows.append(r)
    df = pd.DataFrame(rows)
    tot = {k: int(df[k].sum()) for k in df if k != "sample"}
    tot["samples"] = len(df)
    tag = "" if not a.samples else "_subset"
    df.to_csv(os.path.join(OUT, f"a1_contig_recount{tag}.tsv"), sep="\t", index=False)
    json.dump(dict(bar_cols=COLS, floor=FLOOR, totals=tot), open(os.path.join(OUT, f"a1_contig_recount{tag}.json"), "w"),
              indent=1)
    print(json.dumps(tot, indent=1))


if __name__ == "__main__":
    main()
