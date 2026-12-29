"""Per-sample totals of the refine-first merged runs against production, for all 39 salterns samples.

  ~/Documents/py_venv/bin/python mag_pipeline/analysis/refine_first_merge/per_sample_totals.py [--out DIR]

Rows: the 38 samples with a merged run (runs/salterns_rf/<S>.rf_merged, the gate sample included) and SF2_C_D1,
which gains no genome and keeps production's run (runs/salterns_all/<S>.combined_031) on both sides.
Columns, each for production (prod_) and the merged run (rf_):
  mags, mags_hq        kept MAGs and high-quality kept MAGs (pool/manifest.json _meta.summary pool_mags, pool_mags_hq)
  report_keep, report_hq  the same counts from PIPELINE_REPORT.md ("KEEP a -> b, HQ c -> d": b and d), as a cross-check
  greedy_genomes       greedy cover genomes (greedy/summary.json counts.genomes)
  pooled, pooled_hq    greedy genomes QC'd into the pool (pool _meta.summary pool_clusters, pool_clusters_hq)
  a1_contigs, a1_pairs no-hit contigs and read pairs credited to MAGs by the A1 rule (greedy counts.a1)
  ch_contigs           contigs sent to the clearinghouse search (clearinghouse/summary.json contigs.n)
  ch_contig_calls      of those, called at species, genus or family against the joint set (sets.clearinghouse)
  ch_reads_share_pct   share of the no-hit read pairs assigned by the joint read profile (reads.joint.share_pct)
Reads only.
"""
import argparse
import csv
import json
import re
from pathlib import Path

MAG = Path(__file__).resolve().parents[2]
RUNS = MAG / "runs"
QUEUE = RUNS / "salterns_rf" / "queue_2026-12-28" / "list.tsv"
NO_GAIN = ["SF2_C_D1"]


def load(p):
    with open(p) as f:
        return json.load(f)


def counts(run):
    run = Path(run)
    pm = load(run / "pool" / "manifest.json")["_meta"]["summary"]
    g = load(run / "greedy" / "summary.json")["counts"]
    ch = load(run / "clearinghouse" / "summary.json")
    calls = ch["contigs"]["sets"]["clearinghouse"]["calls"]
    m = re.search(r"KEEP (\d+) -> (\d+), HQ (\d+) -> (\d+)", (run / "PIPELINE_REPORT.md").read_text())
    return {
        "mags": pm["pool_mags"],
        "mags_hq": pm["pool_mags_hq"],
        "report_keep": int(m.group(2)) if m else None,
        "report_hq": int(m.group(4)) if m else None,
        "greedy_genomes": g["genomes"],
        "pooled": pm["pool_clusters"],
        "pooled_hq": pm["pool_clusters_hq"],
        "a1_contigs": g.get("a1", {}).get("contigs_credited"),
        "a1_pairs": g.get("a1", {}).get("read_pairs_credited"),
        "ch_contigs": ch["contigs"]["n"],
        "ch_contig_calls": sum(calls.get(k, 0) for k in ("species", "genus", "family")),
        "ch_reads_share_pct": ch["reads"]["joint"]["share_pct"],
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent / "per_sample_totals"))
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    samples = []
    with open(QUEUE) as f:
        for row in csv.reader(f, delimiter="\t"):
            if row and not row[0].startswith("#"):
                samples.append(row[0])
    rows = []
    for s in sorted(samples + NO_GAIN):
        prod = RUNS / "salterns_all" / f"{s}.combined_031"
        rf = RUNS / "salterns_rf" / f"{s}.rf_merged"
        r = {"sample": s, "rf_run": rf.name if s not in NO_GAIN else f"{prod.name} (no genome gained)"}
        p = counts(prod)
        m = p if s in NO_GAIN else counts(rf)
        for k, v in p.items():
            r[f"prod_{k}"] = v
        for k, v in m.items():
            r[f"rf_{k}"] = v
        rows.append(r)
    keys = list(rows[0])
    tot = {"sample": "TOTAL", "rf_run": f"{len(rows)} samples"}
    for k in keys[2:]:
        if k.endswith("share_pct"):
            tot[k] = ""
        else:
            tot[k] = sum(r[k] for r in rows if isinstance(r[k], int))
    with open(out / "per_sample_totals.tsv", "w") as f:
        w = csv.DictWriter(f, fieldnames=keys, delimiter="\t")
        w.writeheader()
        w.writerows(rows + [tot])
    (out / "per_sample_totals.json").write_text(json.dumps({"rows": rows, "total": tot}, indent=1))
    for k in ("mags", "mags_hq", "report_keep", "report_hq", "greedy_genomes", "pooled", "pooled_hq",
              "a1_contigs", "a1_pairs", "ch_contigs", "ch_contig_calls"):
        print(f"{k:16s} prod {tot['prod_' + k]:>10}  rf {tot['rf_' + k]:>10}")


if __name__ == "__main__":
    main()
