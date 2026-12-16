"""References of the large greedy genomes (more than 1,000 read pairs) that have no gene DNA in the store.

Reads production/greedy_qc.tsv (production_summary.py), keeps genomes with n_read_pairs > 1000 (Andrew 2026-12-15,
confirmed 2026-12-16 to count read pairs), splits each genome's refs on ';' and lists every reference with no
<store>/<ref>.json.gz. The result is a snapshot of the store when it ran. Read-only.

  python -m mag_pipeline.analysis.cpg_pool.missing_gene_dna [--store /mnt/hot/mag_gene_seqs] [--out TSV]
"""
import argparse
import csv
import os
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
PROD = os.path.join(HERE, "production")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--qc", default=os.path.join(PROD, "greedy_qc.tsv"))
    ap.add_argument("--store", default="/mnt/hot/mag_gene_seqs")
    ap.add_argument("--min-read-pairs", type=int, default=1000, help="keep genomes with more than this many pairs")
    ap.add_argument("--out", default=os.path.join(PROD, "missing_gene_dna_gt1000.tsv"))
    a = ap.parse_args(argv)
    have = {f[:-len(".json.gz")] for f in os.listdir(a.store) if f.endswith(".json.gz")}
    missing = defaultdict(set)
    n_big = 0
    for r in csv.DictReader(open(a.qc), delimiter="\t"):
        if int(float(r["n_read_pairs"] or 0)) <= a.min_read_pairs:
            continue
        n_big += 1
        for ref in filter(None, (r["refs"] or "").split(";")):
            if ref not in have:
                missing[ref].add(r["genome_key"])
    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["ref", "n_genomes", "genome_keys"])
        for ref in sorted(missing):
            w.writerow([ref, len(missing[ref]), ";".join(sorted(missing[ref]))])
    print(f"{n_big:,} genomes over {a.min_read_pairs:,} read pairs; {len(missing)} references without gene DNA "
          f"in {a.store} -> {a.out}")


if __name__ == "__main__":
    main()
