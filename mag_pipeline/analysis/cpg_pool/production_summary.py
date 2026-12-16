"""Production greedy-genome results across the finished chains (steps 7-9 on the salterns samples), for the decks and
the paper: one summary.json plus greedy_qc.tsv (every greedy genome's pool outcome and CheckM2/GUNC scores).

Reads, never writes, the chain outputs:
  /mnt/hot/prfba_taxfold_runs/_cpg_prod/<S>/  (chain.log, build/amend1_G1m_all/metrics.json, fold_genus.tsv)
  /mnt/hot/prfba_taxfold_runs/_cpg_pool/<S>/shadow/  (pool/cluster_qc.tsv, pool/manifest.json, clusters/summary.json,
                                                     clusters/greedy_map.tsv, clearinghouse/summary.json)
A chain counts once its chain.log ends in "chain done". The pilot R2A_B_H2O.v2 (2 M-pair subsample) is left out.

  python -m mag_pipeline.analysis.cpg_pool.production_summary [--out DIR]
"""
import argparse
import csv
import json
import os
import re
from collections import Counter

PROD = "/mnt/hot/prfba_taxfold_runs/_cpg_prod"
POOL = "/mnt/hot/prfba_taxfold_runs/_cpg_pool"
HERE = os.path.dirname(os.path.abspath(__file__))
KEEP = (50.0, 10.0)            # cluster_pool.py: completeness >= 50, contamination < 10, GUNC pass
HQ = (90.0, 5.0)


def done_samples():
    out = []
    for s in sorted(os.listdir(PROD)):
        log = os.path.join(PROD, s, "chain.log")
        if s.startswith("_") or not os.path.isfile(log):
            continue
        lines = open(log).read().strip().splitlines()
        if lines and lines[-1].endswith("chain done"):
            out.append(s)
    return out


def step_peaks(s):
    peaks = {}
    for line in open(os.path.join(PROD, s, "chain.log")):
        m = re.search(r"done (\w+) rc=0; peak ([\d.]+) GB, wall ([\d:.]+)", line)
        if m:
            peaks[m.group(1)] = {"peak_gb": float(m.group(2)), "wall": m.group(3)}
    return peaks


def fnum(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return None if v != v else v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "production"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    samples = done_samples()
    per, rows = {}, []
    for s in samples:
        b = os.path.join(PROD, s, "build", "amend1_G1m_all")
        sh = os.path.join(POOL, s, "shadow")
        m = json.load(open(os.path.join(b, "metrics.json")))
        fold = Counter(r["outcome"] for r in csv.DictReader(open(os.path.join(b, "fold_genus.tsv")), delimiter="\t"))
        man = json.load(open(os.path.join(sh, "pool", "manifest.json")))["_meta"]["summary"]
        cs = json.load(open(os.path.join(sh, "clusters", "summary.json")))["counts"]
        gm = {r["genome_key"]: r for r in csv.DictReader(open(os.path.join(sh, "clusters", "greedy_map.tsv")),
                                                          delimiter="\t")}
        ch = json.load(open(os.path.join(sh, "clearinghouse", "summary.json")))
        qc = list(csv.DictReader(open(os.path.join(sh, "pool", "cluster_qc.tsv")), delimiter="\t"))
        for r in qc:
            g = gm.get(r["genome_key"], {})
            rows.append({"sample": s, "genome_key": r["genome_key"], "tier": r["tier"], "n_contigs": int(r["n_contigs"]),
                         "contig_bp": int(r["contig_bp"]), "n_read_pairs": int(r["n_read_pairs"]),
                         "outcome": r["outcome"], "completeness": fnum(r["checkm2_completeness"]),
                         "contamination": fnum(r["checkm2_contamination"]), "gunc_pass": r["gunc_pass"],
                         "checkm2_model": r["checkm2_model"], "refs": r["built_refs"],
                         "fold_outcome": g.get("fold_outcome", "")})
        chc = ch["contigs"]
        cc = chc["sets"]["clearinghouse"]["calls"] if chc.get("sets") else {}
        rd = ch.get("reads") or {}
        per[s] = {
            "c0": m["c0"],
            "iterations": m["iterations"], "converged": m["converged"],
            # amendment 11: a tolerance or cycle stop leaves converged False by design; builds without --stop-tol
            # all ran with max_iter=HARD_MAX, so there converged False means the 30-round limit
            "stop_reason": m.get("stop_reason") or ("fixed_point" if m["converged"] else "limit"),
            "stop_tol": m.get("stop_tol"), "moved_share_last": m.get("moved_share_last"),
            "seeds_total": m["seeds_total"], "genomes": m["live_c"],
            "dissolved": m["dissolved"],
            "fold": {"genomes_folding": m["fold_genus"]["folding"], "by_rank": m["fold_genus"]["by_rank"],
                     "outcomes": dict(fold),
                     "free_read_pairs_on_folding": m["fold_genus"]["free_rp_on_folding"]},
            "fragments": {k: cs[k] for k in ("fragments", "contigs", "read_pairs", "status", "read_pairs_in_genomes",
                                             "contigs_in_genomes", "contig_bp_in_genomes", "assigned_to_mag_targets",
                                             "on_mag_targets_but_not_informative", "in_genomes_but_not_informative")},
            "pool": {"mags": man["mags"], "pool_mags": man["pool_mags"], "pool_mags_hq": man["pool_mags_hq"],
                     "greedy_genomes": man["clusters"], "outcomes": man["outcomes"],
                     "pooled_greedy": man["pool_clusters"], "pooled_greedy_hq": man["pool_clusters_hq"]},
            "clearinghouse": {"contigs": chc["n"], "contig_bp": chc["bp"], "contig_calls": cc,
                              "contigs_pending": chc.get("pending"),
                              "read_pairs": rd.get("n_pairs"), "read_species": rd.get("species_detected"),
                              "read_share_pct": rd.get("share_pct")},
            "steps": step_peaks(s),
        }
    # pooled totals
    tot = Counter()
    for s, p in per.items():
        for k, v in p["pool"]["outcomes"].items():
            tot[k] += v
    assessable = [r for r in rows if r["completeness"] is not None and r["contamination"] is not None]
    keep = [r for r in assessable if r["completeness"] >= KEEP[0] and r["contamination"] < KEEP[1]]
    keep_gunc = [r for r in keep if r["gunc_pass"] in ("1", "1.0", "True")]
    summary = {
        "_meta": {"script": "mag_pipeline/analysis/cpg_pool/production_summary.py", "samples": samples,
                  "n_samples": len(samples), "rule_keep": {"completeness_min": KEEP[0], "contamination_below": KEEP[1],
                                                           "gunc": "pass"},
                  "rule_hq": {"completeness_min": HQ[0], "contamination_below": HQ[1]}},
        "totals": {
            "greedy_genomes": len(rows),
            "outcomes": dict(tot),
            "assessable": len(assessable),
            "keep_scores": len(keep), "keep_scores_and_gunc": len(keep_gunc),
            "completeness_ge_50": sum(r["completeness"] >= KEEP[0] for r in assessable),
            "contamination_lt_10": sum(r["contamination"] < KEEP[1] for r in assessable),
            "median_completeness": sorted(r["completeness"] for r in assessable)[len(assessable) // 2],
            "read_pairs_in_genomes": sum(p["fragments"]["read_pairs_in_genomes"] for p in per.values()),
            "read_pairs_pooled_greedy": sum(r["n_read_pairs"] for r in rows if r["outcome"].startswith("POOLED")),
            "genomes_folding": sum(p["fold"]["genomes_folding"] for p in per.values()),
            "pool_mags": sum(p["pool"]["pool_mags"] for p in per.values()),
            "pool_mags_hq": sum(p["pool"]["pool_mags_hq"] for p in per.values()),
            "mags": sum(p["pool"]["mags"] for p in per.values()),
            "converged": sum(bool(p["converged"]) for p in per.values()),
            "stop_reasons": dict(Counter(p["stop_reason"] for p in per.values())),
        },
        "pooled_greedy": [r for r in rows if r["outcome"].startswith("POOLED")],
        "per_sample": per,
    }
    with open(os.path.join(a.out, "summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)
    with open(os.path.join(a.out, "greedy_qc.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(json.dumps(summary["totals"], indent=1))
    print("samples", len(samples), "->", a.out)


if __name__ == "__main__":
    main()
