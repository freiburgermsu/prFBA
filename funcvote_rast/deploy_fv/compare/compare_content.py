#!/usr/bin/env python
"""Gene content of the staged function-string build against the production build of one
deployment (2026-12-24, PrGR). Numbers only, no verdict.

  before = the shipped depth-100 vote build (PGFam-keyed selection and vote, E3 on PGFams),
  after  = the staged build (role-keyed selection and vote, E3 on roles, species-count domain filter).

For every ASV built in both: feature count, the summed probability (the expected gene count), the
single functions (every feature text split with function_strings.roles, so the two keys are
compared on the same ground), the complete EC numbers, hypothetical features, and the Jaccard
overlap of the role and EC sets. Split by whether the selected genomes changed (from
selected_before_after.tsv), so the content key's own effect (same genomes) is seen apart from the
selection's. Also the genomes' taxonomy fields and the build/abstain counts.

    python compare_content.py --before DIR0 --after DIR1 --table T.tsv --out O.json [--workers 6]
"""
import argparse
import csv
import json
import os
import statistics
import sys
from concurrent.futures import ProcessPoolExecutor

TREE = "/home/freiburger/Documents/prFBA-fvdom"
sys.path.insert(0, TREE)
import function_strings as F  # noqa: E402


def jl(p):
    with open(p) as fh:
        return json.load(fh)


def summarise(path):
    g = jl(path)
    feats = g.get("features") or []
    fns = [(f.get("functions") or [f.get("function") or ""])[0] or "" for f in feats]
    ps = [f.get("probability") for f in feats if f.get("probability") is not None]
    return {"n_features": len(feats),
            "sum_p": round(sum(ps), 3),
            "roles": sorted({r.key for s in fns for r in F.roles(s)}),
            "ecs": sorted({e for s in fns for e in F.ecs(s)}),
            "n_hypothetical": sum(1 for s in fns if F.is_hypothetical(s, wide=True)),
            "taxonomy": bool(g.get("taxonomy")),
            "domain": g.get("domain")}


def pair(job):
    asv, d0, d1 = job
    return asv, summarise(os.path.join(d0, f"{asv}.json")), summarise(os.path.join(d1, f"{asv}.json"))


def jac(a, b):
    a, b = set(a), set(b)
    u = len(a | b)
    return len(a & b) / u if u else None


def q(xs):
    xs = sorted(x for x in xs if x is not None)
    if not xs:
        return None
    return {"n": len(xs), "mean": round(statistics.mean(xs), 4), "median": round(statistics.median(xs), 4),
            "p10": round(xs[int(0.1 * (len(xs) - 1))], 4), "p90": round(xs[int(0.9 * (len(xs) - 1))], 4)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--before", required=True)
    ap.add_argument("--after", required=True)
    ap.add_argument("--table", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args()
    m0 = jl(os.path.join(a.before, "synthetic_genome_manifest.json"))
    m1 = jl(os.path.join(a.after, "synthetic_genome_manifest.json"))
    meta0, meta1 = m0.pop("_meta"), m1.pop("_meta")
    rows = {r["asv"]: r for r in csv.DictReader(open(a.table), delimiter="\t")}
    b0 = {x for x, e in m0.items() if e.get("status") == "built"}
    b1 = {x for x, e in m1.items() if e.get("status") == "built"}
    both = sorted(b0 & b1)
    with ProcessPoolExecutor(a.workers) as ex:
        res = list(ex.map(pair, [(x, a.before, a.after) for x in both], chunksize=20))
    per, groups = {}, {"same_genomes": [], "changed_genomes": []}
    for asv, s0, s1 in res:
        same = rows[asv]["selected_before"] == rows[asv]["selected_after"]
        rec = {"rel_ab": float(rows[asv]["rel_ab"] or 0), "same_genomes": same,
               "change_kind": rows[asv]["change_kind"],
               "n_features": [s0["n_features"], s1["n_features"]],
               "sum_p": [s0["sum_p"], s1["sum_p"]],
               "n_roles": [len(s0["roles"]), len(s1["roles"])],
               "n_ecs": [len(s0["ecs"]), len(s1["ecs"])],
               "n_hypothetical": [s0["n_hypothetical"], s1["n_hypothetical"]],
               "jaccard_roles": jac(s0["roles"], s1["roles"]),
               "jaccard_ecs": jac(s0["ecs"], s1["ecs"]),
               "roles_only_before": len(set(s0["roles"]) - set(s1["roles"])),
               "roles_only_after": len(set(s1["roles"]) - set(s0["roles"])),
               "taxonomy": [s0["taxonomy"], s1["taxonomy"]]}
        per[asv] = rec
        groups["same_genomes" if same else "changed_genomes"].append(asv)

    def block(asvs):
        R = [per[x] for x in asvs]
        tot_ab = sum(r["rel_ab"] for r in R) or 1.0
        wj = sum(r["rel_ab"] * (r["jaccard_roles"] or 0) for r in R) / tot_ab
        we = sum(r["rel_ab"] * (r["jaccard_ecs"] or 0) for r in R) / tot_ab
        return {"n_asvs": len(R),
                "n_features_before": q([r["n_features"][0] for r in R]),
                "n_features_after": q([r["n_features"][1] for r in R]),
                "sum_p_before": q([r["sum_p"][0] for r in R]),
                "sum_p_after": q([r["sum_p"][1] for r in R]),
                "n_roles_before": q([r["n_roles"][0] for r in R]),
                "n_roles_after": q([r["n_roles"][1] for r in R]),
                "n_ecs_before": q([r["n_ecs"][0] for r in R]),
                "n_ecs_after": q([r["n_ecs"][1] for r in R]),
                "hypothetical_share_before": q([r["n_hypothetical"][0] / max(r["n_features"][0], 1) for r in R]),
                "hypothetical_share_after": q([r["n_hypothetical"][1] / max(r["n_features"][1], 1) for r in R]),
                "jaccard_roles": q([r["jaccard_roles"] for r in R]),
                "jaccard_ecs": q([r["jaccard_ecs"] for r in R]),
                "jaccard_roles_abundance_weighted": round(wj, 4),
                "jaccard_ecs_abundance_weighted": round(we, 4),
                "roles_only_before": q([r["roles_only_before"] for r in R]),
                "roles_only_after": q([r["roles_only_after"] for r in R]),
                "taxonomy_missing_before": sum(1 for r in R if not r["taxonomy"][0]),
                "taxonomy_missing_after": sum(1 for r in R if not r["taxonomy"][1])}

    out = {"before": os.path.abspath(a.before), "after": os.path.abspath(a.after),
           "content_before": meta0.get("content"), "content_after": meta1.get("content"),
           "gene_data_before": meta0.get("gene_data"), "gene_data_after": meta1.get("gene_data"),
           "built_before": len(b0), "built_after": len(b1), "built_both": len(both),
           "built_only_before": sorted(b0 - b1), "built_only_after": sorted(b1 - b0),
           "all": block(both), "same_genomes": block(groups["same_genomes"]),
           "changed_genomes": block(groups["changed_genomes"]),
           "lowest_role_overlap": sorted(([x, round(per[x]["jaccard_roles"], 3), per[x]["change_kind"],
                                           per[x]["rel_ab"]] for x in both
                                          if per[x]["jaccard_roles"] is not None),
                                         key=lambda t: t[1])[:15]}
    json.dump({**out, "per_asv": per}, open(a.out, "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
