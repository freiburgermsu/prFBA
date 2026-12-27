#!/usr/bin/env python
"""Acceptance of the species-count domain filter on the two depth-100 deployments, selection only.

For one deployment (codif | emilykin), with the code of the tree given by --tree (default the
fv-domain worktree), on the deployment's own depth-100 hit records:
  A0  the production selection without the filter: build_synthetic_genomes_parallel.exact_select
      with the PGFam provider over the deployment's tie-set cache and the P3 tie-break (what
      build_d100.py --tieset ran on 2026-11-13). Compared record by record with the shipped audit
      (synthetic_genomes_bvbrc_d100/asv_reference_selection_d100.json).
  A1  the same selection on the domain-filtered hit records (--filter; not with --a0-only).
The PGFam provider is OFFLINE here: a genome missing from the tie-set cache reads as an empty set
and is counted (prefetch_gene_families.fetch_pgfams is replaced by a function that raises), so
nothing is fetched and the tie-set cache is never written (its mtime is checked at the end).

Writes into --out only: a0_<dep>.json.gz (A0 records), a1_<dep>.json.gz (A1 audit with _meta),
accept_<dep>.json (the counts). Read-only on every project directory.
"""
import argparse
import gzip
import json
import os
import sys
import time

DOCS = os.path.expanduser("~/Documents")
DEPS = {
    "codif": os.path.join(DOCS, "codiffusion_bioreactor"),
    "emilykin": os.path.join(DOCS, "EmilyKin"),
}


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def dump_gz(obj, path):
    tmp = f"{path}.tmp.{os.getpid()}"
    with gzip.open(tmp, "wt") as fh:
        json.dump(obj, fh, sort_keys=True)
    os.replace(tmp, path)


def kingdom(midas):
    w = str(midas or "").split()
    return w[0] if w and w[0] in ("Bacteria", "Archaea") else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dep", choices=sorted(DEPS))
    ap.add_argument("--tree", default=os.path.join(DOCS, "prFBA-fvdom"))
    ap.add_argument("--out", default=os.path.expanduser("~/prfba_funcvote/deploy_fv/accept/out"))
    ap.add_argument("--domain-map", default=os.path.expanduser("~/prfba_funcvote/deploy_fv/domain_map.json"))
    ap.add_argument("--a0-only", action="store_true", help="only A0 (for the HEAD tree)")
    ap.add_argument("--tag", default="")
    a = ap.parse_args()
    sys.path.insert(0, a.tree)
    os.makedirs(a.out, exist_ok=True)
    import prefetch_gene_families as PGF
    import select_references as S
    import build_synthetic_genomes_parallel as BSGP
    assert os.path.dirname(os.path.abspath(S.__file__)) == os.path.abspath(a.tree), S.__file__

    asked = set()

    def no_fetch(gid, *args, **kw):
        asked.add(str(gid))
        raise RuntimeError("offline acceptance run: no BV-BRC fetch")
    PGF.fetch_pgfams = no_fetch

    root = DEPS[a.dep]
    hits_p = os.path.join(root, "bvbrc_alignment_hits_d100", "asv_top20_alignment_hits.json")
    tie_p = os.path.join(root, "bvbrc_alignment_hits_d100", "gene_families_tieset.json")
    prod_p = os.path.join(root, "synthetic_genomes_bvbrc_d100", "asv_reference_selection_d100.json")
    tie_mtime = os.stat(tie_p).st_mtime_ns
    log(f"[{a.dep}] tree {a.tree}; hits {hits_p}")
    hits = json.load(open(hits_p))
    res = {"dep": a.dep, "tree": a.tree, "hits": hits_p, "tieset": tie_p, "production": prod_p,
           "n_hits_records": len(hits)}

    a0, s0 = BSGP.exact_select(hits, tie_p, gene_tiebreak=True)
    res["a0_summary"] = s0
    res["a0_offline_misses"] = len(asked)
    dump_gz(a0, os.path.join(a.out, f"a0_{a.dep}{a.tag}.json.gz"))
    prod = json.load(open(prod_p))
    prod_meta = prod.pop("_meta", {})
    same = sum(1 for k in prod if json.dumps(prod[k], sort_keys=True) == json.dumps(a0.get(k), sort_keys=True))
    diff = [k for k in prod if json.dumps(prod[k], sort_keys=True) != json.dumps(a0.get(k), sort_keys=True)]
    res["a0_vs_production"] = {"n_production": len(prod), "n_a0": len(a0), "records_equal": same,
                               "records_different": len(diff), "examples": diff[:10],
                               "production_gene_data": prod_meta.get("gene_data")}
    if diff:
        k = diff[0]
        res["a0_vs_production"]["first_difference_keys"] = sorted(
            f for f in set(prod[k]) | set(a0.get(k) or {})
            if json.dumps(prod[k].get(f), sort_keys=True) != json.dumps((a0.get(k) or {}).get(f), sort_keys=True))
    log(f"[{a.dep}] A0 vs production: {same} of {len(prod)} records equal")
    if a.a0_only:
        assert os.stat(tie_p).st_mtime_ns == tie_mtime
        json.dump(res, open(os.path.join(a.out, f"accept_{a.dep}{a.tag}.json"), "w"), indent=1)
        return

    # ---- A1: the filter, then the same selection
    asked.clear()
    dom = S.DomainFilter(S.TaxdumpDomains(cache=a.domain_map, log=log), log=log)
    fh = dom.filter_hits(hits)
    dom.resolver.save()
    rep = dom.report()
    a1, s1 = BSGP.exact_select(fh, tie_p, gene_tiebreak=True)
    res["a1_summary"] = s1
    res["a1_offline_misses"] = len(asked)
    res["a1_offline_miss_examples"] = sorted(asked)[:20]
    res["filter_report"] = rep
    dump_gz({"_meta": {"domain_filter": rep, "summary": s1}, **a1},
            os.path.join(a.out, f"a1_{a.dep}{a.tag}.json.gz"))

    # ---- the prototype's numbers: built ASVs of the production audit losing selected genomes
    lose_any, lose_all, per = [], [], {}
    for k, r in prod.items():
        if not r.get("n_selected"):
            continue
        dropped = {str(h["genome_id"]) for h in fh[k]["domain_filter"]["dropped_hits"]}
        sel = [str(s["genome_id"]) for s in r["selected"]]
        lost = [g for g in sel if g in dropped]
        if lost:
            lose_any.append(k)
            if len(lost) == len(sel):
                lose_all.append(k)
            per[k] = {"selected_before": sel, "lost": lost,
                      "selected_after": [str(s["genome_id"]) for s in a1[k]["selected"]],
                      "best_identity_before": r.get("best_identity"),
                      "best_identity_after": a1[k].get("best_identity"),
                      "tier_after": a1[k].get("tier"), "flags_after": a1[k].get("flags"),
                      "midas": r.get("midas_taxonomy"),
                      "domain": fh[k]["domain_filter"]["domain"],
                      "species": [fh[k]["domain_filter"]["species_bacteria"],
                                  fh[k]["domain_filter"]["species_archaea"]]}
    newly_abst = [k for k in a0 if a0[k]["n_selected"] and not a1[k]["n_selected"]]
    newly_built = [k for k in a0 if not a0[k]["n_selected"] and a1[k]["n_selected"]]
    changed = [k for k in a0 if [s["genome_id"] for s in a0[k]["selected"]]
               != [s["genome_id"] for s in a1[k]["selected"]]]
    res["prototype_check"] = {
        "built_in_production": sum(1 for r in prod.values() if r.get("n_selected")),
        "lose_a_selected_genome": len(lose_any), "lose_all_selected": len(lose_all),
        "lose_all_and_abstain_after": [k for k in lose_all if not a1[k]["n_selected"]],
        "per_asv": per}
    res["a0_vs_a1"] = {"selection_changed": len(changed), "newly_abstain": newly_abst,
                       "newly_built": newly_built,
                       "newly_abstain_best_after": {k: a1[k]["best_identity"] for k in newly_abst},
                       "newly_abstain_flags": {k: a1[k]["flags"] for k in newly_abst}}
    # ---- the chosen domain against the MiDAS kingdom
    agree = dis = unl = und = 0
    disagree = []
    for k, r in fh.items():
        d = r["domain_filter"]
        kd = kingdom(r.get("midas_taxonomy"))
        if d["domain"] is None:
            und += 1
            continue
        if kd is None:
            unl += 1
        elif kd == d["domain"]:
            agree += 1
        else:
            dis += 1
            disagree.append({"asv": k, "midas": r.get("midas_taxonomy"), "domain": d["domain"],
                             "species": [d["species_bacteria"], d["species_archaea"]]})
    built_keys = [k for k, r in prod.items() if r.get("n_selected")]
    agree_b = sum(1 for k in built_keys if fh[k]["domain_filter"]["domain"]
                  and kingdom(fh[k].get("midas_taxonomy")) == fh[k]["domain_filter"]["domain"])
    lab_b = sum(1 for k in built_keys if fh[k]["domain_filter"]["domain"]
                and kingdom(fh[k].get("midas_taxonomy")))
    res["midas_kingdom"] = {"agree": agree, "disagree": dis, "unlabelled": unl,
                            "no_domain_decided": und, "disagreements": disagree,
                            "built_in_production_agree": agree_b, "built_in_production_labelled": lab_b}
    res["ties"] = [k for k, r in fh.items() if r["domain_filter"]["decision"] == "tie"]
    res["unresolved"] = [k for k, r in fh.items() if r["domain_filter"]["decision"] == "unresolved"]
    assert os.stat(tie_p).st_mtime_ns == tie_mtime, "the tie-set cache was written"
    json.dump(res, open(os.path.join(a.out, f"accept_{a.dep}{a.tag}.json"), "w"), indent=1)
    log(f"[{a.dep}] lose any {len(lose_any)}, lose all {len(lose_all)}, newly abstain "
        f"{len(newly_abst)}, changed {len(changed)}; MiDAS agree {agree} disagree {dis} "
        f"unlabelled {unl} undecided {und}")


if __name__ == "__main__":
    main()
