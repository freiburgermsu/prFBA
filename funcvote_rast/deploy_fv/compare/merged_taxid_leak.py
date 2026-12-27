#!/usr/bin/env python
"""How much the species-count domain filter misses because PrGR's taxdump is read without
merged.dmp (2026-12-24). A hit whose taxid NCBI merged into another is 'unknown' to the filter:
counted on neither side, never dropped. This resolves those taxids through merged.dmp (read only
here, nowhere in the pipeline) and reports, per deployment:
  * kept hits / decisions[] entries / selected genomes of a filtered audit whose merged target is
    of the domain the filter dropped for that ASV (a leak the filter would have caught);
  * ASVs whose decision would change if merged taxids were counted (filtered <-> tie, winner flips,
    sole_domain -> filtered, ...).
Nothing in the pipeline changes; outputs go to --out.

    python merged_taxid_leak.py --dep codif --hits H --audit A.json[.gz] --out O.json
"""
import argparse
import gzip
import json
import os
import sys
from collections import Counter

TREE = "/home/freiburger/Documents/prFBA-fvdom"
sys.path.insert(0, TREE)
os.chdir(TREE)
import select_references as S  # noqa: E402

MERGED = "/home/freiburger/Documents/prFBA/merged.dmp"
DMAP = "/home/freiburger/prfba_funcvote/deploy_fv/domain_map.json"
TARGET_CACHE = "/home/freiburger/prfba_funcvote/deploy_fv/compare/out/merged_target_map.json"


def load(p):
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt") as f:
        return json.load(f)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dep", required=True)
    ap.add_argument("--hits", required=True)
    ap.add_argument("--audit", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    merged = {}
    for line in open(MERGED):
        p = [x.strip() for x in line.split("|")]
        merged[int(p[0])] = int(p[1])
    base = S.TaxdumpDomains(cache=DMAP, log=print)          # the pipeline's own resolution
    # targets resolved on the same dump, in a cache of their own (the build's map is not touched)
    tgt = S.TaxdumpDomains(cache=TARGET_CACHE if os.path.exists(TARGET_CACHE) else None, log=print)
    tgt.cache_path = TARGET_CACHE

    def dom_sp(t):
        """(domain, species) as the filter sees it, and as it would with merged.dmp."""
        d0 = base(t) if t is not None else (None, None)
        if d0[0] is not None or t is None or t not in merged:
            return d0, d0
        return d0, tgt(merged[t])

    hits = {k: v for k, v in load(a.hits).items() if not k.startswith("_")}
    audit = {k: v for k, v in load(a.audit).items() if not k.startswith("_")}
    flips, leaks = Counter(), Counter()
    examples = {"flip": [], "selected_leak": [], "decision_leak": []}
    n_unknown = n_unknown_merged = 0
    for q, rec in hits.items():
        h = rec.get("top20") or []
        sp0 = {"Bacteria": set(), "Archaea": set()}
        sp1 = {"Bacteria": set(), "Archaea": set()}
        for x in h:
            t = S.taxid_of_hit(x)
            d0, d1 = dom_sp(t)
            if d0[0] is None:
                n_unknown += 1
                n_unknown_merged += d1[0] is not None
            if d0[0] in sp0:
                sp0[d0[0]].add(d0[1])
            if d1[0] in sp1:
                sp1[d1[0]].add(d1[1])

        def decide(sp):
            b, r = len(sp["Bacteria"]), len(sp["Archaea"])
            if not h:
                return "no_hits", None
            if b == 0 and r == 0:
                return "unresolved", None
            if b == 0 or r == 0:
                return "sole_domain", "Bacteria" if b else "Archaea"
            if b == r:
                return "tie", None
            return "filtered", "Bacteria" if b > r else "Archaea"
        k0, k1 = decide(sp0), decide(sp1)
        if k0 != k1:
            key = f"{k0[0]}:{k0[1]} -> {k1[0]}:{k1[1]}"
            flips[key] += 1
            if len(examples["flip"]) < 10:
                examples["flip"].append({"asv": q, "change": key,
                                         "species_without": [len(sp0['Bacteria']), len(sp0['Archaea'])],
                                         "species_with": [len(sp1['Bacteria']), len(sp1['Archaea'])],
                                         "rel_ab": rec.get("rel_ab")})
        # leaks in the filtered audit: kept genomes whose merged target is not the winning domain
        ar = audit.get(q) or {}
        win = (ar.get("domain_filter") or {}).get("domain")
        if not win:
            continue
        for field in ("selected", "decisions"):
            for x in ar.get(field) or ():
                t = S.taxid_of_hit(x)
                d0, d1 = dom_sp(t)
                if d0[0] is None and d1[0] in ("Bacteria", "Archaea") and d1[0] != win:
                    leaks[field] += 1
                    ex = examples["selected_leak" if field == "selected" else "decision_leak"]
                    if len(ex) < 10:
                        ex.append({"asv": q, "genome_id": x.get("genome_id"), "taxid": t,
                                   "merged_into": merged.get(t), "its_domain": d1[0], "asv_domain": win,
                                   "organism": x.get("organism"), "identity": x.get("identity"),
                                   "rank": x.get("rank"), "rel_ab": ar.get("rel_ab")})
    tgt.save()
    out = {"dep": a.dep, "hits_unknown_taxid": n_unknown, "of_them_resolved_through_merged": n_unknown_merged,
           "decision_changes_if_merged_counted": dict(flips), "n_asvs_changed": sum(flips.values()),
           "kept_genomes_of_the_dropped_domain": dict(leaks), "examples": examples,
           "audit": os.path.abspath(a.audit), "merged_dmp": MERGED}
    json.dump(out, open(a.out, "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "examples"}, indent=1))
    print(json.dumps(examples, indent=1)[:4000])


if __name__ == "__main__":
    main()
