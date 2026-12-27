#!/usr/bin/env python
"""The role-keyed exact selection of one deployment, with or without the species-count domain
filter, from the fv-domain worktree's own code (2026-12-24, PrGR staging comparison).

Without the filter it is the middle arm of selected_before_after.tsv (production = PGFam key, no
filter; this = role key, no filter; the staged build = role key + filter), which separates a
change made by the selection key from one made by the filter. With the filter it is an
independent recompute of the staged build's audit (the same code, a separate process and
store read), compared record by record by selected_before_after.py.

Read-only: the record store is opened strictly (a candidate genome without a record raises, so
the dry run + fetch must come first); nothing but --out is written.

    python role_select.py --hits H --dir RECORDS [--dir FETCHED] --index IDX --out OUT.json.gz \
        [--domain-filter species --domain-map MAP]
"""
import argparse
import gzip
import json
import os
import sys
import time

TREE = "/home/freiburger/Documents/prFBA-fvdom"
sys.path.insert(0, TREE)
os.chdir(TREE)
import build_synthetic_genomes as BSG            # noqa: E402
import build_synthetic_genomes_parallel as BSGP  # noqa: E402
import select_references as S                    # noqa: E402

for m in (BSG, BSGP, S):
    assert os.path.dirname(os.path.abspath(m.__file__)) == TREE, m.__file__


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hits", required=True)
    ap.add_argument("--dir", action="append", required=True)
    ap.add_argument("--index", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--domain-filter", choices=["none", "species"], default="none")
    ap.add_argument("--domain-map")
    a = ap.parse_args()
    t0 = time.time()
    hits = json.load(open(a.hits))
    hits = {k: v for k, v in hits.items() if not k.startswith("_")}
    report = None
    if a.domain_filter == "species":
        dom = S.DomainFilter(S.TaxdumpDomains(cache=a.domain_map, log=print), log=print)
        hits = dom.filter_hits(hits)
        report = dom.report()
    provider = BSG.selection_provider("role", function_dirs=a.dir, function_index=a.index)
    audit, summary = BSGP.exact_select(hits, None, gene_tiebreak=True, provider=provider)
    meta = {"gene_data": BSG.selection_gene_data("role"), "generated_from": os.path.abspath(a.hits),
            "summary": summary, "gene_provider": {**provider.report(), "dirs": provider.store.dirs,
                                                  "index": provider.store.index},
            "script": os.path.abspath(__file__), "tree": TREE}
    if report:
        meta["domain_filter"] = report
    with gzip.open(a.out, "wt") as f:
        json.dump({"_meta": meta, **audit}, f)
    print(f"[role_select] {len(audit)} records, abstain {summary['abstained']}, "
          f"filter {a.domain_filter}, {time.time() - t0:.0f} s -> {a.out}", flush=True)


if __name__ == "__main__":
    main()
