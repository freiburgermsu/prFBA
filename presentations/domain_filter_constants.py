#!/usr/bin/env python
"""Snapshot of the species-count domain filter benchmark behind the full deck's s16o_domain_filter
slide and the brief decks' c_new row (make_deck.py D["dfv"]).

The benchmark ran outside this repository (~/prfba_funcvote/deploy_fv/validate/bench2, the
genus-held-out 16S benchmark, pre-declared in PREDECLARE.md, result in RESULT.md; the public copy
is funcvote_rast/deploy_fv/validate/bench2/ on branch fv-domain-scripts). This script copies the
numbers the slides use into domain_filter_constants.json beside the deck scripts. It reads the
scorer's own outputs (scores_d100.json, verdict_d100.json, verdict_d200.json) and, for the post-hoc
split of the gene-content change by what happened to each cell's domain, the per-cell table
cells_joined_d100.parquet. The split of the corrected bacterial cells by the removed genome also
reads the selections (sel/d100/f*.json.gz) and two post-hoc checks of the panel genomes
(verify/skeptic1/s7_tax_ec.json, EC-set nearest neighbours; verify/skeptic2/s5_clean.json,
archaeal-labelled genomes with a bacterial-like 16S). Only benchmark-panel aggregates are
written: nothing from the deployments, whose per-ASV data stay unpublished.

    ~/Documents/py_venv/bin/python presentations/domain_filter_constants.py
"""
import glob
import gzip
import json
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "domain_filter_constants.json")
BENCH = os.path.join(os.path.expanduser("~"), "prfba_funcvote", "deploy_fv", "validate", "bench2")
SOURCE = "funcvote_rast/deploy_fv/validate/bench2/RESULT.md"
ARMS = ("pgfam", "role")          # A: the package default (family vote); B: the deployed function-string vote


def j(*p):
    with open(os.path.join(BENCH, *p)) as fh:
        return json.load(fh)


def ci(block):
    return {"mean": block["mean"], "ci": list(block["ci95"]), "n": block["n"]}


def split_by_domain_fate(cells):
    """Post hoc (written 2026-12-28, after the verdict): the population change in EC F1 split by
    what the filter did to each cell's domain. A wrong-domain cell is an answered cell with at
    least one selected genome whose domain differs from the cell's truth domain (the scorer's
    wrong_rep flag)."""
    ww = cells.answered_w & cells.wrong_rep_w
    wf = cells.answered_f & cells.wrong_rep_f
    out = {}
    for dom in ("Bacteria", "Archaea"):
        m = cells.domain == dom
        fates = {"fixed_by_abstention": m & ww & ~cells.answered_f,
                 "fixed_answered_right": m & ww & cells.answered_f & ~cells.wrong_rep_f,
                 "still_wrong": m & ww & wf,
                 "newly_wrong": m & ~ww & wf,
                 "rest": m & ~ww & ~wf}
        out[dom] = {}
        for k, c in fates.items():
            e = {"cells": int(c.sum()),
                 "wrong_vote_weight": {"mean": float(cells.wrong_w_w[c].mean()) if c.any() else None,
                                       "median": float(cells.wrong_w_w[c].median()) if c.any() else None}}
            for a in ARMS:
                w, f = cells[f"f1_ecf_{a}_w"][c], cells[f"f1_ecf_{a}_f"][c]
                e[a] = {"without": float(w.mean()) if len(w) else None,
                        "with": float(f.mean()) if len(f) else None,
                        "sum_change": float((f - w).sum())}
            out[dom][k] = e
        sel = m & ww
        out[dom]["wrong_vote_weight_in_wrong_cells"] = {
            "mean": float(cells.wrong_w_w[sel].mean()) if sel.any() else None,
            "median": float(cells.wrong_w_w[sel].median()) if sel.any() else None}
    return out


def split_by_removed_genome(cells):
    """Post hoc (2026-12-28, after the verdict): the bacterial cells whose wrong-domain genome the
    filter removes, split by the removed archaeal-labelled genome. Its EC set lies nearest to an
    archaeal panel genome (the filter removes archaeal gene content) or to a bacterial one (the
    genome is likely a mislabelled bacterium, so the filter corrects only a label). The class comes
    from s7_tax_ec.json, which classifies the source genomes of the archaeal cells answered in the
    wrong domain with and without the filter; every removed genome must be among them."""
    sel = {}
    for f in sorted(glob.glob(os.path.join(BENCH, "sel", "d100", "f*.json.gz"))):
        fold = int(os.path.basename(f)[1:].split(".")[0])
        with gzip.open(f) as fh:
            for md5, v in json.load(fh)["queries"].items():
                sel[(fold, md5)] = v
    ec = j("verify", "skeptic1", "s7_tax_ec.json")["wb_ec_rows"]
    s5 = j("verify", "skeptic2", "s5_clean.json")
    flagged = set(s5["clean_flagged_list"])
    ec_cls = {g: ("archaeal_ec" if r["best_A"] > r["best_B"] else "bacterial_ec") for g, r in ec.items()}
    ww = cells.answered_w & cells.wrong_rep_w
    fixed = cells[(cells.domain == "Bacteria") & ww & ~(cells.answered_f & cells.wrong_rep_f)].copy()

    def removed(r):
        v = sel[(r.fold, r.md5)]
        return [g for g, d in zip(v["reps_before"], v["rep_domains_before"]) if d == "Archaea"]
    fixed["removed"] = fixed.apply(removed, axis=1)
    genomes = set(g for a in fixed.removed for g in a)
    if not genomes <= set(ec):
        raise SystemExit("a removed genome is not among the classified wrong-both source genomes")
    fixed["cls"] = fixed.removed.apply(lambda a: "+".join(sorted({ec_cls[g] for g in a})))
    if set(fixed.cls) - {"archaeal_ec", "bacterial_ec"}:
        raise SystemExit("a corrected cell removed genomes of both EC classes; the split needs a rule")
    out = {"cells": len(fixed), "distinct_removed_genomes": len(genomes),
           "removed_genomes_among_wrong_both_sources": len(genomes & set(ec)),
           "cells_removing_flagged_16s": int(fixed.removed.apply(lambda a: any(g in flagged for g in a)).sum())}
    for k in ("archaeal_ec", "bacterial_ec"):
        c = fixed[fixed.cls == k]
        a, b = c[c.answered_f], c[~c.answered_f]
        out[k] = {"cells": len(c), "answered": len(a), "abstained": len(b),
                  **{arm: {"answered_without": float(a[f"f1_ecf_{arm}_w"].mean()),
                           "answered_with": float(a[f"f1_ecf_{arm}_f"].mean()),
                           "abstained_without": float(b[f"f1_ecf_{arm}_w"].mean()) if len(b) else None}
                     for arm in ARMS}}
    # the archaeal cells wrong in both conditions: their source genomes (s5, s7)
    wb_flagged = s5["wrong_both_clean_flagged"]
    out["wrong_both_sources"] = {
        "genomes": len(ec), "flagged_16s": wb_flagged,
        "flagged_archaeal_ec": sum(1 for g in ec if g not in s5["wrong_both_not_clean_flagged"]
                                   and ec_cls[g] == "archaeal_ec"),
        "flagged_bacterial_ec": sum(1 for g in ec if g not in s5["wrong_both_not_clean_flagged"]
                                    and ec_cls[g] == "bacterial_ec"),
        "unflagged": len(s5["wrong_both_not_clean_flagged"]),
        "cells_from_flagged": s5["wrong_both_cells_from_clean_flagged"]}
    if out["wrong_both_sources"]["flagged_archaeal_ec"] + out["wrong_both_sources"]["flagged_bacterial_ec"] != wb_flagged:
        raise SystemExit("wrong-both source genome counts do not add up")
    return out


def main():
    S, V = j("out", "scores_d100.json"), j("out", "verdict_d100.json")
    V2 = j("out", "verdict_d200.json")
    cells = pd.read_parquet(os.path.join(BENCH, "out", "cells_joined_d100.parquet"))
    P, DC, MT = S["populations"], S["domain_correctness"], S["matched"]
    if len(cells) != S["n_cells"]:
        raise SystemExit("cells_joined_d100.parquet does not match scores_d100.json")
    D = {
        "source": SOURCE,
        "predeclared": "PREDECLARE.md, 2026-12-24 ~10:15 PM CST, amendments 1 (10:25 PM) and 2 "
                       "(12-25 ~9:20 AM)",
        "scored": "2026-12-25",
        "decided_deployments": "2026-12-28",
        "cells": S["n_cells"], "queries": S["n_md5"], "groups": S["n_groups"],
        "outcome": V["outcome"], "outcome_d200": V2["outcome"],
        "default_changes": V["default_changes"],
        "population": {d: {a: ci(P[d]["ecf"][a]["delta"]) for a in ARMS}
                       for d in ("all", "Bacteria", "Archaea")},
        "population_level": {a: {"without": P["all"]["ecf"][a]["without"]["mean"],
                                 "with": P["all"]["ecf"][a]["with"]["mean"]} for a in ARMS},
        "matched": {"cells": MT["n_both_answered"], "newly_abstained": MT["n_newly_abstained"],
                    "newly_answered": MT["n_newly_answered"],
                    **{a: ci(MT["both_answered_only"]["ecf"][a]["delta"]) for a in ARMS}},
        "domain": {d: {"cells": DC[d]["cells"],
                       "wrong": DC[d]["wrong_domain_answered_cells"],
                       "corrections": DC[d]["rank1"]["query_pairs"]["corrections"],
                       "harms": DC[d]["rank1"]["query_pairs"]["harms"]}
                   for d in ("Bacteria", "Archaea")},
        "wrong_all": DC["all"]["wrong_domain_answered_cells"],
        "posthoc_split": split_by_domain_fate(cells),
        "posthoc_removed_genome": split_by_removed_genome(cells),
        # RESULT.md, "Why Archaea lose" (post hoc, verified by two skeptics); not in the scorer's JSON
        "archaea_cause": {"fragile_genomes": 2, "mismatched_archaeal_genomes": 40,
                          "archaeal_genomes": 1113, "abstain_share_of_loss": 0.85},
    }
    for a in ARMS:          # the split must add up to the scorer's population change
        tot = sum(D["posthoc_split"][d][k][a]["sum_change"]
                  for d in ("Bacteria", "Archaea") for k in D["posthoc_split"][d]
                  if k != "wrong_vote_weight_in_wrong_cells")
        if abs(tot / S["n_cells"] - D["population"]["all"][a]["mean"]) > 1e-9:
            raise SystemExit(f"post-hoc split does not add up to the population change ({a})")
    with open(OUT, "w") as fh:
        json.dump(D, fh, indent=1)
    print("[domain_filter_constants] ->", OUT)


if __name__ == "__main__":
    main()
