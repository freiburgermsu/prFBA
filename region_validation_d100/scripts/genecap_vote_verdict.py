#!/usr/bin/env python
"""Combine the vote gene-capture gate's passes into OUT/genecap_vote_gate.json (the verdict),
following the pre-declared fetch rule: the primary is the fetch-on pass when
fetch_decision.json says 'fetch' and the fetch ran, else the fetch-off pass. The other pass and
the donor subsample(s) are reported beside it."""
from __future__ import annotations

import json
import os
import sys
import time
from collections import OrderedDict

OUT = sys.argv[1] if len(sys.argv) > 1 else "/mnt/hot/prfba_taxfold_runs/vote_gates/genecap"


def load(name):
    p = os.path.join(OUT, name)
    return json.load(open(p)) if os.path.exists(p) else None


def brief(s):
    if s is None:
        return None
    r = OrderedDict()
    r["verdict"] = s["verdict"]
    r["validity"] = s["validity"]
    r["pass_by_stratum"] = s["pass_by_stratum"]
    for st, b in s["results"].items():
        r[st] = OrderedDict(
            n_amplicons=b["n_amplicons"], n_sources=b["n_sources"],
            f1_union=b["f1_union"]["mean"], f1_vote=b["f1_vote"]["mean"],
            delta_f1=b["delta_f1"]["mean"], delta_f1_ci95=b["delta_f1"]["ci95"],
            delta_f1_ci95_lower_unrounded=b.get("delta_f1_ci95_lower_unrounded"),
            recall_union=b["recall_union"]["mean"], recall_vote=b["recall_vote"]["mean"],
            delta_recall=b["delta_recall"]["mean"], delta_recall_ci95=b["delta_recall"]["ci95"],
            precision_union=b["precision_union"]["mean"], precision_vote=b["precision_vote"]["mean"],
            delta_precision=b["delta_precision_both_defined"]["mean"],
            delta_precision_ci95=b["delta_precision_both_defined"]["ci95"],
            mean_size_union=b["mean_size_union"], mean_size_vote=b["mean_size_vote"],
            status_counts=b["status_counts"], weight_lost=b["weight_lost"],
            ok_only_delta_f1=b["ok_only_delta_f1"],
            zero_excluded_weight_delta_f1=b["zero_excluded_weight_delta_f1"],
            delta_f1_sens_empty_voted_as_union=b["delta_f1_sens_empty_voted_as_union"])
    return r


def main():
    dec = load("fetch_decision.json")
    on, off = load("summary_fetchon.json"), load("summary_fetchoff.json")
    fetched = bool(dec and dec.get("decision") == "fetch" and dec.get("all"))
    primary_tag = "fetchon" if fetched else "fetchoff"
    prim = on if fetched else off
    if prim is None:
        raise SystemExit("primary pass %s missing" % primary_tag)
    out = OrderedDict()
    out["gate"] = "vote gene-capture gate (PGFam F1 vs the source genome, exclude_0.987, 10k panel)"
    out["predeclare"] = "/mnt/hot/prfba_taxfold_runs/vote_gates/GENECAP_GATE_PREDECLARE.md"
    out["criterion"] = prim["criterion"]
    out["primary_pass"] = primary_tag
    out["verdict"] = prim["verdict"]
    out["primary"] = brief(prim)
    out["abstention_parity"] = prim["abstention_parity"]
    out["neighbour_builder_agreement"] = prim["neighbour_builder_agreement"]
    out["errors"] = prim["errors"]["n"]
    out["status_counts"] = prim["status_counts"]
    out["population_incl_abstained"] = prim["population_incl_abstained"]
    out["per_region"] = prim["per_region"]
    out["reproduction_vs_gene_capture_cells"] = prim["_meta"]["reproduction_vs_gene_capture_cells"]
    out["provider_misses"] = prim["_meta"]["provider_misses"]
    out["fetch_decision"] = dec
    out["sensitivity_other_pass"] = brief(off if fetched else on)
    out["donor_subsample"] = {t: (lambda d: d and {"summary": d["summary"], "meta": d["_meta"]})(
        load("donor_subsample_%s.json" % t)) for t in ("fetchoff", "fetchon")}
    out["modules"] = prim["_meta"]["modules"]
    out["modules_other_pass"] = (off if fetched else on or {}).get("_meta", {}).get("modules") \
        if (off if fetched else on) else None
    out["code_version_check"] = load("code_version_check.json")
    out["deviations"] = load("deviations.json")
    out["written"] = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    with open(os.path.join(OUT, "genecap_vote_gate.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    meta = {"primary_pass": primary_tag, "run_meta_primary": prim["_meta"],
            "run_meta_other": (off if fetched else on or {}).get("_meta") if (off if fetched else on) else None}
    with open(os.path.join(OUT, "run_meta.json"), "w") as fh:
        json.dump(meta, fh, indent=1)
    link = os.path.join(OUT, "per_amplicon.csv.gz")
    if os.path.islink(link) or not os.path.exists(link):
        if os.path.islink(link):
            os.remove(link)
        os.symlink("per_amplicon_%s.csv.gz" % primary_tag, link)
    print(json.dumps({"verdict": out["verdict"], "primary": primary_tag,
                      "deltas": {st: (out["primary"][st]["delta_f1"], out["primary"][st]["delta_f1_ci95"])
                                 for st in ("overall", "n1", "n2+")}}, indent=1))


if __name__ == "__main__":
    main()
