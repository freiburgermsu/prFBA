#!/usr/bin/env python
"""Sizing only (2026-12-11, after Amendment 4's verification; no model is built): what would a V4
arm under the MAG arm's species-level exclusion pick?

The main run's V4 arm drops the source, its taxon and every top-20 hit at V4 identity >= 0.987
(exclude_0.987). The MAG arm drops the source, its taxon and every reference at ANI >= 95 to the
draft. The two rules remove different genomes: for most organisms the MAG's 100% pick is a congener
that V4's identity rule removed (RESULTS_lowc.md, 'Exclusion asymmetry'). This script re-selects
the V4 arm with the MAG's rule instead: source, taxon, and the references the source's own 100%
draft hits at ANI >= 95 (mag_validation/lowc_sub1/excl_c100ani95.json), with no identity cutoff,
through the same exclude_self_record -> select_representatives path as plan.recompute_16s.

It also records which picks lie outside the MAG arm's 9,997-genome skani panel: the 16S arms search
a larger reference library, so for those picks the ANI to the source is unknown and the rule above
cannot drop a same-species genome there. A clean arm needs that ANI first.
Writes data/lowc/v4ani95_picks.json.
"""
import collections
import csv
import json
import os
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import plan as PL  # noqa: E402  (sets sys.path for mag_validation and the d100 scripts)

BASE = os.path.dirname(os.path.dirname(HERE))
MV = PL.MV


def main():
    import pfunc_estimator as P
    import score_genecap as SG
    import select_references as SR
    p = json.load(open(f"{BASE}/data/main/plan.json"))
    orgs = p["organisms"]
    c100x = {g: set(v) for g, v in json.load(open(f"{MV}/lowc_sub1/excl_c100ani95.json")).items()}
    panel = {os.path.basename(x.strip())[:-4] for x in open(f"{MV}/ref_files.txt") if x.strip()}
    hits = PL.stream_hits({f"{g}__V4" for g in orgs})
    cand = {str(h["genome_id"]) for v in hits.values() for h in v["top20"]}
    store = P.PGFamStore()
    store.ensure(cand)
    gc = {g: len(store.get(g) or ()) for g in cand}
    gc = {g: n for g, n in gc.items() if n}
    gcf = lambda g: gc.get(str(g))  # noqa: E731

    # the source's own 100% draft: skani ANI to every panel reference it hit
    want = {f"{g}_c100_x0": g for g in orgs}
    batch_of = {}
    for b in sorted(os.listdir(f"{MV}/batches")):
        for line in open(f"{MV}/batches/{b}"):
            batch_of[line.strip()] = b
    ani = collections.defaultdict(dict)
    for b in sorted({batch_of[g] for g in orgs}):
        with open(f"{MV}/hits/{b}.tsv") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                q = os.path.basename(row["Query_file"])[:-4]
                if q in want:
                    ani[want[q]][os.path.basename(row["Ref_file"])[:-4]] = float(row["ANI"])

    out, st = {}, collections.Counter()
    for g, o in orgs.items():
        tid = SG._src_taxon_id(g)
        hr = hits[f"{g}__V4"]
        r987, _ = SG.exclude_self_record(hr, g, tid, 0.987)
        s987 = SG.selected_rep_gids(SR.select_representatives(r987, gene_count_fn=gcf))
        st["check_exclude_0.987_equals_main"] += s987 == list(o["arms"]["s16_v4_excl"].get("reps") or [])
        rec, _ = SG.exclude_self_record(hr, g, tid, 2.0)   # tau > 1: no identity cutoff
        drop = c100x.get(g, set())
        top = [dict(h) for h in rec["top20"] if str(h["genome_id"]) not in drop]
        for i, h in enumerate(top, 1):
            h["rank"] = i
        rec = dict(rec, top20=top, best_identity=top[0]["identity"] if top else 0.0)
        sel = SR.select_representatives(rec, gene_count_fn=gcf)
        reps = SG.selected_rep_gids(sel)
        mag = list(o["arms"]["mag_c100_excl"].get("reps") or [])
        v4m = list(o["arms"]["s16_v4_excl"].get("reps") or [])
        out[g] = {"reps": reps, "tier": sel.get("tier"), "best_identity": rec["best_identity"],
                  "n_top20_after": len(top), "n_survivors_identity_ge_0.987":
                      sum(1 for h in top if (h.get("identity") or 0) >= 0.987),
                  "reps_outside_panel": [r for r in reps if r not in panel],
                  "rep_ani_to_source": {r: ani[g].get(r) for r in reps if r in panel},
                  "mag_c100": mag, "v4_main": v4m,
                  "same_as_mag": bool(reps) and reps == mag, "same_as_v4_main": reps == v4m}
        st["answers"] += bool(reps)
        st["same_as_mag"] += out[g]["same_as_mag"]
        st["same_as_v4_main"] += out[g]["same_as_v4_main"]
        st["new_model_needed"] += bool(reps) and reps != mag and reps != v4m
        st["any_survivor_identity_ge_0.987"] += out[g]["n_survivors_identity_ge_0.987"] > 0
        st["all_reps_in_panel"] += not out[g]["reps_outside_panel"]
    allr = {r for v in out.values() for r in v["reps"]}
    v4r = {r for v in out.values() for r in v["v4_main"]}
    anis = [a for v in out.values() for a in v["rep_ani_to_source"].values() if a is not None]
    summ = {"n_organisms": len(orgs), **st,
            "tiers": dict(collections.Counter(v["tier"] for v in out.values())),
            "n_reps": dict(sorted(collections.Counter(len(v["reps"]) for v in out.values()).items())),
            "distinct_reps": len(allr), "distinct_reps_outside_panel": len(allr - panel),
            "main_v4_distinct_reps": len(v4r), "main_v4_distinct_reps_outside_panel": len(v4r - panel),
            "panel_size": len(panel),
            "rep_ani_to_source_in_panel": {"n": len(anis), "median": statistics.median(anis),
                                           "max": max(anis)} if anis else {"n": 0}}
    json.dump({"summary": summ, "organisms": out},
              open(f"{BASE}/data/lowc/v4ani95_picks.json", "w"), indent=1)
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
