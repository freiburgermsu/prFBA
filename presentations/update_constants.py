#!/usr/bin/env python
"""Snapshot of the result files behind the slides added on 2026-12-22 (make_deck.py, D["upd"]).

The results live in several places (this repository's git-ignored data, the taxfold and votemag
worktrees, ~/prfba_funcvote, the pipeline runs on /mnt/hot), so, as with consensus_constants.json,
the numbers the slides use are copied once into update_constants_2026-12-22.json beside the deck
script; every block names its source file. Re-run this script to refresh the snapshot:

    ~/Documents/py_venv/bin/python presentations/update_constants.py
"""
import collections
import csv
import glob
import json
import os
import statistics as st

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "update_constants_2026-12-22.json")
HOME = os.path.expanduser("~")
DOCS = os.path.join(HOME, "Documents")
COPIES = os.path.join(HERE, "inputs", "new_2026-12-22")    # the docs-update copies, if present
SR = os.path.join(DOCS, "prFBA", "region_validation", "shared_reference")
TF = os.path.join(DOCS, "prFBA-taxfold", "mag_pipeline", "analysis")
FV = os.path.join(HOME, "prfba_funcvote")
GF = os.path.join(DOCS, "prFBA", "gem_flux_validation")
SRC = {
    "blend_stage_o_summary.json": os.path.join(SR, "picrust2_matching_review", "blend_stage_o",
                                               "work", "summary.json"),
    "atp_headline_trial.json": os.path.join(GF, "atp_loops", "data", "headline_trial.json"),
    "atp_trial.json": os.path.join(GF, "atp_loops", "data", "trial.json"),
    "atp_panel_leaks.json": os.path.join(GF, "atp_loops", "data", "panel_leaks.json"),
    "atp_arms_summary.json": os.path.join(GF, "atp_loops", "data", "arms_summary.json"),
    "atp_replay.jsonl": os.path.join(GF, "atp_loops", "data", "replay.jsonl"),
    "pin_check_ll_truth40.json": os.path.join(GF, "data", "pin_check", "ll_truth40.json"),
    "venue_scores.json": os.path.join(FV, "venue_pilot", "out", "scores.json"),
    "venue_kmer_v1_posthoc.json": os.path.join(FV, "venue_pilot", "out", "kmer_v1_posthoc.json"),
    "venue_scores_local.json": os.path.join(FV, "venue_pilot", "local_rasttk",
                                            "scores_local.json"),
    "vault_scores.json": os.path.join(FV, "vault_sample", "vault_scores.json"),
    "borrow_part1.json": os.path.join(FV, "borrow", "out", "part1.json"),
    "borrow_part2.json": os.path.join(FV, "borrow", "out", "part2.json"),
    "fv_pilot_summary.json": os.path.join(FV, "fv_pilot", "summary.json"),
    "rebin_arms.tsv": os.path.join(TF, "rebin_multi", "results", "arms.tsv"),
    "rebin_gains_distinct.tsv": os.path.join(TF, "rebin_multi", "results", "gains_distinct.tsv"),
    "predas_summary.json": os.path.join(TF, "predas_rescue", "results", "summary.json"),
    "old_vs_new_all.tsv": os.path.join(TF, "cpg_pool", "old_vs_new", "old_vs_new_all.tsv"),
    "l3_summary.json": os.path.join(DOCS, "prFBA", "mag_pipeline", "analysis", "greedy_stage",
                                    "l3", "l3_summary.json"),
    "a1_pair_bar_result.json": os.path.join(DOCS, "prFBA", "mag_pipeline", "analysis",
                                            "a1_pair_bar", "result.json"),
    "e3_n1_summary.json": os.path.join(DOCS, "prFBA-votemag", "gem_flux_validation", "e3_n1",
                                       "summary.json"),
    "flux_gem_mag_summary.json": os.path.join(
        DOCS, "prFBA-votemag", "region_validation", "shared_reference",
        "picrust2_matching_review", "consensus", "work", "flux_gem_mag", "summary.json"),
    "classifier_panel_means_all.csv": os.path.join(DOCS, "prFBA", "classifier_benchmark",
                                                   "results", "tables", "panel_means_all.csv"),
    # the vote's two launch gates (2026-12-17, both pre-declared)
    "genecap_vote_gate.json": "/mnt/hot/prfba_taxfold_runs/vote_gates/genecap/"
                              "genecap_vote_gate.json",
    "C12_VOTE_RESULT.json": "/mnt/hot/prfba_taxfold_runs/vote_gates/c12/C12_VOTE_RESULT.json",
}
# the 39 pool/cluster_qc.tsv files of the pipeline runs, and each run's greedy summary
RUNS = "/mnt/hot/magp_runs"
CLASSIFIER_MD = os.path.join(DOCS, "prFBA", "classifier_benchmark", "results", "tables",
                             "report_tables.md")


def path(name):
    p = os.path.join(COPIES, name)
    return p if os.path.exists(p) else SRC[name]


def j(name):
    with open(path(name)) as fh:
        return json.load(fh)


def rows(name, delim="\t"):
    with open(path(name)) as fh:
        return list(csv.DictReader(fh, delimiter=delim))


def classifier():
    """Genus accuracy (known, novel) from the CSV; common support and the emptied shares from
    the report tables, which are their only record."""
    r = {(x["mode"], x["method"], x["rank"]): x for x in
         rows("classifier_panel_means_all.csv", ",")}
    names = {"PrGR": ("prFBA_consensus_exacttie", "prFBA consensus (exact-tie, shipped)"),
             "VSEARCH top hit": ("vsearch_tophit", "VSEARCH top hit"),
             "RDP 0.5": ("rdp@0.5", "RDP naive Bayes, conf 0.5"),
             "QIIME 2 region-trained": ("q2nb_region@0.7",
                                        "QIIME 2 sklearn NB, region-trained, conf 0.7"),
             "RDP 0.8": ("rdp@0.8", "RDP naive Bayes, conf 0.8"),
             "SINTAX 0.5": ("sintax@0.5", "SINTAX, cutoff 0.5"),
             "SINTAX 0.8": ("sintax@0.8", "SINTAX, cutoff 0.8"),
             "QIIME 2 default": ("q2nb@0.7", "QIIME 2 sklearn NB, conf 0.7")}
    md = open(CLASSIFIER_MD).read().split("### Common support:")[1].split("###")[0]
    common = {}
    for line in md.splitlines():
        c = [x.strip() for x in line.strip("|").split("|")]
        if len(c) == 5 and c[3] not in ("exclude_0.987 Genus", "–", "---"):
            common[c[0]] = float(c[3]) / 100
    out = {}
    for lab, (m, row) in names.items():
        inc, exc = r[("include", m, "Genus")], r[("exclude_0.987", m, "Genus")]
        out[lab] = {"known": float(inc["pop_acc_mean"]), "novel": float(exc["pop_acc_mean"]),
                    "novel_common": common[row], "novel_called": float(exc["acc_called_mean"]),
                    "species_overcall": float(r[("exclude_0.987", m, "Species")]["OC_rate_mean"])}
    return {"methods": out, "amplicons": {"original": 67991, "kmeans": 74704, "random": 75328},
            # report, "Records emptied at 0.987", original / kmeans / random
            "emptied": [0.082, 0.293, 0.406],
            "source": "classifier_benchmark/results/tables/panel_means_all.csv and "
                      "report_tables.md; reports/16S classifier benchmark vs prFBA.md"}


def venues():
    P, S = j("venue_scores_local.json")["pooled"], j("venue_scores.json")
    K = j("venue_kmer_v1_posthoc.json")
    R = {"SEED full pipeline": S["routes"]["B1"]["pooled"],
         "SEED proteins, real name": P["seedA3_realname_vs_bvbrc"],
         "Local, contigs": P["local_contigs_vs_bvbrc"],
         "Local, proteins": P["local_proteins_vs_bvbrc"],
         "SEED proteins, no name": P["seedA3_vs_bvbrc"],
         "SEED proteins, as piloted": S["routes"]["A1"]["pooled"]}
    return {"routes": {k: {q: v[q] for q in ("exact", "other_empty", "rxn", "rxn_metabolic",
                                             "n")} for k, v in R.items()},
            "self": S["noise"]["across_bvbrc_modal"]["exact"],
            "self_n": S["noise"]["across_bvbrc_modal"]["n"],
            "pgfam_B1": S["routes"]["B1"]["pgfam"], "pgfam_A2": S["routes"]["A2"]["pgfam"],
            "seconds_A1": K["A1"]["seconds_median"],
            "source": "funcvote_rast/VENUE_VALIDATION_RESULT.md and LOCAL_RASTTK_RESULT.md; "
                      "~/prfba_funcvote/venue_pilot"}


def rast_table():
    """An existing RAST annotation of GTDB proteins against BV-BRC's own, by exact sequence."""
    v = j("vault_scores.json")
    out = {}
    for k, lab, looked_up in (("pilot", "pilot", 40), ("borrow", "further", 1916)):
        x, a = v[k], v[k]["agreement"]
        out[lab] = {"genomes": looked_up, "genomes_scored": x["genomes"], "named": a["n"],
                    "coverage": x["named_in_vault"], "exact": a["exact"], "blank": a["other_empty"],
                    "rxn_metabolic": a["rxn_metabolic"],
                    "identical_when_named": x["given_a_name_identical"],
                    "hypothetical_named": x["bvbrc_hypothetical_named_by_vault"],
                    "genome_exact": x["per_genome"]["exact"]}
    return {**out,
            # VAULT_SAMPLE_RESULT.md, "Where the blanks come from" (diagnose.py; the counts were
            # derived again on 2026-12-22 with the same definitions): what each SEED route returns
            # for the pilot genes that are blank in the table
            "blanks": 2804,
            "routes": {"A1": {"exact": 0, "other": 0}, "A3": {"exact": 1419, "other": 191},
                       "A3n": {"exact": 2476, "other": 217}},
            "same_as_A1": [111260, 111265], "blank_share_top8": 1719 / 2804,
            "source": "funcvote_rast/VAULT_SAMPLE_NOTE.md and VAULT_SAMPLE_RESULT.md; "
                      "~/prfba_funcvote/vault_sample"}


def borrow():
    a, b = j("borrow_part1.json"), j("borrow_part2.json")
    m = b["sets_models"]["borrowed"]
    return {"gate": a["gate"], "arms": {k: {q: v[q] for q in ("agree", "lo", "hi", "borrowed",
                                                              "wrong", "den", "strict")}
                                        for k, v in a["arms"].items()},
            "draft_jac": m["draft_jac"]["median"], "rxn_lost": m["rxn_lost"]["median"],
            "biolog": m["biolog_agree"]["median"],
            # BORROW_RESULT.md, "How far borrowing reaches" and "every BV-BRC gene"
            "reach": {"mag_tried": 80, "mag_too_few_relatives": 38, "mag_too_few_pgfams": 12,
                      "iso_tried": 37, "iso_too_few_relatives": 7},
            "genes": 98935, "lost_rxn": [712, 23233], "models_ge99": [8, 30],
            "source": "funcvote_rast/BORROW_RESULT.md; ~/prfba_funcvote/borrow/out"}


def string_vote():
    f = j("fv_pilot_summary.json")
    keep = {"CV": "PGFam vote", "FV_K1": "Raw strings", "FV_K2a": "Normalised strings",
            "FV_K2b": "Split strings", "union": "Union", "FV_K1_F2": "Raw strings + unvoted"}
    return {"arms": {lab: {sp: f[f"{sp}|{k}"] for sp in ("ec", "rx")} for k, lab in keep.items()},
            # FV_PILOT_RESULT.md: the PGFam-based truth, and the counts
            "old_truth": {"FV_K1": 0.803, "CV": 0.799, "diff": [0.005, 0.002, 0.006]},
            "cells": 28616, "groups": 257,
            "source": "funcvote_rast/FV_PILOT_RESULT.md; ~/prfba_funcvote/fv_pilot/summary.json"}


def blend():
    b = j("blend_stage_o_summary.json")
    keep = {"main": "Q1_two_tier|role|mid", "ec": "Q1_two_tier|ec|mid",
            "whole": "Q1_two_tier|whole_role|mid", "tuned": "Q2_tuned|role|mid"}
    out = {arm: {k: {"diff": b[arm]["contrast_minus_vote"][q], "means": b[arm]["means"][q]}
                 for k, q in keep.items()} for arm in ("blend", "sizectl")}
    return {**out, "amplicons": b["blend"]["Q1_role_amplicons"],
            "add": b["blend"]["additions"], "add_ctl": b["sizectl"]["additions"],
            "n": b["n_pop"], "n_ctl": b["sizectl"]["n_paired"], "status": b["status"], "weights": b["weights"],
            "verdict": b["verdict_Q1_role_B"],
            "source": "picrust2_matching_review/BLEND_STAGE_O_RESULT.md, BLEND_STAGE_O_RULE.md "
                      "and blend_stage_o/work/summary.json"}


def votemag():
    g, e = j("flux_gem_mag_summary.json"), j("e3_n1_summary.json")
    return {"primary": g["primary"], "pgfam": g["secondary_pgfam_f1"],
            "e3n1": {k: {q: v[q] for q in ("n", "mean_diff", "mean_ci95", "median_diff", "q_bh",
                                           "decision")} for k, v in e["primary"].items()},
            # mag_pipeline/analysis/vote_scope/README.md (ani_knobs), 909 built MAGs
            "scope": [88, 909],
            "source": "prFBA-votemag gem_flux_validation/VOTE_MAG_ARMS_RESULT.md and "
                      "e3_n1/RESULT.md"}


def launch_gates():
    """The vote's launch gates: gene capture on the 10,000-genome panel, and C12."""
    g, c = j("genecap_vote_gate.json"), j("C12_VOTE_RESULT.json")
    keep = ("n_amplicons", "n_sources", "f1_union", "f1_vote", "delta_f1", "delta_f1_ci95",
            "recall_union", "recall_vote", "delta_recall", "delta_recall_ci95",
            "precision_union", "precision_vote", "delta_precision")
    reg = g["per_region"]
    return {"criterion": g["criterion"], "verdict": g["verdict"],
            **{k: {q: g["primary"][k][q] for q in keep} for k in ("overall", "n1", "n2+")},
            "population": {k: g["population_incl_abstained"][k]["mean"]
                           for k in ("f1_union", "f1_vote", "delta_f1")},
            "per_region": reg,
            "c12": {"verdict": c["verdict"], "models": c["criterion"]["leg_c_n_models"],
                    "gated": c["criterion"]["leg_c_total_gated"], "genomes": c["n_genomes"],
                    "vote_rows": c["criterion"]["leg_c_vote_rows"]},
            "source": "/mnt/hot/prfba_taxfold_runs/vote_gates (GENECAP_GATE_PREDECLARE.md, "
                      "C12_VOTE_PREDECLARE.md and their results; commit 7ed8d8d)"}


def atp():
    A, T, L = j("atp_arms_summary.json"), j("atp_trial.json"), j("atp_panel_leaks.json")
    H = j("atp_headline_trial.json")["out"]
    n = sum(1 for line in open(path("atp_replay.jsonl")) if line.strip())
    solver = [x["ruz_stored_vs_pfba"] for x in j("pin_check_ll_truth40.json")]
    changed = sum(1 for x in j("pin_check_ll_truth40.json") if x["n_changed"])
    return {"arms": {k: {q: v[q] for q in ("n", "leak", "grows", "usable", "ruz")}
                     for k, v in A.items()},
            "trial": T, "leaks": L, "headline": H, "replayed": n,
            "solver": {"n": len(solver), "mean": st.mean(solver), "median": st.median(solver),
                       "min": min(solver), "below_0.9": sum(v < 0.9 for v in solver),
                       "loopless_changed": changed},
            # the report's S4 table: the arms the summary file does not carry
            "report": {"fix1_fix2": [300, 300], "main_run_gated": [31, 200],
                       "templates_gated": {"gram-negative": [553, 4676],
                                           "gram-positive": [1031, 4032],
                                           "archaea": [256, 1288]}},
            "source": "reports/ATP from nothing in panel models.pdf; "
                      "gem_flux_validation/atp_loops/data; data/pin_check/ll_truth40.json"}


def greedy():
    q = os.path.join(COPIES, "greedy_qc_39.tsv")
    if os.path.exists(q):
        qc = rows("greedy_qc_39.tsv")
    else:
        qc = []
        for p in sorted(glob.glob(os.path.join(RUNS, "*", "pool", "cluster_qc.tsv"))):
            with open(p) as fh:
                qc += [{**x, "sample": p.split("/")[-3]} for x in csv.DictReader(fh, delimiter="\t")]
    num = lambda v: float(v) if v not in ("", "NA", "nan", "None") else None        # noqa: E731
    comp = [num(x["completeness"]) for x in qc]
    cont = [num(x["contamination"]) for x in qc]
    scored = [(a, b) for a, b in zip(comp, cont) if a is not None]
    hist = [0] * 10
    for a, _ in scored:
        hist[min(int(a // 10), 9)] += 1
    out = collections.Counter(x["outcome"] for x in qc)
    pairs = [int(float(x["n_read_pairs"] or 0)) for x in qc]
    C = collections.Counter()
    ns = 0
    for p in sorted(glob.glob(os.path.join(RUNS, "*", "greedy", "summary.json"))):
        c = json.load(open(p))["counts"]
        ns += 1
        r = c["nohit_route"]
        nohit = sum(v for k, v in r.items() if k.endswith("read_pair"))
        C["pairs"] += c["read_pairs"]
        C["contigs"] += c["contigs"]
        C["nohit"] += nohit
        C["credited"] += r.get("a1_credited:read_pair", 0)
        C["credited_contigs"] += r.get("a1_credited:contig", 0)
        C["in_genomes"] += c["read_pairs_in_genomes"]
        C["hit_on_mag"] += (c["assigned_to_mag_targets"] - c["contigs_to_mag_targets"]
                            - c["on_mag_targets_but_not_informative"].get("no_hit:read_pair", 0))
    if ns != 39 or len({x["sample"] for x in qc}) != 39:
        raise SystemExit(f"greedy: {ns} run summaries, not 39")
    C["searched_further"] = C["nohit"] - C["credited"]
    C["unassigned"] = C["pairs"] - C["nohit"] - C["in_genomes"] - C["hit_on_mag"]
    L = j("l3_summary.json")
    A = j("a1_pair_bar_result.json")
    ovn = rows("old_vs_new_all.tsv")
    return {"genomes": len(qc), "outcomes": dict(out), "scored": len(scored),
            "median_completeness": st.median([a for a, _ in scored]),
            "completeness_ge_50": sum(a >= 50 for a, _ in scored),
            "contamination_lt_10": sum(b < 10 for _, b in scored),
            "hist": hist, "pairs_in_genomes": sum(pairs),
            "large": sum(p > 1000 for p in pairs),
            "large_share": sum(p for p in pairs if p > 1000) / sum(pairs),
            "fates": dict(C), "l3": L["totals"], "l3_mag": {
                "median_pairs": L["per_mag"]["read_pairs_per_credited_mag"]["q50"],
                "top_share": L["per_mag"]["top_read_pair_share"],
                "top_mag": L["per_mag"]["top_read_pair_mag"]},
            "bar": {"chosen": A["argmax"], "earlier": A["taxfold_bar"],
                    "natural": A["sensitivity"]["natural"], "population": A["population"],
                    # a1_pair_bar/RESULT.md, "Argmax and taxfold's bar": the chosen bar's precision
                    # with foreign pairs at their natural count (TP 15,495, FP 238,990)
                    "natural_precision": 15495 / (15495 + 238990)},
            # cpg_pool/old_vs_new/RESULT.md (27 samples in both; 39 in the new stage)
            "old_new": {"n": 27, "same_build": 26, "rounds": [391, 189],
                        "genomes": [174040, 174137], "lost": 0, "added": 97, "pooled": [6, 6],
                        "parity": 27, "stopped_on_tolerance": 38, "rows": len(ovn)},
            # the same file, "Fold labels": every fold candidate fails QC or cannot be scored, so
            # each carries the label; a label moves nothing (mag_pipeline/greedy_fold.py)
            "fold_labels": {"labelled": 2925, "no_pooled_target": 614},
            "source": "mag_pipeline runs (pool/cluster_qc.tsv and greedy/summary.json of 39 "
                      "samples); greedy_stage/l3/l3_summary.json; a1_pair_bar/result.json; "
                      "cpg_pool/old_vs_new/RESULT.md"}


def rebin():
    R = [x for x in rows("rebin_arms.tsv") if x["reading"] == "amended"]
    arms = {}
    for x in R:
        arms.setdefault(f"{x['pool']}|{x['sel']}", {})[x["seed"]] = {
            "per_sample": float(x["mean_gains"]), "gains": int(x["gains"]),
            "lost": float(x["lost"]), "merged": float(x["merged"])}
    gd = [x for x in rows("rebin_gains_distinct.tsv")
          if x["pool"] == "Q" and x["sel"] == "GD"]
    five = {s: sum(int(x["distinct_species"]) for x in gd if x["seed"] == s) for s in "12"}
    judge = ("R1_A_D1", "SF2_A_H2O", "R2_restored_H2O")
    hq = {s: sum(int(x["hq"]) for x in gd if x["seed"] == s and x["sample"] in judge)
          for s in "12"}
    # gains whose species has no MAG at all in the sample; the rest are species whose only MAG
    # failed quality (RESULT.md, "New species" and its definition of a gain)
    new = {s: sum(int(x["new"]) for x in gd if x["seed"] == s and x["sample"] in judge)
           for s in "12"}
    return {"arms": arms, "five_samples": five, "hq_judging": hq, "new_judging": new,
            # RESULT.md: the medians of the 'GUNC, then DAS' gains on pool Q, today's bins over
            # five samples, and the re-assembly of R2_C_D2
            "median_contamination": 4.42, "median_completeness": 81,
            "today_five": {"gained": 9, "lost": 8, "merged": 1},
            "reassembly": {"contigs": 58737, "mbp": 95.9, "new_mbp": 12.0, "pairs_M": 12.2,
                           "map_back": 0.157, "new_organisms_max": 1},
            "clearinghouse": {"bvbrc": [5389, 7.3], "other": [19132, 32.6],
                              "other_independent": [7079, 12.9], "same_samples": [68271, 145.3],
                              "mags": {"abstained": 485, "independent": 150, "self": 258,
                                       "none": 77}},
            "source": "prFBA-taxfold mag_pipeline/analysis/rebin_multi/RESULT.md, PREDECLARE.md "
                      "and results/"}


def depth():
    """Self-exclusion abstentions by region: all, and those whose full record was emptied."""
    p = os.path.join(DOCS, "prFBA", "region_validation_d100", "picrust2_comparison", "data",
                     "prfba_selection.json")
    alt = os.path.join(HERE, "inputs", "prFBA", "region_validation_d100", "picrust2_comparison",
                       "data", "prfba_selection.json")
    sel = json.load(open(alt if os.path.exists(alt) else p))
    ab, em = collections.Counter(), collections.Counter()
    for a, v in sel.items():
        if a == "_meta":
            continue
        e = v["exclude_0.987"]
        if e["n_selected"] == 0:
            r = a.split("__")[-1]
            ab[r] += 1
            em[r] += e.get("best_identity") in (0.0, None)
    return {"abstained": dict(ab), "emptied": dict(em),
            # PANEL10K_DESIGN.md, "Outcome": still empty after 500 and 5,000 hits
            "still_empty": {"500": {"FullLength16S": 92, "V4": 380},
                            "5000": {"FullLength16S": 1, "V4": 32}},
            "source": "gem_flux_validation/PANEL10K_DESIGN.md (Outcome); "
                      "region_validation_d100/picrust2_comparison/data/prfba_selection.json"}


def held():
    return {**j("predas_summary.json"), "status": "CONFIRM: rerun in progress",
            "source": "predas_rescue/RESULT.md (under correction since 2026-12-22)"}


def main():
    D = {"_meta": {"written": "2026-12-22 (CST)", "script": "presentations/update_constants.py"},
         "classifier": classifier(), "venues": venues(), "rast_table": rast_table(), "borrow": borrow(),
         "string_vote": string_vote(), "blend": blend(), "votemag": votemag(), "atp": atp(),
         "launch": launch_gates(),
         "greedy": greedy(), "rebin": rebin(), "depth": depth(), "held_predas": held()}
    with open(OUT, "w") as fh:
        json.dump(D, fh, indent=1)
    print("[update_constants] ->", OUT)
    return D


if __name__ == "__main__":
    main()
