#!/usr/bin/env python
"""Build the PrGR and prFBA update deck from the repositories' own result files.

Every number on a slide is read from the JSON/CSV the pipeline produced --
``taxacc_region_summary.json``, ``gene_capture_by_region.json``,
``comparison_summary.json``, ``annotation_ceiling.json``,
``depth_probe_results.json``, the MAG arm's ``mag_summary_full.json`` /
``crossover.json`` / ``gtdb_summary_2000.json``, and the two-panel comparison's
``panel_comparison.json`` / ``mag_panel_comparison.json`` / ``space_deciles.json``
-- so the deck cannot drift from the data it reports.

The one exception is the block of constants below: a handful of MAG-arm figures
that the pipeline reports only in prose. Each names the file it came from.

    python presentations/make_deck.py --out presentations/prFBA_updates_2026-12.pptx

Record depth: the default is the depth-100 standard (``--depth 100 --rule union``). The
amplicon-arm summaries (taxacc/gene-capture, PICRUSt2 comparison, three-panel comparison,
MAG-vs-16S crossover, annotation dialect, alignment wall time) are read from the depth-100
rerun trees (region_validation_d100/RUNBOOK_d100.md), and the hand-entered self-recovery /
emptied constants from ``--constants`` (default presentations/deck_constants_d100.json).
``--depth 20`` points the same inputs at the earlier depth-20 trees, but the slide text now
describes the depth-100 result; the deck as cited at depth 20 is
presentations/prFBA_updates_2026-10.pptx at commit 007deec.

Names (Andrew, 2026-12-21): PrGR, probabilistic genome reconstruction, is everything that turns a
sequence into a probabilistic genome (alignment, selection, abstention, the vote, E3's
probabilities, the merge) and every comparison of gene or EC content; prFBA is only the weighted
flux simulation. File, code, repository and KBase object names keep their spelling.

Revision of 2026-12-22: eleven slides added (classifier benchmark, annotation outside BV-BRC, an
existing RAST annotation, gene borrowing, string-vote pilot, 10,000-genome flux panel, the gapfill screen's fault, the reaction
blend, the vote on MAGs and E3 at n = 1, fates of leftover fragments, second binning round); their
numbers come from a snapshot written by update_constants.py (UPD_JSON).
After a check of the draft the same day: seven section openers (SECTIONS), slides moved next to the
ones that need them, the launch-gate slide (s16b_vote_method) shows results only, and thresholds
are drawn as one labeled line (threshold_line).
s06e_msprob and s14b_rule are retired from the deck (kept for the record).

Revision of 2026-12-23, in step with the manuscript (prFBA_paper 19a38cb): the function-string
pilot gave way to the full comparison (s16l_string_vote, gene content, now in the vote's section;
s16n_string_models, models and flux), the fast SEED route joined s16j_venues, s18m_split_strings
(names that list several functions) and s18l_rescue (dropped bins, corrected; it was drafted and
held back before) are new, the clearinghouse counts are the corrected ones, and the flux panel is
described as being rebuilt (since 2026-12-31 the panel slide shows the rebuild's scores). The snapshot is update_constants_2026-12-23.json. The flux section's
opener names the two model faults, and s16n_string_models follows the slides on them, because its
models have both repaired.

Revision of 2026-12-28 to 30: s16o_domain_filter (domain_filter_constants.py); s18n_rf_merge, the checks behind adding the 265
refine-first genomes to production (rf_merge_constants.py); and s18o_two_machines, why two machines gave different numbers
(typed in from mag_pipeline/analysis/ff_parity and refine_first_merge/FF_*_RESULT.md).

Style (since 2026-10-27): short takeaway titles, phrases rather than sentences, one dominant
visual per slide, and the full explanation, caveats and sources in the speaker notes.
"""
import argparse
import json
import os

from pptx import Presentation
from pptx.chart.data import CategoryChartData
from pptx.dml.color import RGBColor
from pptx.enum.chart import XL_CHART_TYPE, XL_LEGEND_POSITION, XL_LABEL_POSITION
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.util import Inches, Pt, Emu

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
RV = os.path.join(REPO, "region_validation")
CMP = os.path.join(RV, "picrust2_comparison", "data")
MAG = os.path.join(REPO, "mag_validation")
TP = os.path.join(REPO, "two_panel")
SR = os.path.join(RV, "shared_reference")
GEM = os.environ.get("GEMFLUX_RUN") or os.path.join(REPO, "gem_flux_validation", "data", "main")

# --- record-depth switch (see module docstring; --depth 20 keeps every value below) ----
# Only the amplicon-arm inputs that depend on the record depth move; the MAG arm, the
# k-fold benchmark, the depth probe, the annotation ceiling / dialect and the two-panel
# files are depth-independent and keep their sources.
DEPTH = 20
AMP_RV = RV                                                    # "tax" / "cap"
CMP_SUMMARY = os.path.join(CMP, "comparison_summary.json")      # "cmp"
TP3_JSON = os.path.join(REPO, "three_panel", "three_panel_comparison.json")  # "tp3"
MAGX_JSON = os.path.join(MAG, "out", "crossover.json")         # "magx" (16S side depth-dependent)
DIALECT_JSON = os.path.join(CMP, "annotation_dialect.json")     # "dialect"
ALIGN_STAT = ("4.5 h", "to align all 60,461 unique benchmark amplicons against the full "
              "reference set")                                  # s04 stat (depth-20 run)
DEPTH_CONSTANTS = ("SELF_TOP20", "SELF_SAT", "SELF_CRED", "EMPTIED")

def configure_depth(depth, rule="union", constants=None):
    """Point the depth-dependent inputs at the depth-100 rerun trees (no-op at depth 20)."""
    global DEPTH, AMP_RV, CMP_SUMMARY, TP3_JSON, ALIGN_STAT, MAGX_JSON, DIALECT_JSON
    if depth == 20:
        return
    if depth != 100:
        raise SystemExit("--depth must be 20 or 100")
    DEPTH = depth
    sfx = "_d100" + ("_legacy" if rule == "legacy" else "")
    AMP_RV = os.path.join(REPO, "region_validation" + sfx)
    CMP_SUMMARY = os.path.join(REPO, "region_validation_d100", "picrust2_comparison", "data",
                               "comparison_summary.json")
    TP3_JSON = os.path.join(REPO, "three_panel", "three_panel_comparison%s.json" % sfx)
    MAGX_JSON = os.path.join(MAG, "out", "crossover%s.json" % sfx)
    DIALECT_JSON = os.path.join(REPO, "region_validation_d100", "picrust2_comparison", "data",
                                "annotation_dialect.json")
    ms_path = os.path.join(REPO, "region_validation_d100", "data", "hits", "raw",
                           "method_selection.json")
    if not os.path.exists(ms_path):
        raise SystemExit("--depth %d: no depth-%d alignment yet (%s)" % (depth, depth, ms_path))
    ms = json.load(open(ms_path))
    if ms["params"]["k2"] != depth:
        raise SystemExit("region_validation_d100 alignment has k2=%s, not %d"
                         % (ms["params"]["k2"], depth))
    ALIGN_STAT = ("%.1f h" % (ms["wall_seconds_total"] / 3600.0),
                  "to align all {:,} unique benchmark amplicons at depth {} against the full "
                  "reference set".format(ms["n_asvs"], depth))
    path = constants or os.path.join(REPO, "presentations", "deck_constants_d%d.json" % depth)
    vals = json.load(open(path))
    missing = [k for k in DEPTH_CONSTANTS
               if not isinstance(vals.get(k), dict)
               or any(vals[k].get(p) is None for p in ("original", "kmeans", "random"))]
    if missing:
        raise SystemExit("%s: fill in %s (each {original, kmeans, random}) before building the "
                         "depth-%d deck" % (path, ", ".join(missing), depth))
    for k in DEPTH_CONSTANTS:
        globals()[k] = {p: vals[k][p] for p in ("original", "kmeans", "random")}
    print("[make_deck] DEPTH=%d rule=%s: tax/cap <- %s, cmp <- %s, tp3 <- %s, constants <- %s"
          % (depth, rule, AMP_RV, CMP_SUMMARY, TP3_JSON, path))

# --- palette: teal/mint for the biology and for PrGR; amber for PICRUSt2 where the two
# methods are compared, elsewhere for a loss or non-answer, and for the NEW chip; the three
# panels keep the colors of their embedding figure (PANEL_COLORS) -----------------------
INK = RGBColor(0x10, 0x29, 0x2E)
DEEP = RGBColor(0x05, 0x34, 0x3D)
TEAL = RGBColor(0x02, 0x80, 0x90)
SEAFOAM = RGBColor(0x00, 0xA8, 0x96)
MINT = RGBColor(0x02, 0xC3, 0x9A)
AMBER = RGBColor(0xE8, 0x87, 0x1A)      # PICRUSt2 / loss / NEW chip
AMBER_TXT = RGBColor(0xC9, 0x6E, 0x0A)  # amber readable on the light tint
SEA_TXT = RGBColor(0x00, 0x7A, 0x6C)    # seafoam readable on the light tint
MUTED = RGBColor(0x5B, 0x71, 0x79)
LIGHT = RGBColor(0xEF, 0xF5, 0xF5)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
HEAD, BODY = "Cambria", "Calibri"

W, H = 13.333, 7.5
M = 0.6                      # left/right margin
TITLE_Y, TITLE_H = 0.42, 0.85
BODY_TOP = 1.5               # every content slide starts its body here


def incl_n_selected():
    """Mean n_selected over self-inclusion answers (include, ok) per depth-100 tree."""
    import csv
    out = {}
    for rule, t in (("union", "region_validation_d100"), ("legacy", "region_validation_d100_legacy")):
        with open(os.path.join(REPO, t, "data", "gene_capture_cells.csv")) as fh:
            v = [float(r["n_selected"]) for r in csv.DictReader(fh)
                 if r["self_mode"] == "include" and r["outcome"] == "ok"]
        out[rule] = sum(v) / len(v)
    return out


def gap_ci_d100(path=None, out="default"):
    """prFBA minus PICRUSt2 population EC F1 at depth 100 with a 95% bootstrap CI that
    resamples source genomes (GAP_CI_REPS replicates, seed GAP_CI_SEED): {rule: (gap, lo, hi)}.
    Population = every scoreable amplicon (truth_empty dropped), an abstention scoring 0.
    Also writes the result, with its seed, replicate count and the input's sha256, to `out`
    (presentations/gap_ci_d100.json, committed) so the CI the slides cite is on record;
    out=None writes nothing (used to re-run the same code on the pre-repair cells)."""
    import hashlib
    import numpy as np
    import pandas as pd
    out = GAP_CI_JSON if out == "default" else out
    path = path or os.path.join(REPO, "region_validation_d100", "picrust2_comparison", "data",
                                "comparison_cells.csv.gz")
    df = pd.read_csv(path, usecols=["amplicon", "method", "space", "outcome", "f1"])
    df = df[(df.space == "ec") & (df.outcome != "truth_empty")].copy()
    df["f1"] = df["f1"].where(df.outcome == "ok", 0.0).fillna(0.0)
    w = df.pivot_table(index="amplicon", columns="method", values="f1", aggfunc="first")
    res, rec = {}, {}
    for rule, key in (("union", "prfba_exclude"), ("legacy", "prfba_exclude_legacy")):
        sub = w[[key, "picrust2"]].dropna()
        d = (sub[key] - sub["picrust2"]).to_numpy()
        _, gi = np.unique([a.split("__")[0] for a in sub.index], return_inverse=True)
        tot, cnt = np.bincount(gi, weights=d), np.bincount(gi).astype(float)
        rng = np.random.default_rng(GAP_CI_SEED)
        reps = np.empty(GAP_CI_REPS)
        for b in range(GAP_CI_REPS):
            ix = rng.integers(0, len(tot), len(tot))
            reps[b] = tot[ix].sum() / cnt[ix].sum()
        lo, hi = np.percentile(reps, [2.5, 97.5])
        res[rule] = (float(d.mean()), float(lo), float(hi))
        rec[rule] = {"method": key, "gap": float(d.mean()), "ci95": [float(lo), float(hi)],
                     "share_replicates_le_0": float((reps <= 0).mean()),
                     "share_replicates_ge_0": float((reps >= 0).mean()),
                     "n_amplicons": int(len(d)), "n_source_genomes": int(len(tot))}
    if out:
        with open(path, "rb") as fh:
            sha = hashlib.sha256(fh.read()).hexdigest()
        doc = {"what": ("prFBA minus PICRUSt2 population EC F1, depth 100, as-shipped comparison "
                        "(self-excluded prFBA; truth_empty dropped; an abstention scores 0; all "
                        "regions pooled), with a 95% percentile bootstrap CI that resamples source "
                        "genomes (ratio estimator: per-genome sums of per-amplicon differences "
                        "over per-genome amplicon counts)"),
               "generator": "presentations/make_deck.py gap_ci_d100()",
               "input": os.path.relpath(path, REPO), "input_sha256": sha,
               "seed": GAP_CI_SEED, "replicates": GAP_CI_REPS, "rules": rec}
        with open(out, "w") as fh:
            json.dump(doc, fh, indent=1)
            fh.write("\n")
    return res


CONS_JSON = os.path.join(REPO, "presentations", "consensus_constants.json")
UPD_JSON = os.path.join(REPO, "presentations", "update_constants_2026-12-23.json")
# the species-count domain filter on the controlled benchmark (2026-12-25), written by
# domain_filter_constants.py
DFV_JSON = os.path.join(REPO, "presentations", "domain_filter_constants.json")
RFM_JSON = os.path.join(REPO, "presentations", "rf_merge_constants.json")


def load():
    j = lambda p: json.load(open(p))  # noqa: E731
    return {
        "tax": j(os.path.join(AMP_RV, "data", "taxacc_region_summary.json")),
        "cap": j(os.path.join(AMP_RV, "data", "gene_capture_by_region.json")),
        "cmp": j(CMP_SUMMARY),
        "ceil": j(os.path.join(CMP, "annotation_ceiling.json")),
        "probe": j(os.path.join(CMP, "depth_probe", "depth_probe_results.json")),
        "dialect": j(DIALECT_JSON),
        # the MAG arm: -n 100 is the audited RESULTS_v2 basis, used everywhere
        # except the cross-panel slide, which is depth-matched at -n 500
        "mag": j(os.path.join(MAG, "out", "mag_summary_full.json")),
        "magx": j(MAGX_JSON),
        "gtdb": j(os.path.join(MAG, "out_gtdb", "gtdb_summary_2000.json")),
        # the two-panel comparison
        "pan": j(os.path.join(TP, "panel_comparison.json")),
        "panmag": j(os.path.join(TP, "mag_panel_comparison.json")),
        "dec": j(os.path.join(TP, "space_deciles.json")),
        "knn": j(os.path.join(TP, "knn_density.json")),
        # the shared-reference k-fold benchmark and its phenotype arm
        "kg": j(os.path.join(SR, "data", "summary_genus.json")),
        "kf": j(os.path.join(SR, "data_family", "summary_family.json")),
        # the phenotype arm: amendment A-C12's pinned rerun (SPEC section 14) once both of
        # its passes have written a summary, else the pre-registered run of 2026-10-18; the
        # pre-registered pair stays available as *_pre for the C12 diagnosis and fix slides
        **phenotype_inputs(j),
        # pre-registered run against the amendment in use (gate, growth, reversals)
        "c12cmp": next((j(os.path.join(SR, "data", f)) for f in
                        ("c13_vs_prereg_compare_gf.json", "c12fix_compare_gf.json")
                        if os.path.exists(os.path.join(SR, "data", f))), None),
        # the three-panel comparison: taxonomy-stratified / k-means / uniform random
        "tp3": j(TP3_JSON),
        "tp3g": j(os.path.join(REPO, "three_panel", "three_panel_mag_gtdb.json")),
        "tp3p": j(os.path.join(REPO, "three_panel", "three_panel_mag_panelarm.json")),
        "dec3": j(os.path.join(REPO, "three_panel", "space_deciles_three.json")),
        "sel3": {k: j(p)["genomes"] for k, p in (
            ("original", os.path.join(RV, "data", "selection_10k.json")),
            ("kmeans", os.path.join(REPO, "kmeans_panel", "selection_kmeans.json")),
            ("random", os.path.join(REPO, "random_panel", "selection_random.json")))},
        # why the MAG arm has to exist, and what it costs to build one
        "ssu": j(os.path.join(CMP, "mag_gtdb_ssu_summary.json")),
        "ret": j(os.path.join(CMP, "mag_retention_summary.json")),
        "feed": j(os.path.join(CMP, "mag_direct_feed_summary.json")),
        "hmm": j(os.path.join(CMP, "src16s_hmm_check_summary.json")),
        "aln_ms": j(os.path.join(AMP_RV, "data", "hits", "raw", "method_selection.json")),
        "aln_gpu": j(os.path.join(REPO, "gpu_align_stats.json")),
        "aln_emb": j(os.path.join(REPO, "old_asv_comparison", "kmer_augmented_search.json")),
        "aln_cos": j(os.path.join(REPO, "density_stats.json"))["global_pairwise_cosine"]["mean"],
        "bvbrc_raw": j(os.path.join(REPO, "manifest.json"))["n_input_sequences"],
        "sr_leg": j(os.path.join(REPO, "region_validation_d100_legacy", "data", "self_recovery_diagnosis.json")),
        "sr_uni": j(os.path.join(REPO, "region_validation_d100", "data", "self_recovery_diagnosis.json")),
        "sr_k2": j(os.path.join(REPO, "region_validation_d100", "data", "hits", "raw", "method_selection.json"))["params"]["k2"],
        "calib": (lambda sc: {"meta": sc["meta"]["bootstrap"], "ec": {k: v for k, v in sc["primary_controlled"]["exact_tie|d100"]["ec"].items() if k in ("all|all=all", "single|all=all", "multi|all=all", "n2|all=all", "n3|all=all", "n4+|all=all")}})(j(os.path.join(SR, "data", "calibration", "scores.json"))),
        "calib_ok": j(os.path.join(SR, "data", "calibration", "assertions.json"))["all_required_zero"],
        # the post-hoc weighted-objective test (WEIGHTED_OBJECTIVE_TEST.md / _RESULTS.md)
        "wobj": j(os.path.join(SR, "data", "weighted_objective", "summary.json")),
        # truth-genome vs probabilistic-genome metabolic models (gem_flux_validation/DESIGN.md)
        # None until score.py has written the run's summary; main() then skips the GEM slides
        "gem": (j(os.path.join(GEM, "summary.json"))
                if os.path.exists(os.path.join(GEM, "summary.json")) else None),
        "gemplan": j(os.path.join(GEM, "plan.json"))["meta"],
        # the post-hoc consensus vote (picrust2_matching_review/CONSENSUS_RUN_RULE.md): a
        # snapshot of its untracked work/ outputs written by consensus/paper_numbers.py;
        # None skips the vote slides
        "cons": (j(CONS_JSON) if os.path.exists(CONS_JSON) else None),
        # where the gated models' ATP loops come from (scripts/diag/loop_origin.py)
        "gemloops": (j(os.path.join(GEM, "loop_origin.json"))
                     if os.path.exists(os.path.join(GEM, "loop_origin.json")) else None),
        "mcn": j(os.path.join(AMP_RV, "data", "mcnemar_regions.json")),
        "c2": j(os.path.join(SR, "data_c2", "summary_incself.json")),
        "ctl": j(os.path.join(SR, "data", "controls.json")),
        "kplan": j(os.path.join(SR, "data", "fold_plan.json"))["meta"],
        "vts": j(os.path.join(SR, "data", "template_direction_audit", "validation_summary.json")),
        "taxd": {k: j(os.path.join(REPO, t, "data", "taxacc_region_summary.json"))
         for k, t in (("d20", "region_validation"),
                      ("L100", "region_validation_d100_legacy"),
                      ("U100", "region_validation_d100"))},
        "capd": {k: j(os.path.join(REPO, t, "data", "gene_capture_by_region.json"))
         for k, t in (("d20", "region_validation"),
                      ("L100", "region_validation_d100_legacy"),
                      ("U100", "region_validation_d100"))},
        "mcnd": {k: j(os.path.join(REPO, t, "data", "mcnemar_regions.json"))
         for k, t in (("d20", "region_validation"),
                      ("L100", "region_validation_d100_legacy"))},
        "cmpd": {"d20": j(os.path.join(CMP, "comparison_summary.json")),
         "d100": j(os.path.join(REPO, "region_validation_d100", "picrust2_comparison",
                                "data", "comparison_summary.json"))},
        "absd": {k: (lambda sel: (
            sum(1 for a in sel if a != "_meta"),
            sum(1 for a, v in sel.items() if a != "_meta"
                and v["exclude_0.987"]["n_selected"] == 0),
            sum(1 for a, v in sel.items() if a != "_meta"
                and v["exclude_0.987"]["n_selected"] == 0
                and v["exclude_0.987"].get("best_identity") in (0.0, None))))(
            j(os.path.join(REPO, t, "picrust2_comparison", "data", "prfba_selection.json")))
         for k, t in (("d20", "region_validation"), ("d100", "region_validation_d100"))},
        "tdv": j(os.path.join(SR, "data", "template_direction_audit", "validation_summary.json")),
        "magp": j(MAGX_JSON.replace("crossover", "paired_comparison")),
        "accmap": j(os.path.join(REPO, "reference_maps", "gtdb_r226_acc_to_bvbrc.stats.json")),
        "tp3_emptied": (lambda p: j(p) if os.path.exists(p) else None)(TP3_JSON.replace("three_panel_comparison", "emptied_strata")),
        "random_meta": j(os.path.join(REPO, "random_panel", "selection_random.json"))["meta"],
        "gapci": gap_ci_d100(),
        "incl_nsel": incl_n_selected(),
        "sel_legacy_abst": sum(1 for v in j(os.path.join(os.path.dirname(CMP_SUMMARY), "prfba_selection_legacy.json")).values() if isinstance(v, dict) and "exclude_0.987" in v and not v["exclude_0.987"]["reps"]),
        # the slides of 2026-12-22 and 12-23: the snapshot update_constants.py writes, and the
        # 10,000-genome flux panel's own summary
        "upd": j(UPD_JSON),
        "dfv": j(DFV_JSON),
        "rfm": j(RFM_JSON),
        "p10k": {k: j(os.path.join(REPO, "gem_flux_validation", "data", "panel10k_release", "gtdb", k + ".json"))
                 for k in ("summary", "steps", "baselines", "context", "unnamed", "against_ncbi_masks")},
        # new since the deck of 2026-11-01; see since_1101_inputs()
        **since_1101_inputs(j),
    }


# --- numbers the pipeline reports only in prose; source named on each ---------
# mag_validation/out/RESULTS_v2.md, "the AF gate is almost everything"
# RESULTS_v2.md's table counts qualifying hits over all 9,997 MAGs but divides by the 9,837
# scoreable ones; recounted on one basis (scoreable organisms, c100_x0 hits after the
# scorer's exclusion) on 2026-10-18. It is the share with a qualifying surviving hit, before
# selection, not the resolve rate (0.313). Re-derived on the re-scored MAG arm (2026-11-16):
# manuscript_numbers/derived_numbers.post.json deck_AF_SWEEP_0..5 (W6 recipe over
# mag_validation/hits + mag_cells_all.csv); pre-repair values 0.311/0.316/0.379/0.452/0.567/0.655.
AF_SWEEP = [
    ("as shipped — ANI \u2265 83, AF \u2265 15%", 0.314),
    ("ANI floor 83 \u2192 0", 0.319),
    ("AF gate 15% \u2192 5%", 0.381),
    ("AF gate 15% \u2192 2%", 0.454),
    ("both relaxed — ANI \u2265 80, AF \u2265 2%", 0.569),
    ("any surviving hit at all (ceiling)", 0.656),
]
# GTDB r226's skani sketch holds 143,614 species representatives; 732,475 is the accession
# count of the bac120 + ar53 TAXONOMY files, which RESULTS_v2.md's "73x" divided by mistake.
GTDB_FOLD = 14                 # 143,614 / 10,000-genome panel (14.4x), verified 2026-10-18
PANEL_KM_SPECIES = 4935        # two_panel/RESULTS.md section 1
PANEL_KM_PHYLA = 142           # two_panel/RESULTS.md section 1
PANEL_OG_PHYLA = 206           # two_panel/RESULTS.md section 1
PANEL_OVERLAP = 804            # TWO_PANEL_RUNBOOK.md part 2
# mag_validation/synth_mags.py: module constants and the docstring's justification. The panel
# contig shares are recounted over all 9,997 deposited assemblies (mag_validation/
# count_contigs.sh -> data/contig_counts.tsv -> contig_counts_summary.json, 2026-11-17: 1,729
# single-contig and 3,449 under ten); the earlier 19.8 / 40.4 did not reproduce.
FRAG_MEAN_KB, FRAG_MIN_KB = 50, 2.5
PANEL_CLOSED_PCT, PANEL_LT10_PCT = 17.3, 34.5
# --- the three-panel analysis (prFBA_paper sec:twopanel; verified 2026-10-18) ---------
# self-recovery, amplicon level, from each panel's data/hits/asv_top20_alignment_hits.json
# (676 MB per panel, so not loaded here): source in its own top 20; misses where the top
# 20 are all exact ties; misses where the source's sequence is credited to another genome
SELF_TOP20 = {"original": 96.7, "kmeans": 69.0, "random": 61.2}
SELF_SAT = {"original": 3.3, "kmeans": 15.6, "random": 24.6}
SELF_CRED = {"original": 0.0, "kmeans": 15.4, "random": 14.2}
EMPTIED = {"original": 14.3, "kmeans": 40.4, "random": 49.9}   # full-length, tau = 0.987
GTDB_BEST_ANI = {"original": 89.5, "kmeans": 91.4, "random": 92.1}
# --- the synthetic-genome re-evaluation (prFBA_paper sec:recon) ----------------------
BENCH_N1, DEPLOY_N1 = 86.8, 62.5     # % of answered queries whose selection is one genome
XPHYLUM_DEPLOY = (31.9, 62.2)        # % of n=2 / n>=3 deployment merges spanning phyla (depth 100)
XPHYLUM_BENCH = 6.4                  # same, controlled benchmark (all multi-genome sets)
# mean per-genome EC-F1 difference, prFBA exact-tie minus PICRUSt2, over the 759 paired
# ATP-informative genomes of the re-run A-C13 ATP pass (re-drawn sample): W6
# manuscript_numbers/derived_numbers.post.json pheno_ecf1_delta_vs_picrust2 (re-score
# 2026-11-16; -0.0284 over 755 genomes before the repair)
PHENO_EC_GAP = -0.03133
# --- the claim-level audits of the manuscript (prFBA_paper f7fdc38, d2d7516) ----------
# the second audit's record holds 48 flags, one overturned on recheck ("no correction needed")
AUDIT_CLAIMS, AUDIT_DEFECTS = (417, 178), (114, 47)
# the verification of this deck and the manuscript patch, 2026-10-18: five auditors, each
# flag re-derived by a skeptic (claims checked, defects confirmed)
DECK_AUDIT = (598, 54)
# the second pass, over the fixes themselves (claims checked, distinct defects confirmed)
FIX_AUDIT = (377, 14)
# faults our own runs and reproduction checks caught (the phenotype gating and duplicate-row
# faults were claim-audit catches, so they are listed with those, not here)
PIPELINE_CAUGHT = [
    "A gene-family fetcher with no User-Agent: every request refused, fds leaked",
    "A three-panel scorer that counted any non-abstention as a call at every rank "
    "(genus coverage overstated by up to 0.19)",
    "A density-decile comparison that read its stored array in reverse",
    "A reproduction check that passed while comparing zero cells (a wrong key path)"]


# --- constants added in the brevity/depth-100 rewrite (2026-10-27); source on each ---
# --- the deployment build in KBase (s02, s06) ----------------------------------------
# newdata_build_54d1150.log: '[select] ... over 3276 ASVs', '[build] DONE: built=3224
# abstain=52'; newdata_upload_54d1150.log: 'GenomeSet ... -> 261948/3226/1 (3224 genomes)'
# Workspace 261948 holds this 20-hit build, and since 2026-11-04 the depth-100 build beside it.
KBASE_ASVS, KBASE_BUILT, KBASE_ABSTAIN, KBASE_WS = 3276, 3224, 52, 261948
# the depth-100 rebuild of the same 3,276 ASVs: deployment_d100/logs/
# codif_d100.log '[build] DONE: built=3225 abstain=51 failed=0'
D100_ASVS, D100_BUILT, D100_ABSTAIN = 3276, 3225, 51
# per-ASV genome-set changes, KBase 20-hit build -> depth-100 build, over the 3,224 ASVs
# answered by both: changed, grew, grew where the 20th hit tied the best (identity and score)
# (deployment_d100/RESULTS.md section 3; compare/compare_codif.json set_changes)
D100_SET_CHANGES = (149, 130, 129)
# the real-amplicon deployment run behind DEPLOY_N1 / XPHYLUM_DEPLOY, at depth 100:
# prFBA.tex sec:recon (3,755 answered + 195 abstaining; deployment_d100/stats_d100_emilykin.json)
DEPLOY_ASVS = 3950
# all 100 retained hits tied at the best score at depth 100: distinct sequences, of all
# distinct sequences, median species spanned; and sequences whose whole 500-candidate
# shortlist is tied (prFBA.tex sec:align and sec:limits; region_validation_d100/
# D100_VS_D20.md section 2G)
TIE_SAT_D100 = (453, 60461, 19)
TIE_ALL500 = 95
# region_validation/shared_reference/C12_FIX_PLAN.md, "The run" table: wall-time estimates
# (1-2 min per genome per worker on 16 workers; 13-15 min per genome on 8-10 workers)
C12_RUN_HOURS = {"atp": "2–3 h", "gf": "4–6 h"}
# region_validation/shared_reference/EGC_C12_REPORT.md, "the five-reaction fix": each set to
# its physiological direction '>' (the catalase loop is closed by rxn09180, fixed at rxn00006)
C12_FIX_RXNS = ("rxn00006", "rxn10966", "rxn00381", "rxn00084", "rxn08167")
# --- the depth-100 standard and the selection-rule choice (prFBA_paper sec:depth, sec:select)
# distinct sequences whose 500 shortlisted references all tie at the top score, of all
# 60,461: recounted 2026-10-27 from region_validation_d100/data/hits/raw/gpu_scores.npy
# (208 have >= 200 tied), as prFBA.tex sec:align states; the 120 MB array is not loaded here
SHORTLIST_ALL_TIED = (95, 60461)
# stage 3 since 2026-10-27 (region_validation_d100/GPU_CAND_200.md): the GPU score ranks
# the shortlist and Biopython only aligns the top k2. Hits on which the GPU and Biopython
# scores agree (gpu_cand_check.py: all of the depth-100 records'); per-call cost (ms) of a
# Biopython re-score and of an alignment traceback (gpu_cand_timing.py, idle machine); and
# the stage-3 wall (s, 40 workers) of the depth-100 run and of the traceback-only re-run
BITEXACT_HITS = 6046100
RESCORE_MS = (4.3, 16.0)
STAGE3_S = (7128, 3425)
# mean genomes selected per self-inclusion answer (self_mode include, outcome ok), column
# n_selected of region_validation_d100{,_legacy}/data/gene_capture_cells.csv: computed in
# load() since the 2026-11 re-score (union 2.88, legacy 1.32; V4 4.56 / 1.43), see
# incl_n_selected(); hand-carried before as {"union": 2.88, "legacy": 1.32}
# 95% genome-clustered bootstrap CI of prFBA minus PICRUSt2 population EC F1 at depth 100
# (abstention scored 0, truth_empty excluded, all regions pooled, clusters = source genomes):
# computed in load() from the git-ignored region_validation_d100/picrust2_comparison/data/
# comparison_cells.csv.gz, see gap_ci_d100(). Before the re-score it was hand-carried from
# D100_VS_D20.md section 2D (1,000 replicates): union (-0.021, -0.011), legacy (-0.007, 0.003);
# the same code (seed 20261116, 10,000 replicates) on the pre-repair cells reproduces both at 3 dp
# (-0.0207/-0.0109, -0.0072/+0.0027; recomputed 2026-11-17).
# Each build writes the result to GAP_CI_JSON (committed), which the slide notes cite.
GAP_CI_SEED, GAP_CI_REPS = 20261116, 10000
GAP_CI_JSON = os.path.join(REPO, "presentations", "gap_ci_d100.json")
# the five-reaction template fix that closes the C12 leaks (ModelSEEDTemplates 21a8084):
# region_validation/shared_reference/C12_FIX_PLAN.md
FIVE_RXN_FIX = ("rxn00006", "rxn10966", "rxn00381", "rxn00084", "rxn08167")
# --- the MAG-arm slides (s16-s20, s18b): figures the pipeline reports only in prose ------
# mag_validation/synth_mags.py docstring: 8 synthetic variants sharing the first contig
# header '>src_0' came back from skani as 5 query results
SKANI_COLLIDE = (8, 5)
# mag_validation/out/RESULTS_v2.md "Marker reach is the dominant cause" (prFBA_paper
# sec:magval): scored organisms with a synthetic MAG that share a genus with another scored
# panel organism; median AF_query (%) of their best surviving hit; share of them (%) below the
# 15% AF gate. derived_numbers.post.json deck_MAG_REACH_0..2 (unchanged by the re-score). The
# count is 6,010, the population the two statistics are computed over (6,011 counted 192389.10,
# which has no contigs in BV-BRC and so no MAG; corrected 2026-11-17).
MAG_REACH = (6010, 20.3, 45.1)
# RESULTS_v2.md, same section: MAG resolve rate in the amplicon arm's best-non-self 16S
# identity bins 0.945-0.97 and 0.97-0.987 (the amplicon side is read from D["cmp"]).
# Depth-100 bins (the binning amplicon cells are region_validation_d100's, the standard the
# slide's amplicon side uses): derived_numbers.post.json deck_BAND_MAG_d100_0/1, re-scored
# 2026-11-16 (0.0814, 0.2004). Pre-repair: (0.082, 0.202) on the depth-20 bins; the depth-20
# bins now give (0.083, 0.205), the same printed 8-20%.
BAND_MAG = (0.081, 0.200)
# the 2% AF-gate counterfactual (RESULTS_v2.md "The gate is not a defect"; prFBA_paper
# sec:magval): organisms a 2% gate newly answers with a non-empty prediction, their mean
# gene-capture F1, and how many of them exceed the full-length 16S level of each pairing.
# Read at build time from mag_validation/out/af_gate_counterfactual.json (summary
# n_newly_admitted, mean_f1_newly, newly_above_full_length_16S_level; regenerated on the
# re-scored MAG arm in R2.3), see af2_inputs(); the gate is MAG-only, so depth-independent.
# Before the 2026-11 re-score these were hand-carried: (1367, 0.59946) and
# {0.7092: 369, 0.71: 365, 0.6912: 435}.
AF2_JSON = os.path.join(MAG, "out", "af_gate_counterfactual.json")
# mag_validation/out/DEPTH_PROBE.md: MAG queries both capped at -n 100 and emptied by
# self-exclusion, of all 99,970 (contaminated grid included); and the direct test --
# capped queries and uncapped controls re-searched at -n 2000, selections changed (all
# abstention -> resolution)
MAG_CAPPED_EMPTIED = (156, 99970)
# the same, over the 49,985 uncontaminated 30-100% records the MAG slides report
# (prFBA_paper sec:depth: "93 of the 49,985 uncontaminated 30--100% records ... or 0.19%")
MAG_CAPPED_EMPTIED_X0 = (93, 49985)
MAG_DEPTH_PROBE = (447, 200, 11)
# --- the checking since the last deck (s24_audit); prose-only figures, source on each -----
# region_validation_d100/D100_VS_D20.md section 5: "Confirmed: 85 of 91 claims checked" (the
# verifiers' raw verdicts, workflow record wf_13e52561-c3b.json, are 75 confirmed, 15 partially,
# 1 refuted; the report's adjudicated count is the one quoted)
D100_REPORT_CHECK = (85, 91)
# findings per verification round of the manuscript's depth-100 revision, all applied in
# prFBA_paper 735e208, 7589686 and eba93af ("four wording and precision slips"); per-round
# counts from the workflow records wf_61e46fab-aa4.json, wf_eb9b676d-0e8.json and
# wf_0918b912-346.json (~/.claude/projects/-home-freiburger-Documents-prFBA/<session>/workflows)
MS_D100_ROUNDS = (67, 32, 4, 9)   # 4th: the union rewrite, region_validation_d100/UNION_VERIFICATION.md
# review rounds of the ModelSEEDTemplates PR texts: prFBA c569aff ("after two review rounds";
# review found the six-reaction fix set NadX rxn05119/rxn05117 '<', blocking NAD synthesis)
# and 5011c64 ("a third independent review")
TEMPLATE_PR_ROUNDS = 3
# region_validation_d100/D100_VS_D20.md section 5, "Mismatched source taxa": FullLength16S
# exclude rows per k-means/random tree whose src_taxon_id differs from benchmark_truth.json,
# and the largest effect on the emptied share (points)
SRC_TAXON_MISMATCH = (23, 33, 0.06)
# prFBA_paper/prFBA.tex sec:twopanel: Archaea among the 140,197 admissible organisms
POOL_ARCHAEA = 4945
# GTDB r226 species representatives in the skani sketch (the GTDB_FOLD numerator above)
GTDB_REPS = 143614

# --- new since the deck of 2026-11-01 (s09b/s09c, s06e-s06g, s17e, s19b, s15_next) ------
# The depth-100 deployment builds in KBase. First uploaded 2026-11-04 (unit kbase-d100-upload,
# deployment_d100/logs/kbase_upload_d100.log: GenomeSets codiffusion_synthetic_genomes_prFBA_d100
# -> 261948/6467/1 and emilykin_synthetic_genomes_prFBA_d100 -> 275568/3757/1, the
# mixed-annotation k/n builds, version 1 of each object). Since 2026-11-15 KBase also holds the
# BV-BRC-only rebuilds from the repaired gene-family cache (deployment_d100/README.md section 11;
# unit kbase-bvbrc-d100-upload, deployment_d100/logs/kbase_upload_bvbrc_d100.log, git-ignored;
# load() re-reads it when present and checks these values): version 2 of the same objects,
#   codiffusion: '[upload] done: saved=3220 failed=0' after a 5-genome probe, '[verify] 3225 of
#     3225', 'GenomeSet codiffusion_synthetic_genomes_prFBA_d100_bvbrc -> 261948/6468/1 (3225
#     genomes)', in the narrative that also holds the 20-hit build
#   EmilyKin: '[upload] done: saved=3755 failed=0', 'GenomeSet
#     emilykin_synthetic_genomes_prFBA_d100_bvbrc -> 275568/3758/1 (3755 genomes)'
# The 2026-11-04 GenomeSets still reference the version-1 (mixed-annotation) genomes.
# Since 2026-12-18 both hold the launched form as version 3 of the same objects (consensus vote,
# E3 at every selection size; prFBA 7ed8d8d): GenomeSets ..._prFBA_d100_vote, 3225 of 3225 and
# 3755 of 3755 verified, 0 failed (prFBA-vote deployment_d100/logs/
# kbase_upload_vote_d100.real_2026-12-18.log, which holds their object references: they are left
# out of this file and of the slides, because the repository is public).
KBASE_D100 = {"codif": {"ws": 261948, "n": 3225, "ref": "261948/6468/1", "asvs": 3276,
                        "ref_1104": "261948/6467/1"},
              "emilykin": {"ws": 275568, "n": 3755, "ref": "275568/3758/1", "asvs": 3950,
                           "ref_1104": "275568/3757/1"},
              "failed": 0, "date": "2026-11-15", "first": "2026-11-04",
              "date_vote": "2026-12-18"}
VOTE_DEFAULT = "20 Dec"            # the vote became PrGR's default gene content (558282e)
VOTE_DEFAULT_ISO = "2026-12-20"
# the real-ASV best-hit identity bracket (s09c): the two deployments' depth-100 alignment
# summaries live outside this repository; the counts below are their 'best_identity' column
# (recounted 2026-11-11), used only if the CSVs are absent. prFBA_paper/prFBA.tex
# sec:validation ("A less strict exclusion") quotes the same 47/19/34% and 52/14/34%.
BRACKET_CSV = {"emilykin": os.path.join(os.path.dirname(REPO), "EmilyKin",
                                         "bvbrc_alignment_hits_d100", "asv_alignment_summary.csv"),
               "codif": os.path.join(os.path.dirname(REPO), "codiffusion_bioreactor",
                                     "bvbrc_alignment_hits_d100", "asv_alignment_summary.csv")}
BRACKET_FALLBACK = {"emilykin": (3950, 1859, 762, 1329), "codif": (3276, 1701, 468, 1107)}
# 'best_identity' is the identity of each ASV's top-scoring hit (rank 1 by alignment score;
# it equals top20[0].identity for every ASV of both runs). Self-exclusion removes EVERY hit at
# or above tau, so the same bins by the highest identity of any hit in the 100-hit record
# (n, < 0.987, 0.987-0.995, >= 0.995), recounted 2026-11-12 from each deployment's
# bvbrc_alignment_hits_d100/asv_top20_alignment_hits.json (max over 'top20'[*].identity):
BRACKET_ANYHIT = {"emilykin": (3950, 1812, 762, 1376), "codif": (3276, 1694, 462, 1120)}
# the seven-reaction draft-loop fix (s17e): ModelSEEDTemplates branch fix-draft-atp-loops
# (7fd1ab1 on 21a8084; validation 1f84188, results 627ffaa), pushed to the fork; results in
# that repository's validation/ (REPORT.md). Used only if the checkout is absent; the same
# figures are in region_validation/shared_reference/C12_SCOPE.md section 2b.
TMPL7_DIR = os.path.join(os.path.dirname(REPO), "ModelSEEDTemplates-draftloops", "validation")
TMPL7_FALLBACK = {"drafts": 1181, "leak_before": 865, "leak_after": 95, "rows": 8614,
                  "gated": 0, "gapfilled": 2362, "growing": 2362, "max_median_move": 0.003473,
                  "burden": {"controlled": 1.0, "as_shipped": 1.5}}
# the real-MAG accession census of the MAG arm (s15_next): the 291 MAGs whose use the
# collaborators permitted are D["accmap"]'s real_mags_gtdb_r226 set
# Stage O's log-cost contrast: est/log/G0/X1 - est/lin/G0/X1 on the confirm half, pooling A,
# is recomputed in load() from per_amplicon.jsonl.gz; its interval is read from the Stage O
# verification, data/objective_tuning/verification/out_c4_c5.json (contrasts "log_vs_lin@est/
# X1 ...", taf_face_mid, pooled, A, ci; re-run in re-score R4.3): (0.0011, 0.0053), unchanged
OTUNE_LOG_CI_JSON = os.path.join(SR, "data", "objective_tuning", "verification", "out_c4_c5.json")
OTUNE_LOG_CI = tuple(next(v for k, v in json.load(open(OTUNE_LOG_CI_JSON))["contrasts"].items()
                          if k.startswith("log_vs_lin@est/X1"))["taf_face_mid"]["pooled"]["A"]["ci"])
# Stage E's thresholding contrast restricted to the union's own ECs (q >= 0.5 against the
# union, E3 - E0), against the SESOI of 0.02 (est, lo, hi): not stored in scores.json; read
# from the Stage E verification, data/pfunc_estimators/verification/p4_results.json (strata
# all / multi, est and ci, E3, macro_dF1_vs_union_restricted_to_union; re-run in R4.3; the
# figures PFUNC_ESTIMATORS_RESULTS.md section 1 quotes). Re-score: all (0.0085, 0.0072, 0.0096)
# -> (0.0085, 0.0072, 0.0097); n >= 2 (0.0249, 0.0228, 0.0265) unchanged.
PFE_P4_JSON = os.path.join(SR, "data", "pfunc_estimators", "verification", "p4_results.json")
PFE_WITHIN_UNION_F1 = (lambda st: {
    k: (st[s]["est"]["E3"]["macro_dF1_vs_union_restricted_to_union"],
        *st[s]["ci"]["E3"]["macro_dF1_vs_union_restricted_to_union"])
    for k, s in (("all", "all"), ("n2+", "multi"))})(json.load(open(PFE_P4_JSON))["strata"])
# the MSProbability.prFBA failure points (s06g): WEIGHTED_OBJECTIVE_RESULTS.md section 11 and
# PR_ModelSEEDpy_prfba_single_model.md ("What was broken, and the fix"; "Tests"); branch
# fix-prfba-single-model (b6857a0, 09856f5 on c2e31a0), pushed to freiburgermsu/ModelSEEDpy and
# merged as pull request #20 into main on 2026-11-17 (4db2435; gh, 2026-12-01). (failure on c2e31a0, state on the
# branch, still open?)
MSPROB_FAILURES = [
    ("A single-model call raises, three ways", "runs", False),
    ("Package built twice: every call raises", "built once", False),
    ("No growth: a silent all-zero “optimal”", "raises", False),
    ("Gapfilled reactions carry no p", "opt-in keyword", False),
    ("Floors ATP maintenance, not biomass", "opt-in keyword", False),
    ("Community kinetic rows never applied", "open", True)]
MSPROB_TESTS = {"released_failed": 9, "branch_passed": 12}
# s15_next: the integration of the Stage E estimator and the tuned objective is under way in
# another pass. PLACEHOLDER -- the integration pass replaces this text (and the note in
# s15_next) once the integration is done; s15_next draws this item with a dashed amber
# outline. While INTEGRATION_PLACEHOLDER is True, integration_status() shows E3's production
# gate verdict instead, read from the git-ignored region_validation_d100/data/
# pfunc_e3_gate.json when it exists (it does since 2026-11-11: PASS), and INTEGRATION_STATUS
# only when it does not; integration_sentence() writes the matching notes sentence.
# Integrated 2026-11-12 (E3 is the builders' default for n >= 2; the tuned objective is
# prfba_objective.run_prfba). The item then held the BV-BRC builds' KBase upload, done
# 2026-11-15 (KBASE_D100); since the 2026-11 re-score it holds the manuscript's re-scored
# revision, pushed to prFBA_paper main on 2026-11-17 (38706bd) after four independent
# verifications; since then it holds the upstream template fixes still in review.
INTEGRATION_STATUS = "Template fixes: PRs #11–#13 in review"
INTEGRATION_PLACEHOLDER = False
E3_GATE_JSON = os.path.join(REPO, "region_validation_d100", "data", "pfunc_e3_gate.json")
# the gate's first pass, before the cache repair (the pre-repair pfunc_e3_gate.json, kept in
# prFBA_rescore_2026-11/pre_repair: _meta.finished 2026-11-12T13:49); the file now in the repo
# is the re-run on the repaired cache (R2.1)
E3_GATE_FIRST_PASS = "2026-11-12"
OBJ_WRAPPER_JSON = os.path.join(SR, "data", "objective_tuning", "wrapper_equivalence.json")
E3_REWEIGHT_JSON = os.path.join(REPO, "deployment_d100", "bvbrc_rebuild_summary.json")
E3_PENALTIES_JSON = os.path.join(REPO, "deployment_d100", "downstream_e3", "results_bvbrc",
                                 "penalties.json")
E3_FLUX_JSON = os.path.join(REPO, "deployment_d100", "downstream_e3", "results_bvbrc", "flux.json")
# What else is open (s15_next and the condensed decks' c_close): (full text for s15_next,
# short text for c_close's strip). ModelSEED/ModelSEEDTemplates PRs #11-#13 (the five-reaction
# fix and the two curated direction branches) are open upstream since 2026-10-27 (gh pr list,
# 2026-11-12); fix-draft-atp-loops opened 2026-11-12 as ModelSEED/ModelSEEDTemplates #15
# (stacked on #11); fix-prfba-single-model opened 2026-11-12 as freiburgermsu/ModelSEEDpy #20,
# merged 2026-11-17 (4db2435), with #19 (e6f94f6); #11-#13 and #15 still open (gh, 2026-12-01).
MSPROB_PR = 20
DRAFT_LOOPS_PR = 15
OPEN_ITEMS = [("Seven-reaction fix: PR #15 in review", "Seven-reaction: PR #15"),
              ("GTDB accession map: deferred", "GTDB map: deferred")]
TEMPLATE_PRS_OPEN = "#11–#13"           # ModelSEED/ModelSEEDTemplates, filed 2026-10-27
TEMPLATE_PRS_ALL = "#11–#16, #22–#24"   # all nine open (gh, 2026-12-31, 5:01 AM CST)
# the 10,000-genome flux panel (s18h, s18i, s24, s15): its rebuild, in the manuscript's words
# ("Rebuilding the panel"; gem_flux_validation/PANEL10K_DESIGN.md, "Rebuild")
PANEL_REBUILD = ("the whole panel was rebuilt with the three gapfiller repairs, with names that "
                 "list several functions split, with corrected reaction templates (decided 2026-12-23: many "
                 "reactions that cells run one way only can no longer run backwards), with gene content "
                 "from a vote on function strings that counts whole strings beside their parts, a variant the "
                 "full comparison did not score, and with genus and family masks that go by the names of both NCBI and "
                 "GTDB, because the first run's let relatives through; 9,999 of the 10,000 organisms "
                 "have a usable truth model, against 8,160 before; the panel slide shows its scores of 2026-12-31 "
                 "(gem_flux_validation/data/panel10k_release/gtdb)")
# the second fault, on every slide whose models were built from annotation strings before the
# rebuild (s18m_split_strings; manuscript, "Annotations that name several functions")
WHOLE_STRINGS = ("These models were also built from whole function names, so most reactions of genes "
                 "whose name lists several functions are missing, in the truth and the predictions "
                 "alike (see the slide on multi-function names).")
# the three gapfill fixes and the loop-protection pull requests (gh, 2026-12-23, 11:39 AM CST)
GAPFILL_FIXES = ("Fix 1 was merged upstream on 2026-12-01 (cshenry/ModelSEEDpy #110), after the "
                 "pinned version; fixes 2 and 3 have unit tests and were submitted upstream on "
                 "2026-12-22 (#116, open)")
LOOP_PRS = ("the loop-protection pull requests were merged on 2026-12-22 into the ModelSEEDpy fork "
            "(#22, #23) and a branch of the MSCommunity fork (#4), after every run shown here, so "
            "no result here uses them")
# the ModelSEEDpy fork's gapfill-reversal fix (s24): branch fix-gapfill-reversals (e1254ba),
# opened 2026-10-29 as freiburgermsu/ModelSEEDpy PR #19, merged into main 2026-11-17 (e6f94f6)
REVERSALS_PR = 19

def sg(x, d=3):
    """Signed number with a typographic minus, so a line never breaks inside it.

    Rounds half away from zero on the stored decimal (-0.1235 -> -0.124), as the
    manuscript does; binary float formatting would give -0.123."""
    from decimal import Decimal, ROUND_HALF_UP
    v = Decimal(repr(x)).quantize(Decimal(1).scaleb(-d), rounding=ROUND_HALF_UP)
    return f"{v:+.{d}f}".replace("-", "\u2212")


def rd(x, d=3):
    """Unsigned counterpart of sg(): half away from zero on the stored decimal."""
    from decimal import Decimal, ROUND_HALF_UP
    return f"{Decimal(repr(x)).quantize(Decimal(1).scaleb(-d), rounding=ROUND_HALF_UP):.{d}f}"


def phenotype_inputs(j):
    """phatp/phgf/phgf_gated from A-C12's rerun when both summaries exist (c12fix True), else
    from the pre-registered run; *_pre always the pre-registered run. phgf_gated holds the
    truth genomes whose gapfilled model fails the sanity gate (C12 leg b), counted as
    genomes: meta.n_gated_out counts rows, one per (genome, pipeline)."""
    def tree(tag):
        d = os.path.join(SR, "data")
        return (os.path.join(d, "phenotype_atp" + tag, "phenotype_summary.json"),
                os.path.join(d, "phenotype_gf" + tag, "phenotype_summary.json"),
                os.path.join(d, "phenotype_gf" + tag, "per_genome.jsonl"))
    pre = tree("")
    # the latest amendment with both summaries: A-C13 (updated ModelSEEDpy), then A-C12
    use, tag, label = pre, "", None
    for t, lab in (("_c13", "A-C13"), ("_c12fix", "A-C12")):
        cand = tree(t)
        if os.path.exists(cand[0]) and os.path.exists(cand[1]):
            use, tag, label = cand, t, lab
            break
    rerun = pheno_rerun_stats(use[2], pre[2]) if tag else None
    return {"phatp": j(use[0]), "phgf": j(use[1]), "phgf_gated": gated_truth_genomes(use[2]),
            "pheno_rerun": rerun,
            "phatp_pre": j(pre[0]), "phgf_pre": j(pre[1]),
            "phgf_gated_pre": gated_truth_genomes(pre[2]), "c12fix": bool(tag),
            "amend_tag": tag, "amend_label": label,
            # the amendments' wording: A-C13 only adds the ModelSEEDpy update to A-C12
            "amend_text": ("amendments A-C12 and A-C13" if label == "A-C13"
                           else "amendment A-C12")}


def pheno_rerun_stats(gf_path, gf_pre_path):
    """The amendment pass in use, as re-run in the 2026-11 re-score: gapfilled models (rows
    with gapfilled.growth), how many grow (> 1e-6), rows applying a gapfiller reversal, and
    how many genomes of each pass's sample the pre-registered run (the 2026-10 sample) also
    drew. The stratified draw reacted to the repaired EC F1s, so the sample changed."""
    import re
    rx = re.compile(r'"src_genome_id": "([^"]+)"')

    def ids(p):
        out = set()
        with open(p) as fh:
            for line in fh:
                m = rx.search(line)
                if m:
                    out.add(m.group(1))
        return out
    models = growing = reversal = 0
    with open(gf_path) as fh:
        for line in fh:
            r = json.loads(line)
            g = r.get("gapfilled") or {}
            if g.get("growth") is not None:
                models += 1
                growing += g["growth"] > 1e-6
            reversal += bool(g.get("reversed_applied"))
    atp_path, atp_pre = (p.replace("phenotype_gf", "phenotype_atp") for p in (gf_path, gf_pre_path))
    a_now, g_now = ids(atp_path), ids(gf_path)
    return {"gf_models": models, "gf_growing": growing, "gf_reversal": reversal,
            "atp_kept": len(a_now & ids(atp_pre)), "atp_n": len(a_now),
            "gf_kept": len(g_now & ids(gf_pre_path)), "gf_n": len(g_now)}


def rerun_sentence(D, rowforrow_said=False):
    """What the 2026-11 re-score did to the phenotype passes (notes of s17_phenotype, s17c).
    rowforrow_said: the caller's notes already state the 2026-10-29 row-for-row reproduction."""
    r = D.get("pheno_rerun")
    if not r:
        return ""
    return (f"Both phenotype passes were re-run under {D['amend_label']} in the 2026-11 re-score, "
            "on a sample the pre-specified stratified draw re-drew because the cache repair "
            "moved some genomes' EC F1 and with it the draw's strata: "
            f"{r['atp_kept']:,} of {r['atp_n']:,} ATP and {r['gf_kept']} of {r['gf_n']} "
            "gapfilled genomes are also in the earlier sample. On the re-drawn sample "
            f"{D['phatp']['meta']['n_models']:,} ATP rows and "
            f"{D['phgf']['meta']['n_models']:,} gapfilled rows were built, "
            f"{r['gf_growing']:,} of {r['gf_models']:,} gapfilled models grow and "
            f"{r['gf_reversal']} apply a gapfiller reversal. "
            + ("That row-for-row reproduction is a statement about the earlier sample and cannot "
               "be made for the re-drawn one." if rowforrow_said else
               "The earlier A-C13 run of 2026-10-29 reproduced the pre-registered ATP pass row for "
               "row; that statement is about the earlier sample and cannot be made for the "
               "re-drawn one."))


def since_1101_inputs(j):
    """The inputs of the slides added on 2026-11-11. Files inside this repository are read
    directly; the few outside it (the deployments' alignment summaries, the ModelSEEDTemplates
    validation) and the git-ignored KBase upload log are read when present, else the slides
    use the constants above, which cite the same files. Every value is depth-independent:
    the 0.995 comparison exists only on the depth-100 union tree."""
    import csv
    import gzip
    import re
    d100 = os.path.join(REPO, "region_validation_d100", "data")
    out = {"gctau": j(os.path.join(d100, "gene_capture_tau_compare.json"))}
    # the real-ASV best-hit identity bracket: (n, < 0.987, 0.987-0.995, >= 0.995)
    br = {}
    for k, p in BRACKET_CSV.items():
        if not os.path.exists(p):
            br[k] = BRACKET_FALLBACK[k] + ("BRACKET_FALLBACK in make_deck.py",)
            continue
        ids = []
        with open(p) as fh:
            for r in csv.DictReader(fh):
                v = r["best_identity"]
                ids.append(float(v) if v not in ("", "NA", "nan") else 0.0)
        br[k] = (len(ids), sum(v < 0.987 for v in ids), sum(0.987 <= v < 0.995 for v in ids),
                 sum(v >= 0.995 for v in ids), p)
    out["bracket"] = br
    # Stage E (function-probability estimators) and Stage O (objective tuning)
    pe = j(os.path.join(SR, "data", "pfunc_estimators", "scores.json"))
    out["pfe"] = {"all": pe["composites"]["d100"]["all"], "n1": pe["composites"]["d100"]["n1"],
                  "multi": pe["composites"]["d100"]["multi"],
                  "decision": pe["decision_d100_all"],
                  "selected": j(os.path.join(SR, "data", "pfunc_estimators",
                                             "selected.json"))["families"]}
    ot = os.path.join(SR, "data", "objective_tuning")
    out["otune"] = j(os.path.join(ot, "summary.json"))
    out["otune_dec"] = j(os.path.join(ot, "verification", "out_c8.json"))[
        "precision_decomposition_confirm"]
    # contrasts the summary does not carry, on the confirm half under pooling A (the n >= 2
    # strata at the summary's population weights), from the 360 per-amplicon rows
    wts = out["otune"]["meta"].get("weights_A") or {"n2": 0.6975, "n3": 0.1869, "n4+": 0.1156}
    with gzip.open(os.path.join(ot, "per_amplicon.jsonl.gz"), "rt") as fh:
        rows = [json.loads(line) for line in fh]

    def pooled(a, b):
        tot = 0.0
        for st, w in wts.items():
            dd = [r["arms"][a]["taf_face_mid"] - r["arms"][b]["taf_face_mid"] for r in rows
                  if r["half"] == "confirm" and r["stratum"] == st]
            tot += w * sum(dd) / len(dd)
        return tot
    out["otune_extra"] = {
        "selected-shipped": pooled("est/lin/G0/X1", "kn/lin/G0/X100"),   # reproduces summary
        "log-lin": pooled("est/log/G0/X1", "est/lin/G0/X1"),
        "Gmeas-G0": pooled("est/lin/Gmeas/X1", "est/lin/G0/X1"),
        "G0.2-G0": pooled("est/lin/G0.2/X1", "est/lin/G0/X1")}
    # the PICRUSt2-on-MAGs coverage table (prFBA's coverage per completeness)
    out["magscore"] = j(os.path.join(CMP, "mag_score_summary.json"))
    # the seven-reaction template fix, through gapfilling
    t7 = None
    if os.path.isdir(TMPL7_DIR):
        sc = j(os.path.join(TMPL7_DIR, "scan", "scan_summary.json"))
        cmp_ = j(os.path.join(TMPL7_DIR, "gf_pass", "compare_vs_c13.json"))["counts"]
        med = j(os.path.join(TMPL7_DIR, "gf_pass", "report_rows.json"))["medians"]
        t7 = {"scan": sc, "counts": cmp_, "medians": med, "src": TMPL7_DIR}
    out["tmpl7"] = t7
    # the depth-100 KBase uploads: check the constants against the logs when they are present
    # (the BV-BRC-only builds of 2026-11-15, and the 2026-11-04 mixed-annotation builds)
    for fn, rk in (("kbase_upload_bvbrc_d100.log", "ref"), ("kbase_upload_d100.log", "ref_1104")):
        log = os.path.join(REPO, "deployment_d100", "logs", fn)
        if not os.path.exists(log):
            continue
        txt = open(log).read()
        sets = re.findall(r"GenomeSet (\S+) -> (\d+/\d+/\d+) \((\d+) genomes\)", txt)
        done = re.findall(r"\[upload\] done: saved=(\d+) failed=(\d+)", txt)
        got = {("codif" if name.startswith("codif") else "emilykin"): (ref, int(n))
               for name, ref, n in sets}
        for k in ("codif", "emilykin"):
            if got.get(k) != (KBASE_D100[k][rk], KBASE_D100[k]["n"]):
                raise SystemExit(f"KBASE_D100[{k!r}][{rk!r}] disagrees with {log}: {got.get(k)}")
        if sum(int(f) for _, f in done) != KBASE_D100["failed"] or len(done) != 2:
            raise SystemExit(f"KBASE_D100 failures disagree with {log}: {done}")
    # the integration's checks, when their (git-ignored or uncommitted) outputs exist: E3's
    # production gate on the 10k panel, and the tuned objective's wrapper equivalence
    out["e3gate"] = None
    if os.path.exists(E3_GATE_JSON):
        g = j(E3_GATE_JSON)
        vd = g.get("verdict_detail") or {}
        # the share of E3's Brier gain that a saturated in-sample recalibration of k/n already
        # gets (gate review): (k/n Brier - recalibrated k/n Brier) / -(E3 - k/n Brier), as
        # manuscript_numbers/claims_spec.json methods:e3_gate_recalibration_share computes it
        rv = os.path.join(os.path.dirname(E3_GATE_JSON), "pfunc_e3_gate", "review_recompute.json")
        r2 = g["results"]["exclude_0.987"]["n2+"]
        recal = ((r2["estimators"]["kn"]["brier"]
                  - j(rv)["kn_saturated_recalibration"]["brier"])
                 / -r2["delta_vs_kn"]["e3_species"]["brier"]) if os.path.exists(rv) else None
        out["e3gate"] = {"verdict": g.get("verdict"), "valid": bool(vd.get("run_valid")),
                         "recal_share": recal,
                         "date": (g["_meta"].get("finished") or "")[:10], "mode": vd.get("mode"),
                         "stratum": vd.get("stratum"), "d_brier": vd.get("delta_brier"),
                         "d_brier_ci": vd.get("delta_brier_ci95"),
                         "d_auroc": vd.get("delta_auroc"),
                         "d_auroc_ci": vd.get("delta_auroc_ci95")}
    out["objwrap"] = None
    if os.path.exists(OBJ_WRAPPER_JSON):
        sm = j(OBJ_WRAPPER_JSON).get("summary") or {}
        out["objwrap"] = {"all_pass": bool(sm.get("all_pass")), "n": sm.get("n_amplicons"),
                          "ok": sm.get("n_ok")}
    # the E3 re-weighting of both deployments and its downstream study (2026-11-12)
    out["e3down"] = None
    if os.path.exists(E3_REWEIGHT_JSON) and os.path.exists(E3_PENALTIES_JSON) and \
            os.path.exists(E3_FLUX_JSON):
        rw = j(E3_REWEIGHT_JSON)["deployments"]
        pen = j(E3_PENALTIES_JSON)["single_member_day174"]["summary"]
        fx = j(E3_FLUX_JSON)["n>=2"]["pooled"]
        out["e3down"] = {
            "applied": {k: v["e3"]["n_applied"] for k, v in rw.items()},
            "unresolved": {k: v["e3"]["feature_resolution_shares"]["unresolved"]
                           for k, v in rw.items()},
            "feat_ratio": {k: v["features_per_genome"]["per_genome_ratio_bvbrc_over_shipped"]
                           ["median"] for k, v in rw.items()},
            "pen_changed": pen["n_changed_candidates_total"], "pen_total": pen["n_candidates_total"],
            "flux_n": fx["n_genomes"], "rerouted_median": fx["tuned"]["rerouted_share"]["median"],
            "growth_unchanged": all(abs(fx["tuned"]["growth"]["kn"][k] -
                                        fx["tuned"]["growth"]["e3"][k]) < 1e-9
                                    for k in ("mean", "min", "max", "median"))}
    return out


def integration_status(D):
    """The integration item's face text and whether it is still the placeholder (drawn
    dashed amber, italic). While INTEGRATION_PLACEHOLDER is True the face reports E3's
    production gate when pfunc_e3_gate.json exists; INTEGRATION_STATUS otherwise."""
    if not INTEGRATION_PLACEHOLDER:
        return INTEGRATION_STATUS, False
    g = D.get("e3gate")
    if g and g["valid"]:
        return ("E3 gate passed; integration pending" if g["verdict"] == "PASS" else
                "E3 gate failed (opt-in only); integration pending"), True
    return INTEGRATION_STATUS, True


def integration_sentence(D):
    """The integration's state as notes sentences (s15_next, and the condensed decks' c_estobj,
    c_new and c_close): the E3 gate's verdict and the wrapper check when their outputs exist.
    PLACEHOLDER while INTEGRATION_PLACEHOLDER is True; the integration pass replaces it."""
    g, w = D.get("e3gate"), D.get("objwrap")
    if not INTEGRATION_PLACEHOLDER:
        if not (g and g["valid"] and g["verdict"] == "PASS" and w and w["all_pass"]):
            raise SystemExit("integration_sentence: the integrated state needs a passed E3 gate "
                             "and a passing wrapper check (pfunc_e3_gate.json, "
                             "wrapper_equivalence.json)")
        ci = lambda c: f"[{sg(c[0], 3)}, {sg(c[1], 3)}]"                                 # noqa: E731
        return (
            "E3 and the tuned objective are in the shipped pipeline (integrated 2026-11-12). "
            "The genome builders first used E3 for selections of two or more genomes, where Stage "
            "O established the flux gain; from 2026-12-17 to 2026-12-30 they priced single-genome "
            "selections with it too, which are now back at p = 1 by default, and since "
            f"{VOTE_DEFAULT_ISO} the gene content it prices is the consensus vote's by default. "
            "--pfunc kn reproduces the earlier builds byte for byte. Until 2026-12-30 production E3 "
            "matched functions by BV-BRC protein family (PGFam); the default vote now prices single functions. "
            "In the family form, "
            + unresolved_clause(D) + " It keeps one neighbor per species and builds the family prior "
            "from the gene-family cache. Before it became the default it had to beat k/n on the "
            f"10,000-organism panel at self-exclusion {g['mode'].split('_')[-1]} and n ≥ 2, a "
            f"criterion declared before the run: union Brier {sg(g['d_brier'], 3)} "
            f"{ci(g['d_brier_ci'])}, AUROC {sg(g['d_auroc'], 3)} {ci(g['d_auroc_ci'])} "
            f"(passed {E3_GATE_FIRST_PASS}; re-run on the repaired gene-family cache, passed "
            f"again {g['date']}; region_validation_d100/data/pfunc_e3_gate.json)"
            + (f", about {100 * g['recal_share']:.0f}% of the Brier gain being recalibration "
               "that k/n could have alone (gate review, pfunc_e3_gate/review_recompute.json)"
               if g.get("recal_share") is not None else "") + ". The "
            "tuned objective ships as prFBA's recommended call, prfba_objective.run_prfba "
            "(exchange weight 1, gapfilled reactions at p = 0, biomass bio1; it needs the "
            "ModelSEEDpy branch fix-prfba-single-model), which reproduces Stage O's tuned copy "
            f"exactly on {w['ok']} of {w['n']} amplicons (wrapper_equivalence.json). "
            "ModelSEEDpy's own default stays at exchange weight 100, because the lower weight "
            "raises total exchange flux and has not been tested on measured exchange data. "
            + downstream_sentence(D) +
            " On the Stage E and Stage O slides, 'pre-E3' marks the pipeline before this "
            "integration.")

    out = []
    if g and g["valid"]:
        ci = lambda c: f"[{sg(c[0], 3)}, {sg(c[1], 3)}]"                                 # noqa: E731
        out.append(
            f"E3's production gate {'passed' if g['verdict'] == 'PASS' else 'failed'} on "
            f"{g['date']}: on the 10,000-organism panel, self-exclusion at "
            f"{g['mode'].split('_')[-1]} and n ≥ 2, production E3 changes the union Brier by "
            f"{sg(g['d_brier'], 3)} {ci(g['d_brier_ci'])} and the union AUROC by "
            f"{sg(g['d_auroc'], 3)} {ci(g['d_auroc_ci'])} against k/n "
            "(region_validation_d100/data/pfunc_e3_gate.json; the criterion tests E3 only)")
    if w and w["all_pass"]:
        out.append(f"the prFBA-side wrapper of the tuned objective reproduces Stage O's tuned "
                   f"copy exactly on {w['ok']} of {w['n']} amplicons (data/objective_tuning/"
                   "wrapper_equivalence.json)")
    head = ("; ".join(out) + ". " if out else
            "The gate that decides whether E3 becomes the builder default has not reported. ")
    head = head[0].upper() + head[1:]
    return (head + "The integration itself (E3 for multi-genome selections, the tuned "
            "objective as prFBA's recommended call) is in progress and not yet in the shipped "
            "pipeline (placeholder, to be updated by the integration pass).")


def unresolved_clause(D):
    """How many of the union builds' multi-genome features E3 could not price (no PGFam)."""
    d = D.get("e3down")
    if not d:
        return "a function without a family cannot be voted on or priced by E3."
    u = sorted(d["unresolved"].values())
    return (f"{100 * u[0]:.0f}-{100 * u[-1]:.0f}% of the multi-genome genomes' features in the union "
            "builds have no family, so they can be neither voted on nor priced by E3 and keep the share "
            "of the selected genomes that carry them.")


def downstream_sentence(D):
    """Where the re-weighted deployments are and what E3 changes downstream (2026-11-12)."""
    d = D.get("e3down")
    if not d:
        return ("Still open: re-weighting the two deployed depth-100 builds and measuring the "
                "effect downstream.")
    ap = d["applied"]
    return (
        "Both deployments are rebuilt from BV-BRC's own annotation only (its PATRIC "
        "annotation; the imported RefSeq annotation BV-BRC also serves is no longer merged in, "
        f"which about halves the features per genome: median ratio {min(d['feat_ratio'].values()):.2f}"
        f"-{max(d['feat_ratio'].values()):.2f}) into synthetic_genomes_bvbrc_d100, with E3 on "
        f"EmilyKin's {ap.get('emilykin', 0):,} and codiffusion's {ap.get('codiffusion', 0):,} "
        "multi-genome genomes (deployment_d100/bvbrc_rebuild_summary.json). Both rebuilds are "
        f"in KBase since {KBASE_D100['date']} as version 2 of the same objects, in new GenomeSets "
        "(deployment_d100/README.md section 11); the earlier GenomeSets still point "
        "at the mixed-annotation k/n versions. Downstream, no "
        "production decision reads p today: member gapfilling passes no reaction scores and "
        "nothing calls prFBA. In the compartment-aware community-gapfill prototype, E3 changes "
        f"{d['pen_changed']:,} of {d['pen_total']:,} candidate penalties on day 174 (that "
        "community gapfill finds no solution under either probability set), and on "
        f"{d['flux_n']} production models the tuned objective re-routes a median "
        f"{100 * d['rerouted_median']:.1f}% of internal flux"
        + (" at unchanged growth " if d["growth_unchanged"] else " ") +
        "(deployment_d100/downstream_e3, results_bvbrc).")


def gated_truth_genomes(path):
    out = set()
    with open(path) as fh:
        for line in fh:
            if '"truth"' in line and '"gated"' in line:
                r = json.loads(line)
                if r["arm"] == "truth" and r["status"] == "gated":
                    out.add(r["src_genome_id"])
    return sorted(out)


def composition(gs):
    """Panel composition, counting unclassified placeholders as their own genus bins."""
    import collections
    named = lambda v: bool(v) and not str(v).startswith("unclassified")   # noqa: E731
    gen = collections.Counter(e["genus"] for e in gs)
    v = sorted(gen.values()); n, tot = len(v), sum(v)
    gini = (2 * sum((i + 1) * x for i, x in enumerate(v))) / (n * tot) - (n + 1) / n
    arc = sum(1 for e in gs if e["domain"] == "Archaea")
    return dict(n=len(gs), archaea=arc, arc_pct=100 * arc / len(gs),
                phyla=len({e["phylum"] for e in gs}),
                families=len({e["family"] for e in gs if named(e["family"])}),
                genera=len({e["genus"] for e in gs if named(e["genus"])}),
                species=len({e["species"] for e in gs}), gini=gini, largest=max(v))


def tp3_cell(D, region, regime, endpoint):
    return next(c for c in D["tp3"]["cells"] if c["region"] == region
                and c["regime"] == regime and c["endpoint"] == endpoint)


REG_LABEL = {"FullLength16S": "Full-length", "V1-V2": "V1–V2", "V1-V3": "V1–V3",
             "V3-V4": "V3–V4", "V4": "V4", "V4-V5": "V4–V5", "V4-V5_944R": "V4–V5 944R",
             "V7-V9": "V7–V9"}
# the panels in three_panel/plot_space_three.py's colors, so each keeps its color from the
# embedding figure to the charts (Okabe-Ito ocher, blue, green)
PANEL_COLORS = {"original": RGBColor(0xB0, 0x76, 0x00), "kmeans": RGBColor(0x00, 0x72, 0xB2),
                "random": RGBColor(0x00, 0x9E, 0x73)}


# --------------------------------------------------------------------- helpers
def textbox(slide, x, y, w, h, *, anchor=MSO_ANCHOR.TOP):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    tf.vertical_anchor = anchor
    return tf


def para(tf, text, *, size=15, bold=False, color=INK, font=BODY, space_after=6,
         align=PP_ALIGN.LEFT, italic=False, first=False, line=None):
    p = tf.paragraphs[0] if first else tf.add_paragraph()
    p.alignment = align
    p.space_after = Pt(space_after)
    if line:
        p.line_spacing = line
    r = p.add_run()
    r.text = text
    f = r.font
    f.size, f.bold, f.italic, f.name = Pt(size), bold, italic, font
    f.color.rgb = color
    return p


def rect(slide, x, y, w, h, fill, *, shape=MSO_SHAPE.ROUNDED_RECTANGLE, line=None,
         adj=0.06):
    s = slide.shapes.add_shape(shape, Inches(x), Inches(y), Inches(w), Inches(h))
    s.fill.solid()
    s.fill.fore_color.rgb = fill
    if line is None:
        s.line.fill.background()
    else:
        s.line.color.rgb = line
        s.line.width = Pt(1)
    s.shadow.inherit = False
    if shape == MSO_SHAPE.ROUNDED_RECTANGLE:
        try:
            s.adjustments[0] = adj
        except (IndexError, AttributeError):
            pass
    s.text_frame.word_wrap = True
    s.text_frame.vertical_anchor = MSO_ANCHOR.TOP
    return s


def blank(prs):
    return prs.slides.add_slide(prs.slide_layouts[6])


def background(slide, color):
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = color


# Slides whose content is new in the December revision (2026-12-22 and 12-23, and the domain filter
# of 12-28) carry the amber NEW chip; the policy lives here, not in each slide function (main() sets
# CURRENT_SLIDE). The previous revisions' sets are kept for the record.
NEW_SLIDES = {"s09d_classifiers", "s16j_venues", "s16m_rast_table", "s16k_borrow", "s16l_string_vote",
              "s16n_string_models", "s18h_panel10k", "s18i_gapfill_screen", "s18m_split_strings",
              "s16h_blend", "s16i_vote_mag_n1", "s18j_fragment_fates", "s18k_rebin", "s18l_rescue",
              "s16o_domain_filter", "s18n_rf_merge", "s18o_two_machines"}
NEW_SLIDES_2026_12_16 = {
              "s18c_gem_design", "s18d_gem_result",
              # the post-hoc consensus vote (2026-12-11)
              "s16b_vote_method", "s16c_vote_result", "s16d_vote_tiers",
              "s16e_vote_calibration", "s16f_vote_extensions", "s16f2_vote_trees",
              "s16g_vote_flux",
              # the salterns greedy genomes, production steps 7-9 (2026-12-15)
              "s18e_greedy_prod", "s18f_greedy_qc",
              # the clearinghouse against its representatives, GTDB as a complement (2026-12-16)
              "s18g_clearinghouse"}
NEW_SLIDES_2026_11_11 = {"s06e_msprob", "s06f_estimators", "s06g_objective", "s09b_tau995",
                         "s09c_bracket", "s17e_draft_loops", "s19b_picrust2_mags"}
NEW_SLIDES_2026_10_27 = {"s06c_calibration", "s06d_wobj", "s14_depth", "s14b_rule",
                         "s17b_c12_cause", "s17c_c12_fix", "s17d_template_audit",
                         "s18b_accession_map", "s24_audit"}
CURRENT_SLIDE = None
TITLE_MAX = 55               # the brevity rule's title length, enforced on the new slides


def title(slide, text, *, sub=None, dark=False, tag=None):
    """Content-slide title: identical position, size and alignment on every slide."""
    tag = "NEW" if CURRENT_SLIDE in NEW_SLIDES else None
    if tag and len(text) > TITLE_MAX:
        raise SystemExit(f"{CURRENT_SLIDE}: title over {TITLE_MAX} characters: {text!r}")
    if tag:
        chip = rect(slide, W - M - 0.72, TITLE_Y + 0.05, 0.72, 0.32, AMBER)
        tf = chip.text_frame
        tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
        tf.vertical_anchor = MSO_ANCHOR.MIDDLE
        para(tf, tag, size=11.5, bold=True, color=INK, align=PP_ALIGN.CENTER, first=True)
    tf = textbox(slide, M, TITLE_Y, W - 2 * M - (0.95 if tag else 0), TITLE_H)
    para(tf, text, size=30, bold=True, color=WHITE if dark else INK, font=HEAD, first=True,
         space_after=2)
    if sub:
        para(tf, sub, size=13.5, color=MINT if dark else MUTED, space_after=0)


_STATS = []   # (run, size) of the current slide's auto-sized stat values; see main()


def stat(slide, x, y, w, value, label, *, color=TEAL, vsize=None, h=1.45, tint=LIGHT):
    # one rule for every stat card: 32pt, or 28pt for values over 7 characters, and main()
    # then sets every auto-sized value on a slide to the smallest size among them
    auto = vsize is None
    if auto:
        vsize = 32 if len(value) <= 7 else 28
    card = rect(slide, x, y, w, h, tint)
    tf = card.text_frame
    tf.margin_left = tf.margin_right = Inches(0.14)
    tf.margin_top = Inches(0.12)
    tf.margin_bottom = Inches(0.12)
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    p = para(tf, value, size=vsize, bold=True, color=color, font=HEAD, first=True,
             space_after=1)
    if auto:
        _STATS.append((p.runs[0], vsize))
    para(tf, label, size=11.5, color=MUTED, space_after=0, line=0.92)
    return card


def bullets(tf, items, *, size=14.5, space=9, color=INK, head_color=TEAL):
    for i, it in enumerate(items):
        if isinstance(it, tuple):
            head, rest = it
            p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
            p.space_after = Pt(space)
            r = p.add_run()
            r.text = head
            r.font.size, r.font.bold, r.font.name = Pt(size), True, BODY
            r.font.color.rgb = head_color
            r2 = p.add_run()
            r2.text = rest
            r2.font.size, r2.font.name = Pt(size), BODY
            r2.font.color.rgb = color
        else:
            para(tf, it, size=size, color=color, space_after=space, first=(i == 0))


def hanging(p, indent=0.17):
    """Wrap wrapped lines under the text, not under the bullet glyph."""
    pPr = p._p.get_or_add_pPr()
    pPr.set("marL", str(int(indent * 914400)))
    pPr.set("indent", str(-int(indent * 914400)))
    return p


def footer(slide, text, *, dark=False):
    tf = textbox(slide, M, H - 0.6, W - 2 * M, 0.3)
    para(tf, text, size=11, color=MINT if dark else MUTED, first=True, space_after=0)


def style_chart(chart, *, legend=True, size=11):
    chart.has_title = False          # otherwise a single series auto-titles itself
    chart.font.size = Pt(size)
    chart.font.name = BODY
    chart.font.color.rgb = MUTED
    if legend:
        chart.has_legend = True
        chart.legend.position = XL_LEGEND_POSITION.BOTTOM
        chart.legend.include_in_layout = False
        chart.legend.font.size = Pt(11)
        chart.legend.font.color.rgb = INK
    else:
        chart.has_legend = False


def chart_title(chart, text):
    """An in-chart heading, in one style across the deck."""
    chart.has_title = True
    tf = chart.chart_title.text_frame
    tf.text = text
    for r in tf.paragraphs[0].runs:
        r.font.size, r.font.bold, r.font.name = Pt(13), True, BODY
        r.font.color.rgb = INK


def series_color(series, color):
    series.format.fill.solid()
    series.format.fill.fore_color.rgb = color


# ------------------------------------------------------------- visual vocabulary
# Shared by every slide since the brevity pass of 2026-10-27: phrases rather than
# sentences, one visual per slide, and the explanation in the speaker notes.

def notes(slide, text):
    """Speaker notes carry the full sentences, caveats and sources."""
    slide.notes_slide.notes_text_frame.text = text


def takeaway(slide, text, x, y, w, *, dark=False, size=18, color=None, h=0.6):
    """The slide's one-line message, large and in the accent color."""
    tf = textbox(slide, x, y, w, h)
    para(tf, text, size=size, bold=True, font=HEAD,
         color=color or (MINT if dark else TEAL), first=True, space_after=0)
    return tf


def add_error_bars(series, plus, minus=None, *, color=INK, width_pt=1.25):
    """Native custom error bars on one chart series (plus and minus per point; None = no bar;
    minus defaults to plus). python-pptx has no API for them, so the c:errBars element is written
    into the series, before c:cat as the schema orders it."""
    from pptx.oxml.ns import qn
    minus = plus if minus is None else minus
    ser = series._element
    eb = ser.makeelement(qn("c:errBars"), {})
    for tag, val in (("c:errBarType", "both"), ("c:errValType", "cust"), ("c:noEndCap", "0")):
        eb.append(eb.makeelement(qn(tag), {"val": val}))
    for side, vals in (("c:plus", plus), ("c:minus", minus)):
        el = eb.makeelement(qn(side), {})
        lit = el.makeelement(qn("c:numLit"), {})
        fc = lit.makeelement(qn("c:formatCode"), {})
        fc.text = "General"
        lit.append(fc)
        lit.append(lit.makeelement(qn("c:ptCount"), {"val": str(len(vals))}))
        for i, v in enumerate(vals):
            if v is None:
                continue
            pt = lit.makeelement(qn("c:pt"), {"idx": str(i)})
            vv = pt.makeelement(qn("c:v"), {})
            vv.text = f"{v:.5f}"
            pt.append(vv)
            lit.append(pt)
        el.append(lit)
        eb.append(el)
    sp = eb.makeelement(qn("c:spPr"), {})
    ln = sp.makeelement(qn("a:ln"), {"w": str(int(width_pt * 12700)), "cap": "rnd"})
    sf = ln.makeelement(qn("a:solidFill"), {})
    sf.append(sf.makeelement(qn("a:srgbClr"), {"val": str(color)}))
    ln.append(sf)
    sp.append(ln)
    eb.append(sp)
    ser.find(qn("c:cat")).addprevious(eb)


def pin_plot(chart, x, y, w, h):
    """Fix the inner plot area, as fractions of the chart's frame, so that threshold_line() meets
    the right value in every program that renders the slide. Returns the fractions."""
    from pptx.oxml.ns import qn
    pa = chart._chartSpace.find(qn("c:chart")).find(qn("c:plotArea"))
    lay = pa.find(qn("c:layout"))
    if lay is None:
        lay = pa.makeelement(qn("c:layout"), {})
        pa.insert(0, lay)
    for el in list(lay):
        lay.remove(el)
    ml = lay.makeelement(qn("c:manualLayout"), {})
    for tag, v in (("layoutTarget", "inner"), ("xMode", "edge"), ("yMode", "edge"),
                   ("x", x), ("y", y), ("w", w), ("h", h)):
        ml.append(ml.makeelement(qn("c:" + tag), {"val": str(v)}))
    lay.append(ml)
    return x, y, w, h


def threshold_line(slide, frame, plot, lo, hi, at, text, *, horizontal=False, label_w=1.9,
                   color=AMBER, text_color=AMBER_TXT, outside=False):
    """The size of effect that counts, drawn once: one line at the value `at` of a value axis
    from lo to hi, with its label. frame = the chart's x, y, w, h in inches; plot = pin_plot()'s
    fractions. The label sits at the top of a vertical line, and above the right end of a
    horizontal one or, with outside=True, beyond it. Give a dark color where bars are amber."""
    from pptx.enum.dml import MSO_LINE_DASH_STYLE
    from pptx.enum.shapes import MSO_CONNECTOR
    (fx, fy, fw, fh), (px, py, pw, ph) = frame, plot
    t = (at - lo) / (hi - lo)
    if horizontal:
        x1, x2 = fx + fw * px, fx + fw * (px + pw)
        y1 = y2 = fy + fh * (py + ph * (1 - t))
        tx, ty, al = ((x2 + 0.08, y1 - 0.22, PP_ALIGN.LEFT) if outside else
                      (x2 - label_w, y1 - 0.27, PP_ALIGN.RIGHT))
    else:
        x1 = x2 = fx + fw * (px + pw * t)
        y1, y2 = fy + fh * py, fy + fh * (py + ph)
        tx, ty, al = x1 - label_w / 2, y1 - 0.25, PP_ALIGN.CENTER
    ln = slide.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(x1), Inches(y1), Inches(x2),
                                    Inches(y2))
    ln.name = "Threshold"
    for st in ln._element.xpath("./p:style"):               # the theme's shadow
        ln._element.remove(st)
    ln.line.color.rgb, ln.line.width = color, Pt(2)
    ln.line.dash_style = MSO_LINE_DASH_STYLE.DASH
    para(textbox(slide, tx, ty, label_w, 0.24), text, size=12, bold=True, color=text_color, align=al,
         first=True, space_after=0)


def no_labels(series):
    """Drop the bars' own labels where whiskers would cross them (the values are then in the
    category names)."""
    from pptx.oxml.ns import qn
    for el in series._element.findall(qn("c:dLbls")):
        series._element.remove(el)


def status_chip(slide, text):
    """Where a result stands when it is not simply adopted (PROVISIONAL, EXPLORATORY, NOT
    ADOPTED ...): an amber-outlined pill at the right of the subtitle line."""
    w = 0.3 + 0.083 * len(text)
    c = rect(slide, W - M - w, TITLE_Y + 0.5, w, 0.28, RGBColor(0xFD, 0xF1, 0xE2), line=AMBER,
             adj=0.5)
    c.name = "Status"
    tf = c.text_frame
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    tf.word_wrap = False
    para(tf, text, size=10.5, bold=True, color=AMBER_TXT, align=PP_ALIGN.CENTER, first=True,
         space_after=0)
    return c


def method_flow(slide, steps, *, y=BODY_TOP - 0.06, h=0.82):
    """How the result was obtained, as one strip above it: the data, the arms or steps, the
    score. The full method is in the speaker notes."""
    flow(slide, M, y, W - 2 * M, h, steps, size=15, sub_size=13, gap=0.36, pad_top=0.04)


# ------------------------------------------------------------- evaluation regimes
# Andrew, 2026-12-17: every result slide names the test its numbers come from, so that a
# ceiling (the query's own genome in the reference) is never read as a novel-organism
# figure, nor a real-data count as an accuracy. A chip above the title names the kind and
# a line beside it says what was removed; the speaker notes open with the same words.
# Every slide function of every deck must be listed (None = a method or summary slide
# without a scored result), so a new slide cannot ship unlabeled: regime_tag() stops the
# build otherwise. The manuscript's tab:regimes defines the same regimes.
REGIME_KINDS = {
    "in": "SOURCE IN REFERENCE",       # self-inclusion: the realistic ceiling
    "out": "SOURCE REMOVED",           # self-exclusion: performance as if the organism were new
    "genus": "GENUS HELD OUT",         # the controlled shared-reference benchmark
    "ship": "AS SHIPPED",              # each tool on its own reference (PICRUSt2 comparison)
    "real": "REAL DATA, NO TRUTH",     # deployments and metagenomes: nothing removed, no truth
    "mixed": "MIXED TESTS",            # parts of the slide come from different regimes
    "check": "PIPELINE CHECK",         # code, model-building or mapping checks: no prediction
    "anno": "ANNOTATION WITHHELD",     # BV-BRC's annotation remade, looked up or borrowed
    "descr": "DESCRIPTIVE",            # describes data or panels: no prediction is scored
}
SE987 = "source genome, its taxon and every hit at ≥ 0.987 16S identity removed, as if new"
SEANI = "source genome, its taxon and every hit at ≥ 95% ANI removed, as if new"
GHO = ("a reference per fold, shared by every method scored; the query's genus and its "
       "≥ 0.987 16S neighbors held out")
SHIP = ("each tool on its own reference · PrGR: source and hits ≥ 0.987 removed · "
        "PICRUSt2: source present for 29%")
CHECK_TPL = "model-building check of the reconstruction templates; no prediction is scored"
REGIME = {
    "s01_title": None, "s02_problem": None, "s03_pipeline": None,
    "s04_alignment": ("check", "alignment speed and bit-exactness; no prediction is scored"),
    "s05_selection": ("in", "self-inclusion: the query's own genome stays in the reference "
                            "· 67,466 amplicons whose record holds it"),
    "s06_synthetic": ("real", "cards: 3,276 real ASVs (codiffusion build), counts only · the "
                              "drawing is an invented example"),
    "s06b_weighting": ("mixed", "benchmark bars: controlled benchmark, genus held out · "
                                "deployment bars: 3,950 real ASVs, no truth"),
    "s06c_calibration": ("genus", GHO),
    "s06d_wobj": ("genus", "360 controlled-benchmark amplicons: genus held out of one shared "
                           "reference; truth = the source genome"),
    "s06e_msprob": ("check", "code check of MSProbability.prFBA; no prediction is scored"),
    "s06f_estimators": ("genus", "nested cross-validation on the controlled benchmark: the "
                                 "query's genus held out of one shared reference"),
    "s06g_objective": ("genus", "the 360 controlled-benchmark amplicons, genus held out; tuned "
                                "on one half, tested on the other"),
    "s07_validation": ("mixed", "source present: self-inclusion, the ceiling · source removed: "
                                "genome, taxon and hits ≥ 0.987 removed"),
    "s08_regions": ("mixed", "each bar: self-inclusion minus self-exclusion (source genome, "
                             "taxon and hits ≥ 0.987 removed)"),
    "s09_denominators": ("out", SE987),
    "s09b_tau995": ("out", "source genome, its taxon and every hit ≥ 0.987, or ≥ 0.995, 16S "
                           "identity removed"),
    "s09c_bracket": ("real", "real deployment ASVs, nothing removed: top-hit identity against "
                             "the two self-exclusion cut-offs"),
    "s10_benchmark_design": ("ship", SHIP),
    "s11_results": ("ship", SHIP),
    "s12_novelty": ("ship", SHIP),
    "s13_ceiling": ("descr", "two annotations of the same 2,719 source genomes compared; no "
                             "prediction is scored"),
    "s13b_dialect": ("ship", "sources in both references · PrGR with source removed "
                             "(≥ 0.987) and present · PICRUSt2 holds the source"),
    "s15_kfold_design": ("genus", GHO),
    "s16_kfold_result": ("genus", GHO),
    "s17_phenotype": ("genus", "1,000 controlled-benchmark genomes, genus held out; truth = "
                               "the model of the source genome"),
    "s17b_c12_cause": ("check", CHECK_TPL),
    "s17c_c12_fix": ("check", CHECK_TPL),
    "s17d_template_audit": ("check", CHECK_TPL),
    "s17e_draft_loops": ("check", CHECK_TPL),
    "s16b_vote_method": ("mixed", "bars: 10,000-genome panel, source and hits ≥ 0.987 removed · "
                                  "ATP card: 200 benchmark genomes, genus held out"),
    "s16c_vote_result": ("genus", GHO),
    "s16d_vote_tiers": ("genus", GHO),
    "s16e_vote_calibration": ("genus", GHO),
    "s16f_vote_extensions": ("genus", GHO),
    "s16f2_vote_trees": ("genus", GHO),
    "s14_depth": ("out", SE987),
    "s14b_rule": ("mixed", "source kept: self-inclusion · gap to PICRUSt2: as shipped · "
                           "folds won: genus held out"),
    "s19_mag_why": ("mixed", "16S census of GTDB r232 genomes and our synthetic MAGs · cards: "
                             "one genome's contigs through PICRUSt2"),
    "s19b_picrust2_mags": ("mixed", "synthetic MAGs · PICRUSt2 on its own reference · PrGR "
                                    "with the source in, and removed (≥ 95% ANI)"),
    "s20_mag_build": None,
    "s16_mag_arm": ("mixed", "bars: source in reference (GTDB subsample) · cards: source "
                             "genome, taxon and hits ≥ 95% ANI removed"),
    "s17_crossover": ("out", "paired by organism · MAG: hits ≥ 95% ANI removed · 16S: hits "
                             "≥ 0.987 identity removed"),
    "s18_abstain": ("out", SEANI),
    "s18c_gem_design": ("mixed", "16S arms: source removed (≥ 0.987) and present · MAG arms: "
                                 "≥ 95% ANI removed · baselines"),
    "s18d_gem_result": ("out", "16S arms: hits ≥ 0.987 removed · MAG arms: hits ≥ 95% ANI "
                               "removed · baselines: other genus or phylum"),
    "s18e_greedy_prod": ("real", "salterns metagenomes; the 27 samples both pipelines ran; "
                                 "nothing removed, no truth genome"),
    "s18f_greedy_qc": ("real", "salterns metagenomes, all 39 samples; CheckM2 and GUNC "
                               "estimates, no truth genome"),
    # the slides of 2026-12-22 and 12-23
    "s09d_classifiers": ("mixed", "known: own genome in the reference · novel: every reference "
                                  "≥ 0.987, same genome or same taxon removed"),
    "s16j_venues": ("anno", "BV-BRC's own annotation of 40 genomes, remade by other routes: "
                            "agreement, not accuracy"),
    "s16m_rast_table": ("anno", "BV-BRC's own annotation of 1,956 genomes, looked up in an existing "
                                "one: agreement, not accuracy"),
    "s16k_borrow": ("anno", "BV-BRC's own annotation of 60 genomes, copied from relatives instead: "
                            "agreement, not accuracy"),
    "s16o_domain_filter": ("genus", "63,871 controlled-benchmark cells, the query's genus held out of one "
                                    "shared reference; deployments: notes only"),
    "s16l_string_vote": ("genus", "2,035 holdout groups the pilot had not used: the query's genus "
                                  "held out of one shared reference"),
    "s16n_string_models": ("mixed", "models: 200 organisms, source and hits ≥ 0.987 removed · flux "
                                    "cards: 360 amplicons, genus held out"),
    "s18h_panel10k": ("mixed", "source kept · removed (16S ≥ 0.987, MAG ≥ 95% ANI) · its whole "
                               "genus, or family, removed as well"),
    "s18i_gapfill_screen": ("check", "model-building check on the 10,000-genome panel's models; no "
                                     "prediction is scored"),
    "s18m_split_strings": ("check", "model-building check on 30 BV-BRC genomes · last card: 150 "
                                    "panel organisms, source kept or removed"),
    "s16h_blend": ("genus", "360 controlled-benchmark amplicons: genus held out of one shared "
                            "reference; truth = the source genome"),
    "s16i_vote_mag_n1": ("out", "16S: hits ≥ 0.987 removed · synthetic MAGs: hits ≥ 95% ANI "
                                "removed; truth = the source genome's model"),
    "s18j_fragment_fates": ("real", "salterns metagenomes, 39 samples; no truth genome · "
                                    "precision card: MAG read pairs held out"),
    "s18k_rebin": ("real", "ten salterns metagenomes; CheckM2, GUNC and CheckM1 "
                           "estimates, no truth genome"),
    "s18n_rf_merge": ("check", "salterns samples: recomputed or reused results compared with production's or "
                                "a full rebuild's; no accuracy"),
    "s18o_two_machines": ("check", "salterns samples repeated with part of the work on a second machine; no accuracy"),
    "s18l_rescue": ("real", "15 salterns metagenomes; CheckM2 and GUNC estimates, no truth "
                            "genome"),
    "s18g_clearinghouse": ("real", "salterns samples searched against the clearinghouse; "
                                   "nothing removed, no truth genome"),
    "s16g_vote_flux": ("mixed", "chart: 360 controlled-benchmark amplicons, genus held out · growth "
                                "and glucose: 169 organisms, source removed"),
    "s18b_accession_map": ("check", "accession map of GTDB r226 representatives to BV-BRC; no "
                                    "prediction is scored"),
    "s21_random_panel": ("descr", "composition of the three 10,000-organism panels; no "
                                  "prediction is scored"),
    "s20_panel_space": ("descr", "where each panel samples the 16S embedding; no prediction "
                                 "is scored"),
    "s22_three_panel": ("out", "three panels, each with " + SE987),
    "s19_two_panel": ("mixed", "bars: source genome, taxon and hits ≥ 0.987 removed · card: "
                               "self-inclusion, source in its record"),
    "s23_reversal": ("out", "16S: hits ≥ 0.987 removed · synthetic MAGs against GTDB r226: "
                            "source species (≥ 95% ANI) removed"),
    "s24_audit": None, "s15_next": None,
}
REGIME_DETAIL_MAX = 112        # one line beside the chip at 10.5 pt


def _slide_is_dark(slide):
    """A solid dark background set by background(); read from the XML, so that asking does
    not add a background element to a slide that has none."""
    clr = slide._element.xpath("./p:cSld/p:bg/p:bgPr/a:solidFill/a:srgbClr/@val")
    return bool(clr) and sum(int(clr[0][i:i + 2], 16) for i in (0, 2, 4)) < 300


def regime_tag(slide, name, table=None):
    """Label one slide with its evaluation regime (see REGIME). `name` is the slide
    function's name; `table` adds a deck's own entries to REGIME."""
    table = {**REGIME, **(table or {})}
    if name not in table:
        raise SystemExit(f"{name}: no evaluation regime listed; add it to REGIME "
                         "(None for a method or summary slide)")
    entry = table[name]
    if entry is None:
        return
    kind, detail = entry
    word = REGIME_KINDS[kind]
    if len(detail) > REGIME_DETAIL_MAX:
        raise SystemExit(f"{name}: regime detail over {REGIME_DETAIL_MAX} characters: "
                         f"{detail!r}")
    dark = _slide_is_dark(slide)
    cw = 0.22 + 0.083 * len(word)
    chip = rect(slide, M, 0.1, cw, 0.26, WHITE if dark else INK, adj=0.5)
    chip.name = "Evaluation regime"
    tf = chip.text_frame
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    tf.word_wrap = False
    para(tf, word, size=9.5, bold=True, color=INK if dark else WHITE, align=PP_ALIGN.CENTER,
         first=True, space_after=0)
    box = slide.shapes.add_textbox(Inches(M + cw + 0.1), Inches(0.09),
                                   Inches(W - 2 * M - cw - 0.1), Inches(0.28))
    box.name = "Evaluation regime detail"
    tf = box.text_frame
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    tf.word_wrap = True             # unwrapped, LibreOffice centers the line in the box
    para(tf, detail, size=10.5, color=MINT if dark else MUTED, first=True, space_after=0)
    # the notes open with the same words, then a blank line, then the slide's own notes
    ntf = slide.notes_slide.notes_text_frame
    first = ntf.paragraphs[0]._p
    for text in (f"Evaluation regime: {word.lower()} — {detail}.", ""):
        p = ntf.add_paragraph()
        p.text = text
        ntf._txBody.remove(p._p)
        first.addprevious(p._p)


def _bar_chart(slide, kind, x, y, w, h, cats, series, *, colors=None, fmt="0.000",
               vmin=None, vmax=None, label_size=None, cat_size=12, dark=False, legend=None,
               gap=60, axis=False):
    """Every bar prints its value, so the value axis and its gridlines are hidden unless
    axis=True. Labels are 14pt on one series, 12pt when series sit side by side."""
    cd = CategoryChartData()
    cd.categories = list(cats)
    for name, vals in series:
        cd.add_series(name, list(vals), number_format=fmt)
    gf = slide.shapes.add_chart(kind, Inches(x), Inches(y), Inches(w), Inches(h), cd)
    ch = gf.chart
    many = len(series) > 1
    if label_size is None:
        label_size = 12 if many else 14
    style_chart(ch, legend=many if legend is None else legend, size=cat_size)
    txt = WHITE if dark else MUTED
    ch.font.color.rgb = txt
    if ch.has_legend:
        ch.legend.font.color.rgb = WHITE if dark else INK
    va, ca = ch.value_axis, ch.category_axis
    if vmin is not None:
        va.minimum_scale = vmin
    if vmax is not None:
        va.maximum_scale = vmax
    va.has_major_gridlines = False
    va.visible = axis
    va.format.line.fill.background()
    va.tick_labels.font.size = Pt(cat_size - 1)
    va.tick_labels.font.color.rgb = txt
    ca.has_major_gridlines = False
    ca.tick_labels.font.size = Pt(cat_size)
    ca.tick_labels.font.color.rgb = WHITE if dark else INK
    ch.plots[0].gap_width = gap
    if many:
        ch.plots[0].overlap = -10
    palette = colors or [TEAL, AMBER, SEAFOAM, MUTED]
    for i, sr in enumerate(ch.series):
        if not many and colors and len(colors) == len(cats):
            for j, pt in enumerate(sr.points):
                pt.format.fill.solid()
                pt.format.fill.fore_color.rgb = colors[j]
        else:
            series_color(sr, palette[i % len(palette)])
        sr.has_data_labels = True
        dl = sr.data_labels
        dl.show_value = True
        dl.number_format, dl.number_format_is_linked = fmt, False
        dl.position = XL_LABEL_POSITION.OUTSIDE_END
        dl.font.size = Pt(label_size)
        dl.font.bold = True
        dl.font.color.rgb = WHITE if dark else INK
        dl.font.name = BODY
    return ch


def log_axis(chart):
    """A base-10 logarithmic value axis (python-pptx has no setter for c:logBase)."""
    from pptx.oxml.ns import qn
    sc = chart.value_axis._element.find(qn("c:scaling"))
    sc.insert(0, sc.makeelement(qn("c:logBase"), {"val": "10"}))


def hbar(slide, x, y, w, h, cats, vals, **kw):
    """Horizontal bars in the deck's style; cats/vals listed top to bottom, colors (one
    per bar) likewise. Values print at the bar ends; no legend."""
    colors = kw.pop("colors", None)
    return _bar_chart(slide, XL_CHART_TYPE.BAR_CLUSTERED, x, y, w, h, list(cats)[::-1],
                      [("v", list(vals)[::-1])],
                      colors=colors[::-1] if colors else None, **kw)


def vbar(slide, x, y, w, h, cats, series, **kw):
    """Columns in the deck's style: series = [(name, values), ...]; a legend appears
    when there is more than one series."""
    return _bar_chart(slide, XL_CHART_TYPE.COLUMN_CLUSTERED, x, y, w, h, cats, series, **kw)


def objective_bars(slide, x, y, w, h, e3, xw, both, n1, sesoi):
    """Stage O's flux contrasts against the shipped objective, as points of truth-absent
    flux removed (s06g_objective and the condensed deck's c_estobj): E3's p at the shipped
    exchange weight, then exchange weight 1 given E3's p (the two add up to the tuned
    objective, as in the manuscript), the tuned objective, and the one-genome stratum, drawn
    hollow and marked n.s. when its interval spans 0. One line at the SESOI shows which bars
    clear it."""
    ns = n1["ci"][0] < 0 < n1["ci"][1]
    bars = [("E3's p alone", e3, SEAFOAM), ("then exchange weight 1", xw, MUTED),
            ("Both: the tuned objective", both, TEAL),
            ("One-genome amplicons" + (" (n.s.)" if ns else ""), n1, AMBER)]
    vals = [-100 * b[1]["mean"] for b in bars]
    unit = 100 * sesoi
    top = max(1.25 * max(vals), 1.3 * unit)
    ch = hbar(slide, x, y, w, h, [b[0] for b in bars], vals, colors=[b[2] for b in bars],
              fmt="0.00", vmin=0, vmax=top, gap=60)
    threshold_line(slide, (x, y, w, h), pin_plot(ch, 0.31, 0.19, 0.66, 0.76), 0, top, unit,
                   f"{unit:.0f} point: what counts")
    if ns:                              # hbar lists bottom-up: point 0 is the last bar
        pt = ch.series[0].points[0]
        pt.format.fill.background()
        pt.format.line.color.rgb, pt.format.line.width = AMBER, Pt(2)
    chart_title(ch, "Flux on reactions the organism lacks: points removed vs the pre-E3 objective")
    return ch


def flow(slide, x, y, w, h, steps, *, fill=LIGHT, color=INK, sub_color=MUTED,
         arrow=TEAL, size=14, gap=0.42, anchor=MSO_ANCHOR.MIDDLE, pad_top=0.06, sub_size=None):
    """A left-to-right process: one rounded box per step, arrows between. A step is a
    short label or a (label, sub-label) pair. anchor=TOP with a pad_top keeps the headings
    level when one of them wraps."""
    n = len(steps)
    bw = (w - gap * (n - 1)) / n
    for i, st in enumerate(steps):
        head, sub = st if isinstance(st, tuple) else (st, None)
        bx = x + i * (bw + gap)
        box = rect(slide, bx, y, bw, h, fill)
        tf = box.text_frame
        tf.margin_left = tf.margin_right = Inches(0.1)
        tf.margin_top, tf.margin_bottom = Inches(pad_top), Inches(0.06)
        tf.vertical_anchor = anchor
        para(tf, head, size=size, bold=True, color=color, font=HEAD, align=PP_ALIGN.CENTER,
             first=True, space_after=2 if sub else 0)
        if sub:
            para(tf, sub, size=sub_size or size - 3, color=sub_color, align=PP_ALIGN.CENTER,
                 space_after=0, line=0.95)
        if i < n - 1:
            aw = min(0.22, gap - 0.1)
            ar = slide.shapes.add_shape(MSO_SHAPE.RIGHT_ARROW,
                                        Inches(bx + bw + (gap - aw) / 2),
                                        Inches(y + h / 2 - 0.14), Inches(aw), Inches(0.28))
            ar.fill.solid()
            ar.fill.fore_color.rgb = arrow
            ar.line.fill.background()
            ar.shadow.inherit = False


def table(slide, x, y, w, rows, *, col_w=None, size=13, row_h=0.44, dark=False,
          emph_col=None, header_fill=None):
    """A compact comparison table; rows[0] is the header. Cells are short strings;
    emph_col (an index) is set bold in the accent color."""
    nr, nc = len(rows), len(rows[0])
    shp = slide.shapes.add_table(nr, nc, Inches(x), Inches(y), Inches(w),
                                 Inches(row_h * nr))
    tbl = shp.table
    widths = col_w or [w / nc] * nc
    for j, cw in enumerate(widths):
        tbl.columns[j].width = Inches(cw)
    body_a = RGBColor(0x0A, 0x4A, 0x55) if dark else LIGHT
    body_b = RGBColor(0x08, 0x40, 0x4A) if dark else WHITE
    for i, row in enumerate(rows):
        tbl.rows[i].height = Inches(row_h)
        for j, val in enumerate(row):
            c = tbl.cell(i, j)
            c.fill.solid()
            c.fill.fore_color.rgb = ((header_fill or (TEAL if not dark else SEAFOAM)) if i == 0
                                     else (body_a if i % 2 else body_b))
            c.margin_left = c.margin_right = Inches(0.1)
            c.margin_top = c.margin_bottom = Inches(0.03)
            c.vertical_anchor = MSO_ANCHOR.MIDDLE
            tf = c.text_frame
            tf.word_wrap = True
            head = i == 0
            col = (WHITE if head else
                   ((MINT if dark else TEAL) if j == emph_col else (WHITE if dark else INK)))
            para(tf, str(val), size=size - (1 if head else 0), bold=head or j == 0
                 or j == emph_col, color=col, first=True, space_after=0,
                 align=PP_ALIGN.LEFT if j == 0 else PP_ALIGN.CENTER)
    if not dark:            # a teal rule under the last row, so a white row keeps its edge
        from lxml import etree
        from pptx.oxml.ns import qn
        for j in range(nc):
            tcPr = tbl.cell(nr - 1, j)._tc.get_or_add_tcPr()
            for old in tcPr.findall(qn("a:lnB")):
                tcPr.remove(old)
            ln = etree.Element(qn("a:lnB"), w=str(Pt(1.25)), cap="flat", cmpd="sng",
                               algn="ctr")
            etree.SubElement(etree.SubElement(ln, qn("a:solidFill")), qn("a:srgbClr"),
                             val=str(TEAL))
            pos = sum(1 for ch in tcPr if ch.tag in (qn("a:lnL"), qn("a:lnR"), qn("a:lnT")))
            tcPr.insert(pos, ln)
    return tbl


# ------------------------------------------------------------------- the slides
def s01_title(prs, D):
    s = blank(prs)
    background(s, DEEP)
    k2 = D["aln_ms"]["params"]["k2"]
    tf = textbox(s, M, 1.35, W - 2 * M, 2.2)
    para(tf, "PrGR and prFBA", size=60, bold=True, color=WHITE, font=HEAD, first=True,
         space_after=2)
    para(tf, "Probabilistic genome reconstruction, and flux simulation on the genomes it builds",
         size=22, color=MINT, font=HEAD, space_after=0)
    # what this update brings, as three chips
    chips = ("Relatives vote; function strings next",
             "Flux on 10,000 genomes: rebuilt",
             "Beyond BV-BRC, and more MAGs")
    gap = 0.3
    cw = (W - 2 * M - gap * (len(chips) - 1)) / len(chips)
    for i, t in enumerate(chips):
        c = rect(s, M + i * (cw + gap), 4.0, cw, 0.7, RGBColor(0x0A, 0x4A, 0x55), line=SEAFOAM)
        ctf = c.text_frame
        ctf.margin_left = ctf.margin_right = Inches(0.12)
        ctf.margin_top = ctf.margin_bottom = 0
        ctf.vertical_anchor = MSO_ANCHOR.MIDDLE
        para(ctf, t, size=16, bold=True, color=WHITE, align=PP_ALIGN.CENTER, first=True,
             space_after=0)
    tf2 = textbox(s, M, 5.9, W - 2 * M, 0.4)
    para(tf2, "Andrew Freiburger  ·  Tyo & Henry labs  ·  Project update, October–"
         + deck_period_end(D) + " 2026", size=13, color=MINT, first=True, space_after=0)
    notes(s, (
        "Two names, used strictly in this deck. PrGR, probabilistic genome reconstruction, is "
        "everything that turns a sequence into a probabilistic genome: alignment, reference "
        "selection and abstention, the relatives' vote on gene content, and the probability E3 "
        "gives each function. Every comparison of gene or EC content, including those against "
        "PICRUSt2 and the 16S classifiers, is a PrGR result. prFBA, probabilistic flux balance "
        "analysis, is only the simulation that puts those probabilities in the flux objective. "
        "Repositories, files, code and KBase objects keep their names. "
        "The headline has not changed direction: on a controlled benchmark, where both methods "
        "share one reference set, one answer key and leave-genus-out folds, PICRUSt2 predicts EC "
        "content more accurately than PrGR over all queries, mostly because PrGR abstains; on "
        "the queries PrGR answers, its vote comes within the effect size that counts as "
        "meaningful, slightly below PICRUSt2. "
        "New in this revision (2026-12-22 to 12-28), marked NEW. The relatives' vote became PrGR's default "
        f"gene content on {VOTE_DEFAULT_ISO}, passed both launch gates, and both real-ASV "
        "deployments are rebuilt with it in KBase. On 2026-12-23 it was decided that the vote will "
        "count function strings instead of gene families, after a full comparison of gene content, "
        "models and flux; the code's default vote does so since 2026-12-30. Its extension to reactions (the reaction "
        "blend) was tested on flux and rejected. It carries over to MAGs without harm, and "
        "pricing single-genome selections with E3 costs a little flux agreement, so by default they are at p = 1 again "
        "since 2026-12-30. The models of "
        "probabilistic genomes were compared with the truth over the whole 10,000-genome panel, "
        "with the source, its genus and its family removed; the panel was rebuilt because the pinned "
        "model-building library had two faults, in gapfilling and in names that "
        "list several functions, each with its own slide, and the numbers here are the rebuild's (2026-12-31). PrGR's "
        "taxonomy was compared with the leading 16S classifiers. Three pilots ask "
        "whether genomes that BV-BRC never annotated can be used: annotation by SEED's pipeline, "
        "an existing RAST annotation of GTDB proteins, and genes borrowed from relatives (since decided: "
        "only a backup to SEED's annotation, for close matches within one species). A filter that keeps "
        "each 16S's hits of the domain with more species was scored on the benchmark: it removes nearly "
        "every bacterial answer holding a genome of the wrong domain but adds no gene content; the deployments keep it "
        "(decided 2026-12-28), and it is to become the package's default (decided 2026-12-30, not in the main code yet). In the salterns samples "
        "the MAG pipeline has now run on all 39; a second binning round, in which bins are refined before they are chosen, was adopted "
        "and added 265 genomes (1,316 MAGs now pass), and "
        "the bins that DAS Tool dropped were checked again. "
        f"From the earlier decks: every amplicon keeps its {k2} best hits; E3 is a better "
        "probability than k/n and the objective is tuned on it; all gene-content numbers are "
        "re-scored (2026-11-16) on the repaired BV-BRC gene-family cache of 2026-11-13."))
    return s


def s02_problem(prs, D):
    from pptx.enum.shapes import MSO_CONNECTOR
    s = blank(prs)
    title(s, "Amplicons name the members, not their metabolism",
          sub="16S surveys: more species per unit of DNA, but no genes")
    top, ch, cw = 1.7, 3.0, 3.5

    def card(x, head, caption):
        c = rect(s, x, top, cw, ch, LIGHT)
        tf = c.text_frame
        tf.margin_left = tf.margin_right = Inches(0.2)
        tf.margin_top = Inches(0.16)
        para(tf, head, size=18, bold=True, color=INK, font=HEAD, first=True, space_after=0,
             align=PP_ALIGN.CENTER)
        p = para(tf, caption, size=17, bold=True, color=TEAL, font=HEAD, space_after=0,
                 align=PP_ALIGN.CENTER)
        p.space_before = Pt(140)
        return c

    # left: a census, drawn as a ranked-abundance profile
    card(M, "16S census", "who is present")
    bx, by = M + 0.42, top + 0.78
    for i, (frac, col) in enumerate(((1.0, TEAL), (0.74, SEAFOAM), (0.52, MINT),
                                     (0.34, SEAFOAM), (0.2, MUTED))):
        rect(s, bx, by + i * 0.33, (cw - 0.84) * frac, 0.22, col, adj=0.5)
    # right: a metabolic network
    rx = W - M - cw
    card(rx, "Metabolic model", "what they do")
    nodes = [(0.55, 1.0), (1.35, 0.78), (2.25, 1.05), (2.95, 0.82), (0.95, 1.85),
             (1.85, 1.78), (2.75, 1.98)]
    edges = [(0, 1), (1, 2), (2, 3), (0, 4), (1, 4), (1, 5), (2, 5), (5, 6), (3, 6), (4, 5)]
    for a, b in edges:
        (x1, y1), (x2, y2) = nodes[a], nodes[b]
        ln = s.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(rx + x1), Inches(top + y1),
                                    Inches(rx + x2), Inches(top + y2))
        ln.line.color.rgb = RGBColor(0x9F, 0xB4, 0xB8)
        ln.line.width = Pt(2)
    for i, (nx, ny) in enumerate(nodes):
        rect(s, rx + nx - 0.15, top + ny - 0.15, 0.3, 0.3, (TEAL, SEAFOAM, MINT)[i % 3],
             shape=MSO_SHAPE.OVAL)
    # the bridge
    ax, aw = M + cw + 0.3, W - 2 * M - 2 * cw - 0.6
    ar = s.shapes.add_shape(MSO_SHAPE.RIGHT_ARROW, Inches(ax), Inches(top + 0.45), Inches(aw),
                            Inches(1.15))
    ar.fill.solid()
    ar.fill.fore_color.rgb = TEAL
    ar.line.fill.background()
    ar.shadow.inherit = False
    atf = ar.text_frame
    atf.vertical_anchor = MSO_ANCHOR.MIDDLE
    para(atf, "PrGR + prFBA", size=24, bold=True, color=WHITE, font=HEAD, align=PP_ALIGN.CENTER,
         first=True, space_after=0)
    tf = textbox(s, ax, top + 1.72, aw, 0.6)
    para(tf, "PrGR: ASV → probabilistic genome", size=15, bold=True, color=INK,
         align=PP_ALIGN.CENTER, first=True, space_after=2)
    para(tf, "prFBA: simulates its model, weighted by p", size=15, color=MUTED,
         align=PP_ALIGN.CENTER, space_after=0)
    # the usual fix, and its costs
    mag = rect(s, ax + 0.35, top + ch - 0.46, aw - 0.7, 0.46, WHITE, line=MUTED, adj=0.5)
    mtf = mag.text_frame
    mtf.margin_top = mtf.margin_bottom = 0
    mtf.vertical_anchor = MSO_ANCHOR.MIDDLE
    para(mtf, "vs MAGs: incomplete, costly, abundant-biased", size=12.5, color=MUTED,
         align=PP_ALIGN.CENTER, first=True, space_after=0)
    # the scale of this work
    sy, sw, sg_ = top + ch + 0.5, (W - 2 * M - 3 * 0.3) / 4, 0.3
    n_raw, n_amp = D["bvbrc_raw"], D["tax"]["_meta"]["n_total"]
    for i, (v, lab, col) in enumerate([
            (f"{n_raw / 1e6:.2f}M", "BV-BRC 16S records", TEAL),
            (f"{n_amp:,}", "benchmark amplicons", TEAL),
            (f"{D100_BUILT:,}", "probabilistic genomes (depth 100)", TEAL),
            (f"{len(D['tax']['regions'])}", "16S regions", TEAL)]):
        stat(s, M + i * (sw + sg_), sy, sw, v, lab, color=col, h=1.4)
    notes(s, "Amplicon surveys capture more species per unit of DNA than shotgun sequencing, but "
             "a 16S read carries no genes: 16S tells you who is present, but GEM modeling "
             "needs gene content; MAGs are incomplete, expensive, and biased to "
             "abundant members; amplicons are cheap but functionally mute. Two steps bridge the gap. "
             "PrGR, probabilistic genome reconstruction, aligns each ASV to the reference "
             "genomes, keeps the best ones, lets the query's relatives vote on which genes it "
             "carries, and gives every function a probability. prFBA, probabilistic flux balance "
             "analysis, simulates the metabolic model built from that genome with those "
             "probabilities in its objective. The uncertainty in mapping an amplicon to a genome "
             f"is real information, so it is kept instead of discarded. The reference set is the BV-BRC 16S pull "
             f"of {n_raw:,} records, collapsed to {D['aln_ms']['n_unique_refs']:,} unique "
             f"sequences of at least 200 bp. The benchmark behind most of this deck is "
             f"{n_amp:,} in-silico amplicons from {len(D['sel3']['original']):,} genomes, in "
             f"{len(D['tax']['regions'])} regions of the 16S gene, and the depth-100 deployment build "
             f"made {D100_BUILT:,} probabilistic genomes from {D100_ASVS:,} real ASVs, in KBase since "
             f"{KBASE_D100['first']} and, in the launched form (consensus vote, E3 "
             f"probabilities), since {KBASE_D100['date_vote']}, beside the 20-hit build of "
             f"{KBASE_BUILT:,} in the same workspace.")
    return s


def s03_pipeline(prs, D):
    s = blank(prs)
    p = D["aln_ms"]["params"]
    pk, k2 = p["prefilter_k"], p["k2"]
    title(s, "Five auditable steps from amplicon to model",
          sub="Every selection traces back to a published identity threshold")
    steps = [("Amplicon", "ASV or in-silico PCR"),
             ("Alignment", f"{pk} → {k2}-hit record"),
             ("Selection", "exact ties, per species"),
             ("Probabilistic genome", "relatives vote, E3 prices"),
             ("prFBA", "p-weighted simulation")]
    x, y, w, h, gap = M, 2.55, W - 2 * M, 1.6, 0.42
    flow(s, x, y, w, h, steps, size=16, gap=gap)
    bw = (w - gap * (len(steps) - 1)) / len(steps)
    for i in range(len(steps)):
        d = rect(s, x + i * (bw + gap) + bw / 2 - 0.27, y - 0.27, 0.54, 0.54, TEAL,
                 shape=MSO_SHAPE.OVAL, line=WHITE)
        dtf = d.text_frame
        dtf.margin_left = dtf.margin_right = dtf.margin_top = dtf.margin_bottom = 0
        dtf.vertical_anchor = MSO_ANCHOR.MIDDLE
        para(dtf, str(i + 1), size=16, bold=True, color=WHITE, font=HEAD,
             align=PP_ALIGN.CENTER, first=True, space_after=0)
    # which steps are PrGR (sequence to genome) and which prFBA (simulation)
    for i0, i1, col, lab in ((1, 3, TEAL, "PrGR: probabilistic genome reconstruction"),
                             (4, 4, AMBER, "prFBA: simulation")):
        bx, bwid = x + i0 * (bw + gap), (i1 - i0 + 1) * (bw + gap) - gap
        rect(s, bx, y + h + 0.22, bwid, 0.07, col, shape=MSO_SHAPE.RECTANGLE)
        btf = textbox(s, bx, y + h + 0.36, bwid, 0.35)
        para(btf, lab, size=15, bold=True, color=TEAL if col == TEAL else AMBER_TXT,
             align=PP_ALIGN.CENTER, first=True, space_after=0)
    tf = takeaway(s, "Every hit carries its disposition and reason", M, y + h + 1.15, W - 2 * M)
    tf.paragraphs[0].alignment = PP_ALIGN.CENTER
    footer(s, "align_hits.py → select_references.py → build_synthetic_genomes.py → KBase")
    notes(s, "Each amplicon, a real ASV or an in-silico PCR product in the benchmarks, is "
             f"aligned in three stages: an edlib edit-distance prefilter keeps the {pk} closest "
             f"of {D['aln_ms']['n_unique_refs']:,} references, Smith-Waterman scores them, and an "
             f"exact Biopython rescore emits a {k2}-hit record. Selection keeps every reference "
             "tied at the best identity, collapses them to one genome per species, and abstains "
             "below the family floor of 0.865 identity. The selected references give the query its "
             "taxonomy and decide whether it is answered at all. Its gene content, since "
             f"{VOTE_DEFAULT_ISO}, is a weighted vote of its relatives (every gene family that a "
             "weighted majority of the first 100 qualifying hits carries; on 2026-12-23 it was "
             "decided to count function strings instead of families, which the released code does "
             "not do yet), and E3 gives each "
             "function its probability. Until then the genome was the union of the selected "
             "references; its weight was k/n until E3 replaced it (two or more genomes on "
             "2026-11-12, one genome on 2026-12-17). Those three steps are PrGR, probabilistic genome "
             "reconstruction. prFBA is the last step only: flux balance analysis with those "
             "probabilities in its objective. The pipeline is hardware-adaptive: the prefilter runs "
             "identically everywhere and only the scoring backend changes (the CUDA kernel, or "
             "Biopython on CPU), so outputs are comparable across machines. Every hit carries "
             "its disposition and the reason for it in a JSON audit, so a selection can be "
             "checked rather than trusted, and every threshold it applies is a published one.")
    return s


def s04_alignment(prs, D):
    s = blank(prs)
    ms, gs, emb = D["aln_ms"], D["aln_gpu"], D["aln_emb"]
    p, rs = ms["params"], ms["run_stats"]
    pk, k2, gc = p["prefilter_k"], p["k2"], p["gpu_cand"]
    nre = max(gc, k2)                 # the aligner rescores the larger of the two
    full = nre >= pk                  # this run rescored its whole shortlist
    title(s, f"Exact alignment against all {ms['n_unique_refs']:,} references",
          sub=f"A {k2}-hit record: the GPU ranks a {pk}-candidate shortlist, Biopython "
              f"aligns the top {k2}" if full else
              f"A {k2}-hit record from a {pk}-candidate shortlist, best {nre} rescored")
    flow(s, M, BODY_TOP + 0.1, W - 2 * M, 1.3, [
        ("edlib prefilter", f"{ms['n_unique_refs']:,} → top {pk}"),
        ("GPU Smith-Waterman", f"ranks all {pk}" if full else f"keeps best {gc}"),
        ("Biopython alignment", f"top {k2}: identity, coordinates" if full else
         f"{nre} rescored → {k2} kept")], size=16)
    tot = ms["wall_seconds_total"]
    e_s, g_s = rs["wall_seconds_edlib_prefilter"], rs["wall_seconds_gpu_score"]
    now_s = e_s + g_s + STAGE3_S[1]   # stage 3 as it runs now, timed on the same records
    if full:
        cats = ["edlib prefilter", "GPU Smith-Waterman", "Biopython"]
        old = [e_s / 3600, g_s / 3600, STAGE3_S[0] / 3600]
        new = [e_s / 3600, g_s / 3600, STAGE3_S[1] / 3600]
        ch = _bar_chart(s, XL_CHART_TYPE.BAR_CLUSTERED, M, 3.35, 6.9, 3.3, cats[::-1],
                        [(f"re-score all {pk}, then align", old[::-1]),
                         (f"align the GPU's top {k2} (now)", new[::-1])],
                        colors=[RGBColor(0xA7, 0xB8, 0xBC), TEAL], fmt='0.0" h"', vmin=0,
                        vmax=6.0, gap=45)
        chart_title(ch, f"Hours per stage, depth-{k2} records")
    else:
        stages = [("edlib prefilter", e_s), ("GPU Smith-Waterman", g_s),
                  ("Biopython rescore", rs["wall_seconds_biopython_rescore"])]
        ch = hbar(s, M, 3.35, 6.9, 3.3, [c for c, _ in stages], [v / tot for _, v in stages],
                  colors=[TEAL, SEAFOAM, SEAFOAM], fmt="0%", vmin=0, vmax=1, gap=45)
        chart_title(ch, "Share of wall time, by stage")
    gpu = gs["gpu"].replace("NVIDIA GeForce ", "")
    sx, sw = 7.85, (W - M - 7.85 - 0.3) / 2
    for i, (v, lab, col) in enumerate([
            (f"{gs['exhaustive_gcups']}", f"GCUPS on one {gpu}", TEAL),
            (f"{gs['speedup_vs_cpu_exhaustive']}×", "faster than CPU Biopython", TEAL),
            ((f"{BITEXACT_HITS / 1e6:.1f}M", "depth-100 hits bit-exact to Biopython", SEA_TXT)
             if full else (gs["correctness_exact_match"], "control pairs bit-exact", SEA_TXT)),
            ((f"{now_s / 3600:.1f} h", f"for {ms['n_asvs']:,} unique amplicons, as run now",
              SEA_TXT) if full else
             (ALIGN_STAT[0], f"for {ms['n_asvs']:,} unique amplicons", SEA_TXT))]):
        stat(s, sx + (i % 2) * (sw + 0.3), 3.4 + (i // 2) * 1.72, sw, v, lab, color=col,
             h=1.42)
    sc = gs["scoring"]
    sgn = lambda v: f"{v:+d}".replace("-", "−")   # noqa: E731
    footer(s, f"Same scoring on every backend: match {sgn(sc['match'])} / mismatch "
              f"{sgn(sc['mismatch'])} / gap {sgn(sc['gap_open'])}, {sgn(sc['gap_extend'])}")
    pct = lambda k: 100 * rs[k] / tot                   # noqa: E731
    stage3 = (f". Since 2026-10-27 nothing is re-scored: the GPU score is bit-exact to "
              f"Biopython's on all {BITEXACT_HITS:,} hits of the depth-{k2} records, so the "
              "GPU ranks the shortlist, under the order the re-score itself used (score, then "
              f"edit distance, then reference index), and Biopython only aligns the top {k2}, "
              "because the score-only kernel cannot give identity, aligned length or "
              "coordinates. Each alignment's score is checked against the GPU's, with a "
              "re-score of the best 200 as the fallback. Ranked this way the stage reproduces "
              f"all {ms['n_asvs']:,} records of the depth-{k2} run byte for byte, with no "
              f"fallback, in {STAGE3_S[1]:,} s instead of {STAGE3_S[0]:,} s on 40 workers: "
              f"that run re-scored all {pk} candidates (about {RESCORE_MS[0]:.1f} ms each) "
              f"before aligning {k2} (about {RESCORE_MS[1]:.0f} ms each), which made the "
              f"Biopython stage {pct('wall_seconds_biopython_rescore'):.0f}% of its wall time; "
              "about three fifths of that stage's growth from depth 20 was the re-score. "
              f"Summed over its stages, the pipeline as it runs now takes about "
              f"{now_s / 3600:.1f} h for these amplicons, against {tot / 3600:.1f} h."
              if full else
              f"; it rescores the {nre} best GPU candidates and keeps {k2}.")
    notes(s, f"Stage 1 scans all {ms['n_unique_refs']:,} unique references with edlib in infix "
             f"mode and keeps the {pk} closest per amplicon; it runs identically on every "
             f"machine and took {pct('wall_seconds_edlib_prefilter'):.0f}% of the "
             f"{ALIGN_STAT[0]} that the depth-{k2} run needed for {ms['n_asvs']:,} unique "
             "amplicons. Stage 2 scores the shortlist with the GPU Smith-Waterman kernel, "
             f"which on an exhaustive sweep reached {gs['exhaustive_gcups']} GCUPS on one "
             f"{gpu}, {gs['speedup_vs_cpu_exhaustive']} times a 60-process Biopython CPU "
             f"baseline, and is bit-exact to Biopython on {gs['correctness_exact_match']} "
             "control pairs. Stage 3 re-aligns candidates with Biopython to recover identity "
             "and coverage" + stage3 + " Retrieval is exact rather than approximate because a "
             "nucleotide-transformer embedding put the true best hit first only "
             f"{emb['top1_correct_pct']['cosine']}% of the time, against "
             f"{emb['top1_correct_pct']['kmer8']}% for a k-mer retriever, and random 16S pairs "
             f"already average cosine {D['aln_cos']:.2f}. The CUDA kernel is now the standalone "
             "gpusw package, reusable outside this project.")
    return s


def s05_selection(prs, D):
    s = blank(prs)
    k2 = D["sr_k2"]                   # the depth of the self-recovery files read below
    title(s, "Selection keeps the ambiguity it finds",
          sub="Exact ties pick the references, the taxonomy and who abstains")
    regions = ["FullLength16S", "V1-V2", "V1-V3", "V3-V4", "V4", "V4-V5", "V4-V5_944R",
               "V7-V9"]
    L, U = D["sr_leg"]["per_region"], D["sr_uni"]["per_region"]
    takeaway(s, f"Source kept, when it is in its {k2}-hit record", M, BODY_TOP + 0.05,
             W - 2 * M)
    ch = vbar(s, M, BODY_TOP + 0.45, W - 2 * M, 3.5, [REG_LABEL[r] for r in regions],
              [("Legacy (ordered) reducer", [L[r]["selected_given_top20"] for r in regions]),
               ("Exact ties (PrGR's selector)", [U[r]["selected_given_top20"] for r in regions])],
              colors=[MUTED, TEAL], fmt="0.0%", vmin=0, vmax=1.12, gap=70)
    ch.value_axis.major_unit = 0.25
    ch.value_axis.tick_labels.number_format = "0%"
    ch.value_axis.tick_labels.number_format_is_linked = False
    # the identity ladder that sets the call
    ly, lh = 5.95, 0.62
    para(textbox(s, M, ly - 0.36, W - 2 * M, 0.3), "Best-hit identity sets the call",
         size=12, color=MUTED, first=True, space_after=0)
    bands = [("< 0.865  abstain", RGBColor(0xFB, 0xE9, 0xD2), AMBER_TXT, 2.6),
             ("≥ 0.865  family", RGBColor(0xD5, 0xEC, 0xEC), INK, 3.0),
             ("≥ 0.945  genus", SEAFOAM, INK, 3.0),
             ("≥ 0.987  species", TEAL, WHITE, W - 2 * M - 8.6)]
    x = M
    for lab, fill, col, bw in bands:
        b = rect(s, x, ly, bw - 0.06, lh, fill, adj=0.12)
        btf = b.text_frame
        btf.margin_top = btf.margin_bottom = 0
        btf.vertical_anchor = MSO_ANCHOR.MIDDLE
        para(btf, lab, size=14, bold=True, color=col, align=PP_ALIGN.CENTER, first=True,
             space_after=0)
        x += bw
    n_in = U["ALL"]["self_in_top20"]
    footer(s, f"Original panel · self-inclusion · {k2}-hit records · {n_in:,} amplicons whose "
              "record holds the source or its taxon")
    prec = {}                          # V4 self-inclusion gene-capture precision, both rules
    for t, tree in (("u", "region_validation_d100"), ("l", "region_validation_d100_legacy")):
        with open(os.path.join(REPO, tree, "data", "gene_capture_by_region.json")) as fh:
            prec[t] = json.load(fh)["regions"]["V4"]["include"]["macro"]["precision"]["value"]
    nf = D["sr_uni"]["n_failures"]
    dedup = (f"; every one of the union's {nf:,} misses is species de-duplication keeping a "
             "conspecific assembly" if D["sr_uni"]["failure_terminal_stage_overall"]
             == {"species_dedup": nf} else f"; the union misses it {nf:,} times")
    notes(s, "Each amplicon is first classified by its best-hit identity against the "
             "Yarza/Stackebrandt bands (species 0.987, genus 0.945, family 0.865); below the "
             "family floor it abstains with a taxonomy-only record, so no false metabolism is "
             "injected, and a reliability gate drops hits with coverage under 0.90 or an "
             "SW-edlib identity discordance above 0.02. The exact-tie selector keeps every "
             "reference tied at the best identity, then one genome per BV-BRC species (the "
             "highest-identity assembly, the gene-richest on a further tie), so a densely "
             "sequenced species cannot flood the union, and gene count never changes the "
             "taxonomic call; the first survivor, the anchor, makes that call. On the original "
             f"panel with {k2}-hit records the union keeps the source genome for "
             f"{U['ALL']['selected_given_top20']:.1%} of the {n_in:,} amplicons whose record "
             "holds it or a same-taxon assembly "
             f"({U['FullLength16S']['selected_given_top20']:.1%} on full-length 16S), against "
             f"{L['ALL']['selected_given_top20']:.1%} for the earlier legacy (ordered) reducer, "
             f"whose order-dependent stages discarded it {D['sr_leg']['n_failures']:,} times"
             + dedup + ". Keeping ties has a cost with the source present: a "
             f"{k2}-hit record lets the union grow, and V4 gene-capture precision falls to "
             f"{prec['u']:.3f} against {prec['l']:.3f} for the legacy reducer. "
             + rule_choice_sentence(D) + "Tie sets can "
             f"also outgrow the record: for {TIE_SAT_D100[0]} of {TIE_SAT_D100[1]:,} distinct "
             f"sequences all 100 retained hits are tied at the best score (median "
             f"{TIE_SAT_D100[2]} species), and for {TIE_ALL500} the whole 500-candidate "
             "shortlist is tied, so their probabilities come from a truncated sample of the "
             "co-optimal genomes.")
    return s


def rule_choice_sentence(D):
    """Why the exact-tie rule was chosen over the legacy reducer, for s05's notes (the slide of
    2026-10-27 that argued it, s14b_rule, is retired since 2026-12-22)."""
    c = D["cmpd"]["d100"]["by_region"]["ec"]["all"]["all"]
    g = {r: c[k]["population"]["f1"]["value"] - c["picrust2"]["population"]["f1"]["value"]
         for r, k in (("union", "prfba_exclude"), ("legacy", "prfba_exclude_legacy"))}
    folds = [f for blk in (D["kg"], D["kf"]) for k, f in blk["nested_cv"].items()
             if k.startswith("fold_")]
    wins = sum(f["inner_winner"] == "legacy" for f in folds)
    marg = [f["inner_f1"]["legacy"] - f["inner_f1"]["exact_tie"] for f in folds]
    ci = {r: f"{sg(lo, 4)} to {sg(hi, 4)}" for r, (_, lo, hi) in D["gapci"].items()}
    return (
        "On 2026-10-27 the exact-tie rule was chosen for the whole paper, because it keeps the "
        "source when the source is there; the legacy reducer stays a user option. The choice has "
        "a small cost: in the as-shipped comparison the population EC F1 gap to PICRUSt2 is "
        f"{sg(g['union'])} under exact ties (95% CI {ci['union']}) and {sg(g['legacy'])} under the "
        f"legacy reducer ({ci['legacy']}), and on the controlled benchmark legacy won {wins} of "
        f"{len(folds)} folds, by {rd(min(marg))} to {rd(max(marg))} F1, far below the 0.02 that "
        f"counts as meaningful. Since {VOTE_DEFAULT_ISO} the selected set no longer decides gene "
        "content: the relatives' vote does (next slide). Exact ties still choose the references, "
        "the taxonomy and the abstentions. The benchmark slides that say 'exact-tie union' score "
        "that union as gene content, the default until then. ")


def s06_synthetic(prs, D):
    s = blank(prs)
    title(s, "Relatives vote in the genes; E3 prices them",
          sub="An invented example: three relatives of the query, four gene families")
    # a worked example: weights fall with identity; a family is kept at a weighted share >= 0.5
    wts = (0.45, 0.35, 0.20)
    has = [(1, 1, 0, 1), (1, 1, 1, 0), (1, 0, 1, 0)]
    q = [sum(w * r[c] for w, r in zip(wts, has)) for c in range(4)]
    keep = [v >= 0.5 for v in q]
    if keep != [True, True, True, False] or has[0][2] or not has[0][3]:
        raise SystemExit("s06_synthetic: the worked example no longer shows both directions")
    n = len(has)
    x0, y0, cs, cg, lw = 2.55, 1.95, 0.85, 0.14, 1.8

    def cell(x, y, w, fill, text="", col=WHITE, size=15, bold=True):
        c = rect(s, x, y, w, cs, fill, adj=0.14)
        tf = c.text_frame
        tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
        tf.vertical_anchor = MSO_ANCHOR.MIDDLE
        if text:
            para(tf, text, size=size, bold=bold, color=col, align=PP_ALIGN.CENTER, first=True,
                 space_after=0)
        return c

    for r, row in enumerate(has):
        y = y0 + r * (cs + cg)
        cell(x0 - lw - 0.15, y, lw, LIGHT, f"relative {r + 1}: w = {wts[r]:.2f}", col=INK,
             size=13)
        for c, v in enumerate(row):
            cell(x0 + c * (cs + cg), y, cs, TEAL if v else LIGHT, "ABCD"[c] if v else "")
    yp = y0 + n * (cs + cg) + 0.38
    rule = s.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(x0 - lw - 0.15), Inches(yp - 0.24),
                              Inches(lw + 0.15 + 4 * cs + 3 * cg), Inches(0.03))
    rule.fill.solid()
    rule.fill.fore_color.rgb = MUTED
    rule.line.fill.background()
    rule.shadow.inherit = False
    cell(x0 - lw - 0.15, yp, lw, DEEP, "share q", size=14)
    for c, v in enumerate(q):
        cell(x0 + c * (cs + cg), yp, cs, SEAFOAM if keep[c] else RGBColor(0xFB, 0xE9, 0xD2),
             f"{v:.2f}" + ("" if keep[c] else " ✗"), size=14, col=INK if keep[c] else AMBER_TXT)
    # the rule, the deposit and where the probability goes
    rx, rw = 7.0, W - M - 7.0
    fc = rect(s, rx, 1.95, rw, 1.55, DEEP)
    ftf = fc.text_frame
    ftf.margin_left = ftf.margin_right = Inches(0.25)
    ftf.vertical_anchor = MSO_ANCHOR.MIDDLE
    para(ftf, "Keep q ≥ 0.5, then price by E3", size=24, bold=True, color=WHITE, font=HEAD,
         first=True, space_after=4)
    para(ftf, "q = identity-weighted share of relatives carrying the gene family", size=13,
         color=MINT, space_after=2)
    para(ftf, "E3 = that share per function, pulled to its taxonomic family's mean", size=13,
         color=MINT, space_after=0)
    sw = (rw - 0.3) / 2
    kb = KBASE_D100["codif"]
    stat(s, rx, 3.8, sw, f"{kb['n']:,}", "probabilistic genomes, codiffusion build", h=1.45)
    stat(s, rx + sw + 0.3, 3.8, sw, f"{D100_ABSTAIN}", f"of {D100_ASVS:,} ASVs abstained",
         color=AMBER_TXT, h=1.45)
    takeaway(s, "Reaction weight = max over its genes", rx, 5.55, rw)
    footer(s, f"Launched form, in KBase since {KBASE_D100['date_vote']} · decided 23 Dec, not yet in "
              "the code: count function strings instead of gene families")
    notes(s, (
        "What a probabilistic genome holds. The query's relatives are the first 100 hits that "
        "pass the reliability gate and the 0.865 family floor, one per species, each weighted by "
        "exp(−(id₁ − id)/0.02), so a relative 2 points of identity below the best counts about a "
        "third as much. For every BV-BRC gene family (PGFam), q is the weighted share of "
        "relatives that carry it, and the family enters the genome when q ≥ 0.5. The example is "
        "made up to show both directions: family C enters although the closest relative lacks "
        "it, and family D stays out although only the closest relative has it. Each family then "
        "brings the function names of its carrier's genes, and functions that the selected "
        "references carry only on genes without a family are added unvoted. On 2026-12-23 it was "
        "decided that the vote will count function strings instead of families (the function-string "
        "slide of the vote's section); the code's default vote does so since 2026-12-30, and of the two "
        "deployments' function-string builds of 2026-12-24 only one is uploaded. When two or more references are selected, E3 "
        "gives every function its probability (a single reference gives p = 1 again since 2026-12-30): the identity-weighted share of "
        "the hit list that carries it, shrunk toward its prevalence in the query's taxonomic "
        "family. Each function enters the ModelSEED draft as a "
        "gene-associated reaction, the reaction takes the largest probability among its genes, "
        "and prFBA penalizes flux through low-probability reactions; the probability never gates "
        "or removes a reaction. "
        f"Until {VOTE_DEFAULT_ISO} the genome was instead the union of the selected references' "
        "functions. Its weight was p = k/n, the share of the n selected genomes that carry a "
        "function, until E3 replaced it: on 2026-11-12 for two or more selected genomes, on "
        "2026-12-17 for one. The next slides test k/n and show why it was replaced. "
        f"The depth-100 codiffusion build made {kb['n']:,} probabilistic genomes from "
        f"{D100_ASVS:,} real ASVs, and {D100_ABSTAIN} abstained rather than guess. The "
        f"launched form has been in KBase since {KBASE_D100['date_vote']}, as version 3 of the same "
        "objects; the earlier GenomeSets keep the union builds, beside the 20-hit build "
        f"({KBASE_BUILT:,} genomes, {KBASE_ABSTAIN} abstaining). So is the "
        f"{KBASE_D100['emilykin']['asvs']:,}-ASV EmilyKin build "
        f"({KBASE_D100['emilykin']['n']:,} genomes); none of the uploads failed "
        "(deployment_d100/README.md). Each genome ships with provenance: git commit, input hashes, "
        "per-stage parameters, and the abstention reason when no model was built. Going from 20 "
        f"to 100 hits barely moved the built and abstained counts but changed the reference "
        f"sets: of the {KBASE_BUILT:,} ASVs answered by both builds, {D100_SET_CHANGES[0]} have a "
        f"different set and {D100_SET_CHANGES[1]} a larger one. Whole genomes take the same "
        "path: a MAG enters selection through skani average nucleotide identity instead of 16S "
        "identity, with thresholds recalibrated for genomes; the MAG arm has its own slides "
        "later, and the MAG pipeline's genomes still use the union."))
    return s


def panel_content_sentence(D):
    """What gene content the panel benchmark scores, for its slides' notes."""
    g = D["upd"]["launch"]
    o = g["overall"]
    return (
        "Gene content on this panel is the exact-tie union's, the default until "
        f"{VOTE_DEFAULT_ISO}; taxonomy and abstention are the selector's either way. With the "
        f"consensus vote instead, on the same amplicons with the source removed, gene-family F1 "
        f"rises from {rd(o['f1_union'])} to {rd(o['f1_vote'])} and recall falls from "
        f"{rd(o['recall_union'])} to {rd(o['recall_vote'])} (the vote's launch gate, its own slide).")


def s07_validation(prs, D):
    s = blank(prs)
    title(s, "Without the source, family transfers best",
          sub="Every amplicon's true genome and gene set are known")
    tax, meta = D["tax"]["regions"], D["tax"]["_meta"]
    cap = D["cap"]["_meta"]["headline_macro_recall_pct"]
    regs = list(tax)
    rule = "legacy reducer" if meta["select_mode"] == "legacy" else "exact-tie union"
    acc = lambda m, rank: [                                                            # noqa: E731
        tax[r]["anchor"][m]["all"]["all"]["per_rank"][rank]["correct"] for r in regs]
    rng = lambda v, d=2: f"{rd(min(v), d)}–{rd(max(v), d)}"                           # noqa: E731
    pct = lambda m: rng([v / 100 for v in cap[m].values()])                             # noqa: E731
    prose = lambda r: "full-length 16S" if r == "FullLength16S" else REG_LABEL[r]      # noqa: E731
    sel = json.load(open(os.path.join(AMP_RV, "data", "selection_10k.json")))
    flow(s, M, BODY_TOP, W - 2 * M, 0.82, [
        (f"{len(sel['genomes']):,} genomes", "taxonomy-stratified"),
        ("In-silico PCR", f"{len(regs)} regions"),
        (f"{meta['n_total']:,} amplicons", "unaltered pipeline"),
        ("Score vs truth", "NCBI lineage, PGFams")], size=15)
    # the grid sits on the flow's columns: labels under step 1, values under steps 2-4
    fg = 0.42
    fb = (W - 2 * M - 3 * fg) / 4
    y0, rh, gap, lw, cw = BODY_TOP + 1.7, 1.35, 0.2, fb, fb
    cx = [M + (j + 1) * (fb + fg) for j in range(3)]
    for x, head in zip(cx, ("Genus accuracy", "Gene capture", "Family accuracy")):
        chip = rect(s, x, y0 - 0.5, cw, 0.38, TEAL)
        tf = chip.text_frame
        tf.margin_top = tf.margin_bottom = 0
        tf.vertical_anchor = MSO_ANCHOR.MIDDLE
        para(tf, head, size=14, bold=True, color=WHITE, align=PP_ALIGN.CENTER, first=True,
             space_after=0)
    for i, (head, sub, col, mode) in enumerate((
            ("Source present", None, TEAL, "include"),
            ("Source removed", "among answered", AMBER_TXT, "exclude_0.987"))):
        y = y0 + i * (rh + gap)
        lab = rect(s, M, y, lw, rh, LIGHT)
        tf = lab.text_frame
        tf.margin_left = tf.margin_right = Inches(0.18)
        tf.vertical_anchor = MSO_ANCHOR.MIDDLE
        para(tf, head, size=19, bold=True, color=col, font=HEAD, first=True,
             space_after=2 if sub else 0)
        if sub:
            para(tf, sub, size=13, color=MUTED, space_after=0)
        for x, v in zip(cx, (rng(acc(mode, "Genus")), pct(mode), rng(acc(mode, "Family")))):
            card = stat(s, x, y, cw, v, "", color=col, h=rh, vsize=32)
            lbl = card.text_frame.paragraphs[1]._p          # value only: the column chip names it
            lbl.getparent().remove(lbl)
            card.text_frame.paragraphs[0].alignment = PP_ALIGN.CENTER
    mc = D["mcn"]["by"]["anchor|Genus|exclude_0.987"]["pairs"]
    ns = [p for p in mc if not p["significant"]]
    lo = D["upd"]["launch"]["overall"]
    tf = takeaway(s, f"With the vote, since {VOTE_DEFAULT}: recall {rd(lo['recall_vote'], 2)}, F1 "
                     f"{rd(lo['f1_vote'], 2)} (union: {rd(lo['recall_union'], 2)}, "
                     f"{rd(lo['f1_union'], 2)})", M, BODY_TOP + 4.83, W - 2 * M, h=0.45, size=17)
    tf.paragraphs[0].alignment = PP_ALIGN.CENTER
    footer(s, f"Taxonomy: the top reference's name · gene content: {rule}, until {VOTE_DEFAULT} · "
              f"{DEPTH}-hit records · gene capture = macro recall")
    fam_gap = [f - g for f, g in zip(acc("exclude_0.987", "Family"), acc("exclude_0.987", "Genus"))]
    hp = [p["p_holm"] for p in ns]
    notes(s, (
        f"The in-silico validation runs the unaltered pipeline on amplicons whose true genome "
        f"and gene set are known: {len(sel['genomes']):,} taxonomy-stratified BV-BRC genomes "
        f"(deterministic, seed {sel['meta']['seed']}), in-silico PCR for {len(regs)} regions from "
        f"V1–V2 to V7–V9 with full-length 16S as the positive control, {meta['n_total']:,} "
        "amplicons in all. Each amplicon is scored two ways from one run: self-inclusion leaves "
        "the source organism in the database, the realistic upper bound, while self-exclusion "
        "removes the source genome, its taxon and every hit at identity 0.987 or above, then "
        "re-selects, as if the organism were novel. Taxonomic accuracy is scored against the "
        "NCBI lineage and gene capture (macro recall) against the source genome's PGFam set. "
        f"With the source present, genus accuracy is {rng(acc('include', 'Genus'))}, family "
        f"{rng(acc('include', 'Family'))} and gene capture {pct('include')} (macro recall) "
        "across the regions; "
        "with it removed, among amplicons that still answer, genus accuracy is "
        f"{rng(acc('exclude_0.987', 'Genus'))}, gene capture {pct('exclude_0.987')} and family "
        f"accuracy {rng(acc('exclude_0.987', 'Family'))}, {rd(100 * min(fam_gap), 0)}–"
        f"{rd(100 * max(fam_gap), 0)} points above genus: family-level metabolism transfers "
        "even for novel organisms, and genus is where short amplicons pay. The whole-population "
        "figures, which count every non-answer as a miss, are on the denominators slide. The "
        f"paired McNemar test (Holm across {len(mc)} pairs) finds genus accuracy different in "
        f"{len(mc) - len(ns)} of {len(mc)} region pairs; the {len(ns)} that do not differ are "
        + ", ".join(("and " if k and k == len(ns) - 1 else "")
                    + f"{prose(p['region_a'])} against {prose(p['region_b'])}"
                    for k, p in enumerate(ns))
        + (f" (Holm p {rd(min(hp), 2)}–{rd(max(hp), 2)})" if hp else "") + ". "
        f"Every figure uses the {rule} on {DEPTH}-hit records, the basis of the manuscript's "
        "tab:main (taxacc_region_summary.json, gene_capture_by_region.json and "
        "mcnemar_regions.json). " + panel_content_sentence(D)))
    return s


def s08_regions(prs, D):
    s = blank(prs)
    title(s, "Region costs genus calls more than gene capture",
          sub="Loss when the source organism is removed, compared with full-length 16S")
    tax, meta = D["tax"]["regions"], D["tax"]["_meta"]
    cap = D["cap"]["_meta"]["headline_macro_recall_pct"]
    rule = "legacy reducer" if meta["select_mode"] == "legacy" else "exact-tie union"
    regs = list(tax)
    v1 = [r for r in regs if r == "FullLength16S" or r.startswith("V1")]
    v3 = [r for r in regs if r not in v1]
    order = v1 + v3
    gen = lambda r, m: (                                                               # noqa: E731
        tax[r]["anchor"][m]["all"]["all"]["per_rank"]["Genus"]["correct"])
    g_lost = [100 * (gen(r, "include") - gen(r, "exclude_0.987")) for r in order]
    c_lost = [cap["include"][r] - cap["exclude_0.987"][r] for r in order]
    # the extra loss of each short region over full-length 16S (order[0]): the spread is the point
    if order[0] != "FullLength16S":
        raise SystemExit("s08_regions: full-length 16S is no longer first")
    sh = v1[1:]                                             # the V1-anchored short regions
    dg, dc = ([v - lost[0] for v in lost[1:]] for lost in (g_lost, c_lost))
    fmt = '+0.0;"−"0.0;0.0'
    series = [("Genus accuracy", dg), ("Gene capture", dc)]
    ch = vbar(s, M, BODY_TOP + 0.62, W - 2 * M, 4.5, [REG_LABEL[r] for r in order[1:]], series,
              fmt=fmt, vmin=-4, vmax=6, colors=[AMBER, TEAL])
    # group the regions by where the amplicon starts: the split is V1-anchored vs V3 onward
    cd = CategoryChartData(number_format=fmt)
    for grp, rs in (("V1-anchored", sh), ("V3 onward", v3)):
        c = cd.add_category(grp)
        for r in rs:
            c.add_sub_category(REG_LABEL[r])
    for name, vals in series:
        cd.add_series(name, vals, number_format=fmt)
    ch.replace_data(cd)
    from pptx.enum.chart import XL_TICK_LABEL_POSITION
    ch.category_axis.tick_label_position = XL_TICK_LABEL_POSITION.LOW
    for sr in ch.series:
        sr.invert_if_negative = False
    chart_title(ch, "Points lost beyond full-length 16S's loss (negative: less)")
    gv1, gv3 = g_lost[:len(v1)], g_lost[len(v1):]
    r0 = lambda v: f"{rd(min(v), 0)}–{rd(max(v), 0)}"                                  # noqa: E731
    prose = lambda r: "full-length 16S" if r == "FullLength16S" else REG_LABEL[r]      # noqa: E731
    g3, c3 = dg[len(sh):], dc[len(sh):]
    if not (min(gv3) > max(gv1) and min(g3) > max(c3) > min(c3) > 0):
        raise SystemExit("s08_regions: the takeaway no longer holds")
    takeaway(s, f"From V3 on, genus loses {r0(g3)} more points, gene capture {r0(c3)}",
             M, BODY_TOP, W - 2 * M, h=0.5)
    footer(s, f"Full-length 16S loses {rd(g_lost[0], 0)} (genus) and {rd(c_lost[0], 0)} (gene "
              f"capture) points · among amplicons that answer · gene content: {rule}, until "
              f"{VOTE_DEFAULT}")
    ex = [gen(r, "exclude_0.987") for r in order]
    notes(s, (
        "How much a measure falls when the source organism is removed: "
        "genus accuracy in points (self-inclusion minus self-exclusion, among amplicons that "
        "answer) and gene capture (macro recall) in percentage points. The bars show each short "
        f"region's loss minus that of full-length 16S, which loses {rd(g_lost[0], 1)} points of "
        f"genus accuracy and {rd(c_lost[0], 1)} of gene capture. In full, gene capture loses "
        f"{rd(min(c_lost), 1)}–{rd(max(c_lost), 1)} points across the regions, while the genus "
        f"loss is {r0(gv1)} points for full-length 16S and the two V1-anchored regions and "
        f"{r0(gv3)} points for the {len(v3)} regions that start at V3 or later. V1–V2, the "
        "second-shortest region, generalizes like V1–V3, so the split is by where the amplicon "
        "starts, not by its length. In absolute terms, conditional genus accuracy with the source "
        f"removed runs from {rd(max(ex), 2)} ({prose(order[ex.index(max(ex))])}) down to "
        f"{rd(min(ex), 2)} ({prose(order[ex.index(min(ex))])}). Region therefore costs "
        "taxonomic resolution more than it costs raw functional recovery. Taxonomy is read from "
        "the anchor, the top-ranked selected reference; "
        f"Bacteria and Archaea pooled, {rule}, {DEPTH}-hit records (manuscript fig:leakage); "
        "source taxacc_region_summary.json and gene_capture_by_region.json. "
        + panel_content_sentence(D)))
    return s


def s09_denominators(prs, D):
    import csv
    from pptx.enum.dml import MSO_LINE_DASH_STYLE
    s = blank(prs)
    tax, meta = D["tax"]["regions"], D["tax"]["_meta"]
    rule = "legacy reducer" if meta["select_mode"] == "legacy" else "exact-tie union"
    regs = list(tax)
    dd = os.path.join(AMP_RV, "data")
    # genus outcome of every amplicon under self-exclusion; the truth decides scoreability
    truth = json.load(open(os.path.join(dd, "benchmark_truth.json")))
    named = lambda v: bool(v) and not str(v).startswith("unclassified")  # noqa: E731
    k = dict(correct=0, wrong=0, unnamed=0, abstained=0, unscoreable=0)
    with open(os.path.join(dd, "asv_region_concordance.csv")) as fh:
        for r in csv.DictReader(fh):
            if r["self_mode"] != "exclude_0.987" or r["predictor"] != "anchor":
                continue
            if not named(truth[r["amplicon"]]["truth_lineage"].get("Genus")):
                k["unscoreable"] += 1
            elif r["abstained"] == "1":
                k["abstained"] += 1
            else:
                k[{"1": "correct", "0": "wrong"}.get(r["correct_Genus"], "unnamed")] += 1
    n = k["correct"] + k["wrong"] + k["unnamed"] + k["abstained"]
    gr = lambda r: (                                                                   # noqa: E731
        tax[r]["anchor"]["exclude_0.987"]["all"]["all"]["per_rank"]["Genus"])
    assert n == sum(gr(r)["n"] for r in regs), "genus-scoreable count disagrees with the summary"
    rng = lambda v, d=2: f"{rd(min(v), d)}–{rd(max(v), d)}"                             # noqa: E731
    cond = rng([gr(r)["correct"] for r in regs])
    popu = rng([gr(r)["correct_population"] for r in regs])
    unsc = [gr(r)["n_truth_undefined"] / (gr(r)["n"] + gr(r)["n_truth_undefined"]) for r in regs]
    title(s, "The honest denominator counts every non-answer",
          sub=f"Genus, source removed: {n:,} scoreable amplicons, {len(regs)} regions pooled")

    hmax, yb, cw = 3.3, BODY_TOP + 3.45, 3.4
    gapx = (W - 2 * M - 3 * cw) / 2
    xs = [M + i * (cw + gapx) for i in range(3)]
    pc = lambda key: f"{rd(100 * k[key] / n, 0)}%"  # noqa: E731
    seg_fill = {"correct": TEAL, "wrong": AMBER, "unnamed": RGBColor(0xF6, 0xD3, 0xA8),
                "abstained": RGBColor(0xC9, 0xD6, 0xD9)}
    cols = [
        [("correct", "correct"), ("wrong", "wrong genus")],
        [("correct", f"correct · {pc('correct')}"), ("wrong", f"wrong genus · {pc('wrong')}"),
         ("unnamed", f"unnamed genus · {pc('unnamed')}"),
         ("abstained", f"abstained · {pc('abstained')}")],
    ]
    for x, segs in zip(xs, cols):
        y = yb
        for key, lab in segs:
            h = hmax * k[key] / n
            y -= h
            box = rect(s, x, y, cw, h, seg_fill[key], shape=MSO_SHAPE.RECTANGLE)
            tf = box.text_frame
            tf.margin_left = tf.margin_right = Inches(0.08)
            tf.margin_top = tf.margin_bottom = 0
            tf.vertical_anchor = MSO_ANCHOR.MIDDLE
            para(tf, lab, size=14 if key in ("correct", "wrong") else 13,
                 bold=key == "correct", color=WHITE if key == "correct" else INK,
                 align=PP_ALIGN.CENTER, first=True, space_after=0)
    h = hmax * k["unscoreable"] / n
    box = rect(s, xs[2], yb - h, cw, h, WHITE, shape=MSO_SHAPE.RECTANGLE, line=MUTED)
    box.line.dash_style = MSO_LINE_DASH_STYLE.DASH
    box.line.width = Pt(1.5)
    tf = box.text_frame
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    para(tf, "not scoreable", size=14, color=MUTED, align=PP_ALIGN.CENTER, first=True,
         space_after=0)
    for x, v, lab, col in ((xs[0], cond, "conditional: ÷ answered", TEAL),
                           (xs[1], popu, "population: ÷ all scoreable", TEAL),
                           (xs[2], f"{rd(100 * min(unsc), 0)}–{rd(100 * max(unsc), 0)}%",
                            "excluded: no named genus in truth", MUTED)):
        stat(s, x, yb + 0.25, cw, v, lab, color=col, h=1.2)
    footer(s, f"Taxonomy: the top reference's name · {rule} · {DEPTH}-hit records · ranges by "
              "region; columns pooled, drawn to one scale")
    gcap = D["cap"]["_meta"]
    pop_cap = gcap["headline_macro_recall_pct_population"]["exclude_0.987"]
    res_cap = gcap["headline_macro_recall_pct"]["exclude_0.987"]
    oc = gcap["outcome_counts_total"]["exclude_0.987"]
    ab_all = sum(tax[r]["abstention"]["exclude_0.987"]["all"]["all"]["n_abstained"] for r in regs)
    cov = [gr(r)["coverage"] for r in regs]
    notes(s, (
        "Self-exclusion accuracy has two denominators, and both count only amplicons the truth "
        f"can score. Conditional accuracy ({cond} by region) divides correct genus calls by the "
        "amplicons that still resolve to a reference named at genus. Whole-population accuracy "
        f"({popu}) divides by every genus-scoreable amplicon and counts two kinds of non-answer "
        f"as misses: the {rd(100 * k['abstained'] / n, 1)}% of genus-scoreable amplicons that "
        "receive no taxonomic call once their species-level relatives are removed "
        f"({rd(100 * ab_all / meta['n_total'], 1)}% of all {meta['n_total']:,} amplicons), and a "
        f"further {rd(100 * k['unnamed'] / n, 1)}% whose selected reference has no named genus, "
        f"so genus coverage is {rng(cov)} by region. Amplicons whose own truth has no named NCBI "
        f"genus ({rd(100 * min(unsc), 0)}–{rd(100 * max(unsc), 0)}% by region, "
        f"{k['unscoreable']:,} pooled) are unscoreable and leave both denominators instead of "
        "counting as wrong. That exclusion is one of two scorer corrections, which moved the "
        "published generalization numbers in opposite directions: counting unscoreable ranks as "
        "prediction failures had made population accuracy pessimistic, and dropping abstentions "
        "from the gene-capture mean instead of scoring them zero had inflated capture. With "
        "abstentions scored zero, population gene capture is "
        f"{rd(min(pop_cap.values()), 0)}–{rd(max(pop_cap.values()), 0)}% against "
        f"{rd(min(res_cap.values()), 0)}–{rd(max(res_cap.values()), 0)}% among answered "
        f"amplicons ({rd(100 * oc['abstained'] / (oc['ok'] + oc['abstained']), 1)}% of scoreable "
        "amplicons keep no genome). Both corrections came from re-deriving each metric from its "
        "own definition, and both are now unit-checked in the scorer. Figures: "
        f"{rule}, {DEPTH}-hit records, from "
        "asv_region_concordance.csv, benchmark_truth.json, taxacc_region_summary.json and "
        "gene_capture_by_region.json. " + panel_content_sentence(D)))
    return s


def s10_benchmark_design(prs, D):
    s = blank(prs)
    title(s, "Same amplicons, same truth, one shared projection",
          sub="PICRUSt2 against PrGR, each querying its own reference database")
    m, p2 = D["cmp"]["_meta"], D["cmp"]["_meta"]["picrust2"]
    n = D["cmp"]["by_region"]["ec"]["all"]["all"]["picrust2"]["n"]
    table(s, M, BODY_TOP, W - 2 * M, [
        ["", f"PICRUSt2 {p2['version']}", "PrGR"],
        ["Reference", f"{p2['n_reference_genomes']:,} genomes", "~315,000 BV-BRC genomes"],
        ["No close match", "always answers", "abstains below family"],
    ], col_w=[2.75, 4.69, 4.693], size=17, row_h=0.62)
    takeaway(s, "Truth and both predictions pass through one map", M, BODY_TOP + 2.35,
             W - 2 * M, h=0.5)
    flow(s, M, BODY_TOP + 2.95, W - 2 * M, 1.3, [
        ("Gene family", "PrGR and truth"),
        ("Product string", "BV-BRC"),
        ("EC number", f"{m['ec_universe_shared']:,} shared by both"),
        ("ModelSEED reaction", f"{m['rxn_universe_shared']:,} reached")], size=16)
    fb = (W - 2 * M - 3 * 0.42) / 4
    chip = rect(s, M + 2 * (fb + 0.42), BODY_TOP + 2.95 + 1.3 + 0.15, fb, 0.42,
                RGBColor(0xFB, 0xE9, 0xD2), adj=0.3)
    ctf = chip.text_frame
    ctf.margin_top = ctf.margin_bottom = 0
    ctf.vertical_anchor = MSO_ANCHOR.MIDDLE
    para(ctf, "PICRUSt2 enters here", size=13, bold=True, color=AMBER_TXT,
         align=PP_ALIGN.CENTER, first=True, space_after=0)
    footer(s, f"EC space: {n:,} scoreable amplicons; {m['n_amplicons'] - n:,} whose source genome "
              "has no truth EC set are excluded")
    notes(s, (
        f"PICRUSt2 {p2['version']} places each amplicon in a fixed reference phylogeny with "
        "EPA-ng and gappa after HMMER profile alignment, infers gene content by maximum-parsimony "
        f"ancestral-state reconstruction with castor over {p2['n_reference_genomes']:,} reference "
        "genomes, and always returns a gene complement. PrGR aligns each amplicon to named "
        "reference genomes, about 315,000 BV-BRC genomes behind 459,301 unique 16S sequences, "
        "unions the gene content those genomes actually carry (its gene content until "
        f"{VOTE_DEFAULT_ISO}; the vote has its own slides), and abstains below the 0.865 "
        f"family floor. Both run on the same {m['n_amplicons']:,} benchmark amplicons and are "
        "scored against the same truth. PrGR predicts PGFam gene families and PICRUSt2 predicts "
        "EC numbers, so the truth and both predictions pass through one map: a family's BV-BRC "
        "product string yields its EC numbers, and EC numbers yield ModelSEED reactions through "
        f"the ModelSEED Biochemistry aliases; metrics use the {m['ec_universe_shared']:,} ECs both "
        f"systems can express and the {m['rxn_universe_shared']:,} reactions those reach. "
        "Family-level products lose some EC numbers, and because truth and prediction go through "
        f"the same map, that loss cancels. The {m['n_amplicons'] - n:,} amplicons whose source "
        "genome has no gene-family annotation, and so no truth EC set, are unscoreable and "
        "excluded. Two asymmetries are built in rather than controlled: each method queries its "
        "own database, roughly tenfold apart, and the truth is BV-BRC annotation, PrGR's own "
        "vocabulary; the controlled comparison later removes both. PICRUSt2 was installed "
        "without conda (uv venv, user-space R and castor, epa-ng, gappa and HMMER from source), "
        "and 60 of its 61 tests pass."))
    return s


def both_answer_f1(D):
    """As-shipped comparison, amplicons both methods answer: mean EC F1 of PrGR (source removed)
    and of PICRUSt2, and their number. Read once per build (s11_results prints the same)."""
    if "both_f1" not in D:
        import pandas as pd
        c = pd.read_csv(os.path.join(os.path.dirname(CMP_SUMMARY), "comparison_cells.csv.gz"),
                        usecols=["amplicon", "method", "space", "outcome", "f1"])
        c = c[(c.space == "ec") & (c.outcome == "ok")
              & c.method.isin(["prfba_exclude", "picrust2"])]
        w = c.pivot_table(index="amplicon", columns="method", values="f1", aggfunc="first").dropna()
        D["both_f1"] = (float(w.prfba_exclude.mean()), float(w.picrust2.mean()), len(w))
    return D["both_f1"]


def s11_results(prs, D):
    import csv
    import gzip
    from pptx.enum.chart import XL_TICK_LABEL_POSITION
    s = blank(prs)
    title(s, "Better F1 when it answers, narrowly behind overall",
          sub="As shipped, scored against BV-BRC truth: PrGR's own annotation")
    cm = D["cmp"]
    ec = cm["by_region"]["ec"]
    regs = [r for r in ec if r != "all"]
    allc = ec["all"]["all"]
    p2, pf = allc["picrust2"], allc["prfba_exclude"]
    rule = cm["_meta"]["prfba_selection"]["default"].split("(")[-1].rstrip(")")
    data_dir = os.path.dirname(CMP_SUMMARY)
    # per-amplicon cells: both-answer F1 overall and by region, legacy population F1, and the
    # full-precision conditional means quoted in the notes (the summary keeps 4 decimals)
    cells, pop_leg, mean_ok = {}, [], {}
    with gzip.open(os.path.join(data_dir, "comparison_cells.csv.gz"), "rt") as fh:
        rdr = csv.reader(fh)
        ix = {c: i for i, c in enumerate(next(rdr))}
        for r in rdr:
            if r[ix["outcome"]] == "truth_empty":
                continue
            meth, ok = r[ix["method"]], r[ix["outcome"]] == "ok"
            if ok and meth in ("picrust2", "prfba_exclude"):
                for q in ("precision", "f1"):
                    mean_ok.setdefault((r[ix["space"]], meth, q), []).append(float(r[ix[q]]))
            if r[ix["space"]] != "ec":
                continue
            if meth == "prfba_exclude_legacy":
                pop_leg.append(float(r[ix["f1"]]) if ok else 0.0)
            elif meth in ("picrust2", "prfba_exclude"):
                cells.setdefault(r[ix["amplicon"]], {"region": r[ix["region"]]})[meth] = (
                    float(r[ix["f1"]]) if ok else None)
    both = {}
    for c in cells.values():
        if c.get("prfba_exclude") is not None and c.get("picrust2") is not None:
            both.setdefault(c["region"], []).append((c["prfba_exclude"], c["picrust2"]))
    nb = sum(len(v) for v in both.values())
    bf = sum(a for v in both.values() for a, _ in v) / nb
    bp = sum(b for v in both.values() for _, b in v) / nb
    if max(abs(x - y) for x, y in zip(both_answer_f1(D), (bf, bp, nb))) > 1e-9:
        raise SystemExit("s11_results: both_answer_f1() disagrees with the cells")
    # outright abstentions: the selection keeps no genome for an EC-scoreable amplicon
    sel = json.load(open(os.path.join(data_dir, "prfba_selection.json")))
    n_abst = sum(1 for a in cells if sel[a]["exclude_0.987"]["n_selected"] == 0)
    no_ec, abst = 1 - pf["coverage"], n_abst / pf["n"]
    gap = pf["population"]["f1"]["value"] - p2["population"]["f1"]["value"]
    mo = {key: sum(v) / len(v) for key, v in mean_ok.items()}
    cw = (W - 2 * M - 2 * 0.3) / 3
    for i, (v, lab, col) in enumerate((
            (f"{rd(bf, 3)} vs {rd(bp, 3)}", f"EC F1 when both answer, n = {nb:,}", TEAL),
            (f"{rd(100 * no_ec, 1)}%", f"get no EC prediction; {rd(100 * abst, 1)}% abstain",
             AMBER_TXT),
            (sg(gap, 3), "whole-population F1 gap to PICRUSt2", SEA_TXT))):
        stat(s, M + i * (cw + 0.3), BODY_TOP, cw, v, lab, color=col, h=1.15)
    v1 = [r for r in regs if r == "FullLength16S" or r.startswith("V1")]
    v3 = [r for r in regs if r not in v1]
    cond = [sum(a - b for a, b in both[r]) / len(both[r]) for r in v1 + v3]
    popd = [ec[r]["all"]["prfba_exclude"]["population"]["f1"]["value"]
            - ec[r]["all"]["picrust2"]["population"]["f1"]["value"] for r in v1 + v3]
    ahead = [REG_LABEL[r] for r, d in zip(v1 + v3, popd) if d > 0]
    takeaway(s, ("Whole population: ahead in " + ", ".join(ahead) + " only")
             if ahead else "Whole population: PICRUSt2 ahead in every region",
             M, BODY_TOP + 1.35, W - 2 * M, h=0.45)
    fmt = '+0.00;"−"0.00;0.00'                 # quoted: Excel allows few bare literals
    series = [("PrGR − PICRUSt2, both answer", cond),
              ("PrGR − PICRUSt2, whole population", popd)]
    ch = vbar(s, M, BODY_TOP + 1.8, W - 2 * M, 3.45, [REG_LABEL[r] for r in v1 + v3], series,
              fmt=fmt, vmin=-0.08, vmax=0.12, colors=[TEAL, MUTED])
    cd = CategoryChartData(number_format=fmt)
    for grp, rs in (("Full-length + V1-anchored", v1), ("V3 onward", v3)):
        c = cd.add_category(grp)
        for r in rs:
            c.add_sub_category(REG_LABEL[r])
    for name, vals in series:
        cd.add_series(name, vals, number_format=fmt)
    ch.replace_data(cd)
    ch.category_axis.tick_label_position = XL_TICK_LABEL_POSITION.LOW
    footer(s, f"PrGR's {rule} (its gene content until {VOTE_DEFAULT}) · {DEPTH}-hit records · EC space, n = {pf['n']:,} scoreable "
              "amplicons")
    pt = cm["paired_tests_ec_f1"]
    pc = [pt[f"{r}|prfba_exclude_vs_picrust2|conditional"] for r in regs]
    wins = [t["prfba_wins"] / t["picrust2_wins"] for t in pc]
    pr = {r: ec[r]["all"] for r in regs}
    prose = lambda r: "full-length 16S" if r == "FullLength16S" else REG_LABEL[r]      # noqa: E731
    lead = ", ".join(f"{prose(r)} ({rd(pr[r]['prfba_exclude']['population']['f1']['value'], 3)}"
                     f" against {rd(pr[r]['picrust2']['population']['f1']['value'], 3)})"
                     for r in regs if pr[r]["prfba_exclude"]["population"]["f1"]["value"]
                     > pr[r]["picrust2"]["population"]["f1"]["value"])
    notes(s, (
        f"As the two systems ship, scored in the shared EC space against BV-BRC truth "
        f"(n = {pf['n']:,} scoreable amplicons), they trade coverage against precision. "
        f"PICRUSt2 answers all but {p2['n'] - p2['n_called']:,} amplicons, at EC precision "
        f"{rd(mo[('ec', 'picrust2', 'precision')], 3)}; PrGR, under the {rule} with "
        f"the source organism excluded, gives an EC prediction for {rd(100 * pf['coverage'], 1)}% "
        f"at precision {rd(mo[('ec', 'prfba_exclude', 'precision')], 3)}: "
        f"{rd(100 * no_ec, 1)}% get none, {rd(100 * abst, 1)}% because the selection abstains "
        f"outright. On the {nb:,} amplicons both answer, conditional EC F1 is {rd(bf, 3)} against "
        f"{rd(bp, 3)}, PrGR leads in all {len(regs)} regions (paired Wilcoxon, median ΔF1 "
        f"{sg(min(t['median_diff'] for t in pc), 3)} to {sg(max(t['median_diff'] for t in pc), 3)}"
        f", Holm p ≈ 0) and wins {rd(min(wins), 0)} to {rd(max(wins), 0)} amplicons per loss, "
        "depending on the region. Over the whole population, scoring PrGR's non-answers as "
        f"zero, PICRUSt2's mean F1 is narrowly higher ({rd(p2['population']['f1']['value'], 3)} "
        f"against {rd(pf['population']['f1']['value'], 3)}, a gap of {sg(gap, 3)}; under the "
        f"legacy reducer PrGR reaches {rd(sum(pop_leg) / len(pop_leg), 3)}, "
        + ("within resampling noise" if D["gapci"]["legacy"][1] <= 0 <= D["gapci"]["legacy"][2]
           else "{} PICRUSt2 by {}, a gap whose 95% bootstrap CI ({} to {}; gap_ci_d100.json) {}excludes zero".format(
               "above" if D["gapci"]["legacy"][0] > 0 else "below", sg(D["gapci"]["legacy"][0], 3),
               sg(D["gapci"]["legacy"][1], 4), sg(D["gapci"]["legacy"][2], 4),
               "only just " if min(map(abs, D["gapci"]["legacy"][1:])) < 0.002 else ""))
        + "), while the median amplicon still favors PrGR. "
        + (f"By region the population mean favors PrGR in {lead}, and PICRUSt2 elsewhere. "
           if lead else "By region the population mean favors PICRUSt2 in every region. ")
        + "ModelSEED reaction space tracks EC space within 0.01 (conditional F1 "
        f"{rd(mo[('rxn', 'prfba_exclude', 'f1')], 3)} against "
        f"{rd(mo[('rxn', 'picrust2', 'f1')], 3)}). Both built-in asymmetries, a "
        "tenfold larger reference and a truth in PrGR's own vocabulary, favor PrGR here, so "
        "this measures the systems as shipped rather than the method; the controlled comparison "
        "removes both and the ranking reverses. Source: comparison_summary.json, "
        f"comparison_cells.csv.gz and prfba_selection.json, {DEPTH}-hit records."))
    return s


def s12_novelty(prs, D):
    import csv
    import gzip
    from pptx.enum.chart import XL_MARKER_STYLE
    s = blank(prs)
    title(s, "Precision collapses for PICRUSt2, bends for PrGR",
          sub="EC precision across PICRUSt2's own NSTI distance bins")
    cm = D["cmp"]
    rule = cm["_meta"]["prfba_selection"]["default"].split("(")[-1].rstrip(")")
    bins = ["<0.01", "0.01-0.05", "0.05-0.15", "0.15-0.5", ">=0.5"]
    st = cm["by_stratum"]["ec"]["nsti_bin"]
    # per-amplicon cells: per-bin conditional means at full precision (the summary keeps 4
    # decimals), and what each method asserts where the reference is far
    sums, far = {}, {}
    with gzip.open(os.path.join(os.path.dirname(CMP_SUMMARY), "comparison_cells.csv.gz"),
                   "rt") as fh:
        rdr = csv.reader(fh)
        ix = {c: i for i, c in enumerate(next(rdr))}
        for r in rdr:
            meth = r[ix["method"]]
            if (r[ix["space"]] != "ec" or r[ix["outcome"]] != "ok"
                    or meth not in ("picrust2", "prfba_exclude")):
                continue
            for q in ("precision", "recall"):
                sums.setdefault((r[ix["nsti_bin"]], meth, q), []).append(float(r[ix[q]]))
            if r[ix["nsti_bin"]] == ">=0.5":
                far.setdefault(r[ix["amplicon"]], {})[meth] = (
                    int(r[ix["n_pred"]]), int(r[ix["n_truth"]]), float(r[ix["precision"]]),
                    r[ix["ident_bin"]])
    get = lambda b, m, q: sum(sums[(b, m, q)]) / len(sums[(b, m, q)])                   # noqa: E731
    p2 = [get(b, "picrust2", "precision") for b in bins]
    pf = [get(b, "prfba_exclude", "precision") for b in bins]
    cd = CategoryChartData()
    cd.categories = ["< 0.01", "0.01–0.05", "0.05–0.15", "0.15–0.5", "≥ 0.5"]
    cd.add_series("PrGR", pf, number_format="0.00")
    cd.add_series("PICRUSt2", p2, number_format="0.00")
    gf = s.shapes.add_chart(XL_CHART_TYPE.LINE_MARKERS, Inches(M), Inches(BODY_TOP),
                            Inches(7.85), Inches(5.25), cd)
    ch = gf.chart
    style_chart(ch, size=12)
    for sr, col, txt, mk, pos in zip(ch.series, (TEAL, AMBER), (TEAL, AMBER_TXT),
                                     (XL_MARKER_STYLE.CIRCLE, XL_MARKER_STYLE.DIAMOND),
                                     (XL_LABEL_POSITION.ABOVE, XL_LABEL_POSITION.BELOW)):
        sr.format.line.color.rgb = col
        sr.format.line.width = Pt(3.25)
        sr.smooth = False
        sr.marker.style = mk
        sr.marker.size = 9 if mk == XL_MARKER_STYLE.CIRCLE else 11
        sr.marker.format.fill.solid()
        sr.marker.format.fill.fore_color.rgb = col
        sr.marker.format.line.color.rgb = col
        sr.has_data_labels = True
        dl = sr.data_labels
        dl.show_value = True
        dl.number_format, dl.number_format_is_linked = "0.00", False
        dl.position = pos
        dl.font.size, dl.font.bold, dl.font.name = Pt(13), True, BODY
        dl.font.color.rgb = txt
    va, ca = ch.value_axis, ch.category_axis
    va.minimum_scale, va.maximum_scale = 0.0, 1.0
    va.major_unit = 0.2
    va.has_major_gridlines = False          # every point is labeled
    va.format.line.fill.background()
    va.tick_labels.font.size = Pt(11)
    ca.tick_labels.font.size = Pt(12)
    ca.tick_labels.font.color.rgb = INK
    ans = [v for v in far.values() if "prfba_exclude" in v and "picrust2" in v]
    mean = lambda xs: sum(xs) / len(xs)                                                 # noqa: E731
    e_pf = mean([v["prfba_exclude"][0] for v in ans])
    e_p2 = mean([v["picrust2"][0] for v in ans])
    e_tr = mean([v["prfba_exclude"][1] for v in ans])
    prec_p2 = mean([v["picrust2"][2] for v in ans])
    near995 = sum(1 for v in ans if v["prfba_exclude"][3] == ">=0.995")
    cov = lambda b: st[b]["prfba_exclude"]["coverage"]                                  # noqa: E731
    x0, w0 = 8.85, W - M - 8.85
    stat(s, x0, BODY_TOP + 0.3, w0, f"{rd(e_pf, 0)} vs {rd(e_p2, 0)}",
         f"ECs per answer at NSTI ≥ 0.5, PrGR vs PICRUSt2; the truth has {rd(e_tr, 0)}",
         h=1.5)
    stat(s, x0, BODY_TOP + 2.2, w0, f"{rd(100 * cov('>=0.5'), 0)}%",
         "of NSTI ≥ 0.5 amplicons still answered by PrGR", h=1.5)
    takeaway(s, "PrGR bends by asserting smaller gene sets", x0, BODY_TOP + 4.1, w0, h=0.9)
    footer(s, f"PrGR's {rule} (its gene content until {VOTE_DEFAULT}) · NSTI = "
              "nearest-sequenced-taxon index, PICRUSt2's own distance measure")
    fl = cm["by_stratum"]["ec"]["ident_bin"]["<0.865"]
    notes(s, (
        f"Across PICRUSt2's own NSTI distance bins, its EC precision falls from {rd(p2[0], 3)} to "
        f"{rd(p2[-1], 3)} while its recall barely moves "
        f"({rd(get(bins[0], 'picrust2', 'recall'), 3)} to "
        f"{rd(get(bins[-1], 'picrust2', 'recall'), 3)}): distant placements keep asserting "
        "gene content, and most of the extra assertions are wrong. PrGR's precision falls only "
        f"from {rd(pf[0], 3)} to {rd(pf[-1], 3)}, and not because it abstains: at NSTI ≥ 0.5 it "
        f"still answers {rd(100 * cov('>=0.5'), 1)}% of amplicons, against "
        f"{rd(100 * cov('<0.01'), 1)}% in the nearest bin. Instead it asserts far smaller gene "
        f"sets there, about {rd(e_pf, 0)} ECs per answered amplicon against PICRUSt2's "
        f"{rd(e_p2, 0)} on the same {len(ans):,} amplicons, whose truth sets average "
        f"{rd(e_tr, 0)} and on which PICRUSt2's precision is {rd(prec_p2, 3)}. High NSTI partly "
        f"reflects PICRUSt2's sparser tree: for {near995:,} of the {len(ans):,}, PrGR's database "
        "holds a different organism at 0.995 identity or more, which self-exclusion strips before "
        "selection. Below the 0.865 family floor PrGR declines to answer at all: for the "
        f"{fl['prfba_exclude']['n']:,} amplicons whose nearest different organism sits there, "
        "PICRUSt2 predicts at precision "
        f"{rd(fl['picrust2']['conditional']['precision']['value'], 3)}. "
        "That is the point of the slide: an abstention tells you not to build a model, while a "
        "model built from a confidently wrong genome is a plausible artifact that propagates "
        f"into every flux prediction. PrGR's {rule}, {DEPTH}-hit records; source "
        "comparison_summary.json (by_stratum) and comparison_cells.csv.gz."))
    return s


def s13_ceiling(prs, D):
    """What the control measures: two annotations of one genome, no prediction."""
    import csv
    import gzip
    s = blank(prs)
    background(s, DEEP)
    title(s, "Two annotations of one genome agree only partly", dark=True,
          sub="BV-BRC's annotation vs PICRUSt2's own reference row, no prediction")
    ce = D["ceil"]
    sh = ce["ceiling"]["shared"]
    tint = RGBColor(0x0A, 0x4A, 0x55)
    ch = hbar(s, M, BODY_TOP, 7.75, 4.0,
              ["BV-BRC ECs found in PICRUSt2's row", "PICRUSt2 ECs found in BV-BRC's set"],
              [sh["recall"]["mean"], sh["precision"]["mean"]], colors=[MINT, SEAFOAM],
              fmt="0.0%", vmin=0, vmax=1, dark=True, gap=45)
    ch.value_axis.tick_labels.number_format = "0%"
    ch.value_axis.tick_labels.number_format_is_linked = False
    ch.value_axis.major_unit = 0.25
    for i, (v, lab) in enumerate(((rd(sh["jaccard"]["mean"], 3), "Jaccard overlap of the two "
                                   "EC sets"),
                                  (f"{sh['recall']['n']:,}", "genomes held in both databases"))):
        card = stat(s, 8.8, BODY_TOP + i * 2.15, W - M - 8.8, v, lab, color=MINT,
                    tint=tint, h=1.85)
        for r in card.text_frame.paragraphs[1].runs:      # stat() labels in MUTED: too dark here
            r.font.color.rgb = WHITE
    takeaway(s, "Two pipelines read the same DNA differently", M,
             BODY_TOP + 4.4, W - 2 * M, dark=True, h=0.5)
    footer(s, f"Per-genome means over the {sh['recall']['n']:,} benchmark genomes in PICRUSt2's "
              f"reference; {ce['_meta']['ec_vocab']['shared']:,}-EC shared vocabulary",
           dark=True)
    # how often PICRUSt2's prediction beats that genome's own reference row on precision
    row = {g["genome_id"]: g["shared"]["precision"] for g in ce["per_genome"]}
    beat = tot = 0
    nsti, absent, far = [], [], []
    with gzip.open(os.path.join(os.path.dirname(CMP_SUMMARY), "comparison_cells.csv.gz"),
                   "rt") as fh:
        rdr = csv.reader(fh)
        ix = {c: i for i, c in enumerate(next(rdr))}
        for r in rdr:
            if (r[ix["space"]] != "ec" or r[ix["method"]] != "picrust2"
                    or r[ix["outcome"]] != "ok"):
                continue
            if r[ix["nsti_bin"]] == ">=0.5":
                far.append(float(r[ix["precision"]]))
            if r[ix["src_in_picrust2_ref"]] == "0":
                absent.append(float(r[ix["precision"]]))
            elif r[ix["src_in_picrust2_ref"]] == "1":
                g = r[ix["amplicon"]].split("__")[0]
                nsti.append(float(r[ix["nsti"]]))
                if g in row:
                    tot += 1
                    beat += float(r[ix["precision"]]) > row[g]
    nsti.sort()
    med_nsti = (nsti[(len(nsti) - 1) // 2] + nsti[len(nsti) // 2]) / 2
    inref = D["cmp"]["by_stratum"]["ec"]["src_in_picrust2_ref"]["True"]["picrust2"]["conditional"]
    notes(s, (
        "This is a control, not a result, and no prediction is involved. "
        f"{sh['recall']['n']:,} scoreable benchmark genomes sit in both databases, annotated "
        "independently by BV-BRC and by the PICRUSt2 project with different gene callers and EC "
        "rules. If PICRUSt2 placed an amplicon perfectly, on its own source genome's tip, it "
        "would return that genome's stored row, so the two annotations of the one genome are "
        f"compared directly. PICRUSt2's row recovers {rd(100 * sh['recall']['mean'], 1)}% of the "
        f"BV-BRC EC set at {rd(100 * sh['precision']['mean'], 1)}% precision (Jaccard "
        f"{rd(sh['jaccard']['mean'], 3)}): a quarter of PICRUSt2's enzyme calls and a tenth of "
        "BV-BRC's have no counterpart in the other, and neither is wrong, they are different "
        "annotation pipelines. This sets the reference level for what PICRUSt2 can score "
        f"against our truth, but it is not a strict bound: for {rd(100 * beat / tot, 0)}% of "
        "in-reference amplicons PICRUSt2's prediction is more precise than that genome's own "
        "row. On those amplicons, which land close to the source (median NSTI "
        f"{rd(med_nsti, 3)}), PICRUSt2's measured recall "
        f"({rd(inref['recall']['value'], 3)}) is "
        f"{rd(100 * inref['recall']['value'] / sh['recall']['mean'], 0)}% of this level and its "
        f"precision ({rd(inref['precision']['value'], 3)}) essentially at it, so the rest of the "
        "gap to PrGR under a BV-BRC truth "
        "comes mostly from the two projects annotating the same genomes differently. That does "
        "not extend to novel or distant amplicons, where PICRUSt2's precision falls well below "
        f"this level ({rd(sum(absent) / len(absent), 3)} when the source is absent from its "
        f"reference, {rd(sum(far) / len(far), 3)} at NSTI ≥ 0.5). Source: "
        "annotation_ceiling.json (shared vocabulary; independent of record depth) and "
        "comparison_cells.csv.gz."))
    return s


def s13b_dialect(prs, D):
    """What the control means: each method scores best in its own dialect."""
    from pptx.enum.chart import XL_MARKER_STYLE
    s = blank(prs)
    title(s, "Each method wins at home",
          sub="Identical predictions, two answer keys for the same genome")
    dl = D["dialect"]
    sc = dl["by_scope"]["conditional"]
    dm = dl["_meta"]["prfba_minus_picrust2_f1"]
    n = sc["picrust2"]["bvbrc"]["f1"]["n"]
    rule = D["cmp"]["_meta"]["prfba_selection"]["default"].split("(")[-1].rstrip(")")
    arms = (("PICRUSt2", "picrust2", AMBER, AMBER_TXT),
            ("PrGR, source removed", "prfba_exclude", TEAL, TEAL),
            ("PrGR, source present", "prfba_include", MUTED, MUTED))
    f1 = lambda k, key: sc[k][key]["f1"]["mean"]                                       # noqa: E731
    cd = CategoryChartData()
    cd.categories = ["BV-BRC's annotation", "PICRUSt2's annotation"]
    for name, k, _, _ in arms:
        cd.add_series(name, [f1(k, "bvbrc"), f1(k, "picrust2")], number_format="0.000")
    gf = s.shapes.add_chart(XL_CHART_TYPE.LINE_MARKERS, Inches(M), Inches(BODY_TOP),
                            Inches(7.85), Inches(5.25), cd)
    ch = gf.chart
    style_chart(ch, size=12)
    for sr, (_, _, col, txt) in zip(ch.series, arms):
        sr.format.line.color.rgb = col
        sr.format.line.width = Pt(2.0 if col == MUTED else 3.25)
        sr.smooth = False
        sr.marker.style = (XL_MARKER_STYLE.DIAMOND if col == AMBER else XL_MARKER_STYLE.CIRCLE)
        sr.marker.size = 12 if col == AMBER else 10
        sr.marker.format.fill.solid()
        sr.marker.format.fill.fore_color.rgb = col
        sr.marker.format.line.color.rgb = col
        for i, pos in enumerate((XL_LABEL_POSITION.LEFT, XL_LABEL_POSITION.RIGHT)):
            lab = sr.points[i].data_label
            lab.position = pos
            lab.font.size, lab.font.bold, lab.font.name = Pt(14), True, BODY
            lab.font.color.rgb = txt
    va, ca = ch.value_axis, ch.category_axis
    va.minimum_scale, va.maximum_scale = 0.7, 1.0
    va.major_unit = 0.05
    va.tick_labels.number_format, va.tick_labels.number_format_is_linked = "0.00", False
    va.has_major_gridlines = False          # every point is labeled
    va.format.line.fill.background()
    va.tick_labels.font.size = Pt(11)
    ca.tick_labels.font.size = Pt(13)
    ca.tick_labels.font.color.rgb = INK
    for ax, text in ((ca, "Answer key"), (va, "Conditional EC F1")):
        ax.has_title = True
        ax.axis_title.text_frame.text = text
        atf = ax.axis_title.text_frame.paragraphs[0].runs[0].font
        atf.size, atf.bold, atf.color.rgb = Pt(12), False, MUTED
    x0, w0 = 8.85, W - M - 8.85
    stat(s, x0, BODY_TOP + 0.3, w0, sg(dm["conditional|truth=bvbrc"], 3),
         "PrGR (source removed) − PICRUSt2, BV-BRC's key", h=1.5)
    stat(s, x0, BODY_TOP + 2.2, w0, sg(dm["conditional|truth=picrust2"], 3),
         "same predictions, PICRUSt2's key", h=1.5, color=AMBER_TXT)
    takeaway(s, "Cannot rank the methods", x0, BODY_TOP + 4.1, w0, h=0.9)
    footer(s, f"Conditional on PrGR answering: n = {n:,} amplicons whose source genome is in "
              f"both databases · {rule}")
    home = {"picrust2": "picrust2", "prfba_exclude": "bvbrc", "prfba_include": "bvbrc"}
    away = {"picrust2": "bvbrc", "prfba_exclude": "picrust2", "prfba_include": "picrust2"}
    ratio = [f1(k, away[k]) / f1(k, home[k]) for k in home]
    notes(s, (
        "The same predictions, on the same amplicons and in the same EC vocabulary, are scored "
        "against two answer keys for the same genome: BV-BRC's annotation and PICRUSt2's own. "
        f"Under our key PrGR leads by {rd(dm['conditional|truth=bvbrc'], 3)} F1; under "
        f"PICRUSt2's it trails by {rd(-dm['conditional|truth=picrust2'], 3)}, so each method "
        "scores best in its own dialect. The diagonal is near-tautological, since each system is "
        "handed back its own annotation of a genome it already contains, and each off-diagonal "
        f"cell is {rd(min(ratio), 2)}–{rd(max(ratio), 2)} of the home score. So do not claim "
        "that PrGR predicts function more accurately than PICRUSt2: this benchmark cannot "
        "support that in either direction, which is why the controlled comparison was built, "
        "and its result does not favor us. What does survive here is coverage and abstention, a "
        "design difference rather than a measurement; the shape of precision decay with novelty, "
        "within each method; and PrGR's own validation, whose output is a BV-BRC genome, so "
        "that truth is the operative one there. A fair cross-method ranking needs one annotation "
        "that both methods are built on and scored in, which is what the shared-reference k-fold "
        f"benchmark provides. Conditional on PrGR answering: {n:,} of the {dl['_meta']['n_amplicons']:,} "
        f"amplicons whose source genome is in both databases; {rule}, {DEPTH}-hit "
        "records; source annotation_dialect.json."))
    return s


def s14_depth(prs, D):
    """Depth 100 is the standard: what the 20 -> 100 hit record changed, and what it left."""
    s = blank(prs)
    regs = list(REG_LABEL)
    # abstention decomposition, exact-tie union: (amplicons, abstained, emptied)
    (n20, a20, e20), (n100, a100, e100) = D["absd"]["d20"], D["absd"]["d100"]
    title(s, f"Keeping 100 hits cuts abstention from {rd(100 * a20 / n20, 0)}% to "
             f"{rd(100 * a100 / n100, 1)}%",
          sub="Every record now keeps 100 hits instead of 20")
    # both bars per depth as % of amplicons: the drop in abstention is the drop in emptying
    ch = vbar(s, M, BODY_TOP + 0.05, 7.6, 4.7, ["Abstaining", "Every kept hit removed"],
              [("20 hits kept", [100.0 * a20 / n20, 100.0 * e20 / n20]),
               ("100 hits kept", [100.0 * a100 / n100, 100.0 * e100 / n100])],
              colors=[MUTED, TEAL], fmt='0.0"%"', vmin=0, vmax=28, gap=70, cat_size=14,
              label_size=14)
    chart_title(ch, "Share of amplicons, source and near relatives removed")

    def per_region(tree, key):
        return [D["taxd"][tree]["regions"][r]["anchor"]["exclude_0.987"]["all"]["all"]
                ["per_rank"]["Genus"][key] for r in regs]

    def genus(tree, key):
        v = per_region(tree, key)
        return f"{rd(min(v), 2)}–{rd(max(v), 2)}"

    def genes(tree):
        v = [D["capd"][tree]["_meta"]["headline_macro_recall_pct_population"]
             ["exclude_0.987"][r] for r in regs]
        return f"{rd(min(v), 0)}–{rd(max(v), 0)}%"

    def gap(dep, key="prfba_exclude"):
        c = D["cmpd"][dep]["by_region"]["ec"]["all"]["all"]
        return sg(c[key]["population"]["f1"]["value"]
                  - c["picrust2"]["population"]["f1"]["value"])

    def pairs(tree):
        p = D["mcnd"][tree]["by"]["anchor|Genus|exclude_0.987"]["pairs"]
        return sum(1 for x in p if x["significant"]), len(p), p

    m20, m100 = pairs("d20"), pairs("L100")
    dp = D["upd"]["depth"]
    if sum(dp["emptied"].values()) != e100 or sum(dp["abstained"].values()) != a100:
        raise SystemExit("s14_depth: the per-region depth counts disagree with the pooled ones")
    two = ("FullLength16S", "V4")
    em2 = sum(dp["emptied"][r] for r in two)
    left2 = sum(dp["still_empty"]["5000"][r] for r in two)
    x2 = M + 7.6 + 0.4
    w2 = W - M - x2
    arrow_value(stat(s, x2, BODY_TOP + 0.35, w2, f"{gap('d20')} → {gap('d100')}",
                     "EC F1 gap to PICRUSt2 as shipped (next section)", vsize=28, h=1.6))
    stat(s, x2, BODY_TOP + 2.35, w2, f"{left2} of {em2:,}",
         "emptied full-length and V4 records stay empty at 5,000 hits", vsize=28, h=1.6)
    tf = takeaway(s, "Most abstentions come from a short hit list, not a missing relative", M,
                  BODY_TOP + 4.85, W - 2 * M, h=0.45)
    tf.paragraphs[0].alignment = PP_ALIGN.CENTER
    footer(s, f"Original panel, {n100:,} amplicons · source removed at 0.987 · exact-tie selection")
    same = [f"{REG_LABEL[x['region_a']]} with {REG_LABEL[x['region_b']]}"
            for x in m100[2] if not x["significant"]]
    shift = max(abs(a - b) for a, b in zip(per_region("d20", "correct"),
                                           per_region("L100", "correct")))
    cf = [D["cmpd"][d]["by_region"]["ec"]["all"]["all"]["prfba_exclude"]["conditional"]
          ["f1"]["value"] for d in ("d20", "d100")]
    pr = D["probe"]
    notes(s,
          f"Since the depth-100 rerun every amplicon record keeps the best 100 of the 500 "
          f"shortlisted references instead of 20, and the depth-20 trees survive only as the "
          f"baseline. Under the exact-tie union, self-exclusion abstention fell from "
          f"{a20:,} amplicons ({100 * a20 / n20:.1f}%) to {a100:,} ({100 * a100 / n100:.1f}%), "
          f"and the abstentions with surviving hits barely moved ({a20 - e20} against "
          f"{a100 - e100}), so the whole drop is records that exclusion no longer empties; "
          f"their share of the abstentions fell from {100 * e20 / a20:.1f}% to "
          f"{100 * e100 / a100:.1f}% (the chart gives both as shares of all amplicons). "
          f"The rest of the comparison exists only for the legacy reducer, the one rule scored in "
          f"full at depth 20 (so its depth-100 values differ from the exact-tie ones on the "
          f"slides before). Under it, population "
          f"genus accuracy rose from {genus('d20', 'correct_population')} to "
          f"{genus('L100', 'correct_population')} and population gene capture from "
          f"{genes('d20')} to {genes('L100')}, while conditional genus accuracy moved by at "
          f"most {rd(shift)} in any region ({genus('d20', 'correct')} against "
          f"{genus('L100', 'correct')}) and the as-shipped conditional EC F1 only from "
          f"{cf[0]:.3f} to {cf[1]:.3f}. The as-shipped population gap to PICRUSt2 shrank from "
          f"{gap('d20')} to {gap('d100')} under the union, and under the legacy reducer it is "
          f"{gap('d100', 'prfba_exclude_legacy')}, "
          + ("within resampling noise" if D["gapci"]["legacy"][1] <= 0 <= D["gapci"]["legacy"][2]
             else "a small {} whose 95% bootstrap CI ({} to {}; gap_ci_d100.json) {}excludes zero".format(
                 "lead" if D["gapci"]["legacy"][0] > 0 else "deficit",
                 sg(D["gapci"]["legacy"][1], 4), sg(D["gapci"]["legacy"][2], 4),
                 "only just " if min(map(abs, D["gapci"]["legacy"][1:])) < 0.002 else ""))
          + ". The "
          f"paired McNemar test now separates {m100[0]} of {m100[1]} region pairs at genus "
          f"under the legacy reducer instead of all {m20[1]}; the ones that no longer differ "
          f"are {', '.join(same[:-1])} and {same[-1]}. What remains: {e100:,} amplicons are "
          f"still emptied at depth 100, and for {SHORTLIST_ALL_TIED[0]} of the "
          f"{SHORTLIST_ALL_TIED[1]:,} distinct sequences all 500 shortlisted references tie at "
          f"the top score, so their tie cluster is wider than the shortlist itself. The depth "
          f"probe that motivated the rerun ({pr['_meta']['n_sampled']} emptied amplicons "
          f"re-aligned at depth 500, {100 * pr['recovery']['rate']:.1f}% recovered) had "
          f"predicted most of this. For two inputs the emptied records were then searched "
          f"again (2026-12-20) with the same search, keeping 500 hits and, for those still "
          f"empty, 5,000: of the {dp['emptied']['FullLength16S']} full-length records emptied "
          f"(of {dp['abstained']['FullLength16S']} abstentions) {dp['still_empty']['500']['FullLength16S']} "
          f"stay empty at 500 and {dp['still_empty']['5000']['FullLength16S']} at 5,000; of the "
          f"{dp['emptied']['V4']:,} V4 records (of {dp['abstained']['V4']:,}) "
          f"{dp['still_empty']['500']['V4']} and {dp['still_empty']['5000']['V4']}. So these "
          f"abstentions come from record depth, not from a missing relative. The benchmark itself "
          f"stays at depth 100; the 10,000-genome flux panel uses the deeper records "
          f"(gem_flux_validation/PANEL10K_DESIGN.md, Outcome). Sources: prfba_selection.json, "
          f"taxacc_region_summary.json, gene_capture_by_region.json, mcnemar_regions.json and "
          f"comparison_summary.json in region_validation and region_validation_d100[_legacy]; "
          f"region_validation_d100/D100_VS_D20.md sections 2 and 5 hold the same comparison "
          f"as it stood before the 2026-11 re-score.")
    return s


def s15_next(prs, D):
    s = blank(prs)
    background(s, DEEP)
    title(s, "Where this leaves us", dark=True)
    c12 = D["ctl"]["C12"]
    if not (D["c12_rescored"] and c12["status"] == "pass" and D["kg"]["headline"].get("valid")):
        raise SystemExit("s15_next: the C12 amendment no longer passes; revise this slide")
    a = D["cons"]["fp"]["all"]["P2"]
    if not -0.02 < a["ci95"][0] < 0:
        raise SystemExit("s15_next: the closing line on the vote no longer holds")
    takeaway(s, "Where it answers, the vote is within 0.02 of PICRUSt2; models agree less as relatives are removed",
             M, 1.13, W - 2 * M, dark=True, size=19, h=0.45)
    cols = [("Done", MINT, ["Relatives' vote: the default, and in KBase",
                            "Function strings: the default vote (30 Dec)",
                            "Two model faults fixed; flux panel rebuilt, scored",
                            "Blend rejected; gene borrowing only a backup",
                            "MAG pipeline, 39 samples: 1,316 MAGs pass",
                            "Classifier and annotation benchmarks"]),
            ("Open", AMBER, ["KBase genomes: rebuild with the new defaults",
                             "16S models weak where the genus is missing",
                             "Genomes from outside BV-BRC: untested",
                             "Novel-MAG database predates the 265 MAGs",
                             "GTDB map misses references of 67 MAGs",
                             f"Template fixes: PRs {TEMPLATE_PRS_ALL} open"])]
    top, step, bh, off = 1.75, 0.72, 0.6, 0.66
    gap = 0.4
    cw = (W - 2 * M - gap) / 2
    card = RGBColor(0x0A, 0x4A, 0x55)
    for c, (head, accent, items) in enumerate(cols):
        x = M + c * (cw + gap)
        chip = rect(s, x, top, cw, 0.52, accent)
        tf = chip.text_frame
        tf.margin_left = Inches(0.25)
        tf.margin_top = tf.margin_bottom = 0
        tf.vertical_anchor = MSO_ANCHOR.MIDDLE
        para(tf, head, size=18, bold=True, color=INK, font=HEAD, first=True, space_after=0)
        for i, it in enumerate(items):
            y = top + off + i * step
            box = rect(s, x, y, cw, bh, card)
            btf = box.text_frame
            btf.margin_left = Inches(0.9)
            btf.margin_right = Inches(0.2)
            btf.margin_top = btf.margin_bottom = 0
            btf.vertical_anchor = MSO_ANCHOR.MIDDLE
            para(btf, it, size=17, color=WHITE, first=True, space_after=0)
            dot = rect(s, x + 0.25, y + (bh - 0.42) / 2, 0.42, 0.42, accent, shape=MSO_SHAPE.OVAL)
            dtf = dot.text_frame
            dtf.margin_left = dtf.margin_right = dtf.margin_top = dtf.margin_bottom = 0
            dtf.vertical_anchor = MSO_ANCHOR.MIDDLE
            para(dtf, str(i + 1), size=14, bold=True, color=INK, font=HEAD,
                 align=PP_ALIGN.CENTER, first=True, space_after=0)
    footer(s, "github.com/freiburgermsu/prFBA  ·  github.com/freiburgermsu/prFBA_paper",
           dark=True)
    kc, ke = KBASE_D100["codif"], KBASE_D100["emilykin"]
    n_real = D["accmap"]["coverage"]["mag_selections"]["real_mags_gtdb_r226"]["n_mags"]
    notes(s, (
        f"The first line: on the queries it answers, the vote's EC F1 differs from PICRUSt2's by "
        f"{sg(a['est'], 4)} (95% CI {_cons_ci(a, 4)}), inside the 0.02 that counts and slightly "
        "below; over all queries PICRUSt2 still leads, because PrGR abstains. "
        "Done. First, the relatives' vote is PrGR's gene content by default since "
        f"{VOTE_DEFAULT_ISO}, after passing its two launch gates; both depth-100 deployments were "
        f"rebuilt with it and uploaded to KBase on {KBASE_D100['date_vote']} "
        f"({kc['n']:,} and {ke['n']:,} genomes; "
        "none failed). Taxonomy, abstention and the selected references stay with the exact-tie "
        "selector. E3 gives the probabilities when two or more genomes are selected; "
        "for a single selected genome, where it was used from 2026-12-17 to 12-30, the dedicated flux test found a small cost on "
        "full-length 16S, so p is 1 there again. Second, the vote counts function strings instead of "
        "gene families (decided 2026-12-23, the default since 2026-12-30): over 28,405 unseen cases they raise gene-content F1 by 0.003 to 0.021, "
        "depending on the readout and the truth, bring models slightly closer to the organism's own on "
        "average, and leave flux through reactions it lacks unchanged within its uncertainty. Third, "
        "two faults in the model-building library were found, a blind gapfill screen and names with "
        "several functions looked up as one; with both repaired, 9,999 of the panel's "
        "10,000 organisms have a usable truth model, and the rebuilt panel is scored. Fourth, adding the relatives' reaction-level vote to the voted genome (the "
        "blend) raised flux through reactions the organism lacks, and it is not adopted "
        "(2026-12-22); copying a gene's annotation from a relative is accepted only as a "
        "backup to SEED's annotation, for close matches within the same species (2026-12-22; being "
        "implemented). Fifth, the MAG pipeline's steps 7 to 9 have run on all 39 salterns "
        "samples, with the credit rule of 2026-12-20. Sixth, PrGR's taxonomy was compared with "
        "the 16S classifiers, and annotation from SEED's pipeline, a local install, an existing "
        "table and relatives with BV-BRC's own. "
        "Earlier, since the deck of 2026-11-01: every result downstream of BV-BRC gene data was "
        "re-scored on the repaired gene-family cache of 2026-11-13; ModelSEEDpy pull requests "
        f"#{REVERSALS_PR} (gapfill reversals) and #{MSPROB_PR} (the single-model prFBA call) were "
        f"merged into the fork on 2026-11-17; the collaborators gave permission to use the {n_real} "
        "real MAGs. " + integration_sentence(D) + " "
        "Open. KBase: both deployments were rebuilt with "
        "function strings and the domain filter on 2026-12-24; the codiffusion build is in KBase since "
        "25 December, and the EmilyKin build is not uploaded yet. Both are to be built once more with the "
        "defaults decided on 2026-12-30. The filter (benchmark outcome harm: no gene gain, Archaea not fixed) "
        "stays on in both deployments (Andrew, 28 December) and is to become the package's default (Andrew, 30 December; not in the "
        "main code yet). The flux "
        "panel: its first models were built with both faults; "
        f"{PANEL_REBUILD}. It leaves one weakness open: once an organism's whole genus is missing from the reference, a "
        "model from its 16S agrees with the true one about as well as the model of one random relative from its family (a small lead for "
        f"full-length 16S, none established for V4). {GAPFILL_FIXES}. "
        "Genomes from outside BV-BRC: letting them vote is the main argument for function strings, and "
        "no test has included one. SEED's full pipeline reproduces "
        "BV-BRC's names and reactions about as well as BV-BRC reproduces itself, its fast route from "
        "contigs comes close (98.4% of the names against 99.0%), and an existing RAST "
        "annotation of GTDB proteins gives BV-BRC's names but leaves 3 to 4% blank; how close a "
        "source outside BV-BRC must come is not decided, so none enters PrGR yet. The second "
        "binning round, with every serious bin refined before DAS Tool chooses, was adopted on 2026-12-26: "
        "it added 265 genomes over the 39 samples without touching a kept MAG, and the merged runs, finished on "
        "2026-12-29, are the current ones: 1,316 MAGs pass. The database of self-annotated MAGs still comes from the earlier runs; "
        "128 MAGs of the current set that no reference matched have not been searched yet. Rescuing the bins DAS Tool dropped would add about one genome per sample. The "
        "GTDB map is used by the MAG pipeline, but it covers only GTDB's representatives: 67 of the 485 "
        "abstaining MAGs have an annotated relative that it misses, and it has not been extended; in the "
        "validation benchmark it stays deferred, because wiring it in changes which genomes a GTDB hit "
        "selects. Template fixes: ModelSEED/ModelSEEDTemplates pull requests "
        f"{TEMPLATE_PRS_ALL} are all still open upstream (checked 2026-12-31); {LOOP_PRS}. Two faults from the audit "
        "slide also stay "
        "open: the legacy reducer's two scoring passes disagree on self-exclusion abstentions, "
        "and in the k-means and random trees some full-length cells' source taxon differs from "
        "the truth file's. "
        "After that: close the loop to flux by propagating probability-weighted genomes through "
        "community prFBA and validating against paired metagenomes. A pilot on 30 organisms gave each "
        "relative a model of its own: it predicts growth no better than the one merged model, but the "
        "media on which the relatives disagree flag that model's wrong calls (AUROC 0.85); its values "
        "are provisional too."))
    return s


# ------------------------------------------------ the MAG arm (synthetic MAGs)
def s16_mag_arm(prs, D):
    s = blank(prs)
    m, g = D["mag"]["summary"], D["gtdb"]["summary"]
    tiers = [1, 0.9, 0.7, 0.5, 0.3]
    ex = [m[f"c{c:g}_x0_exclude"] for c in tiers]
    gi = [g[f"c{c:g}_x0_include"] for c in tiers]
    ge = [g[f"c{c:g}_x0_exclude"] for c in tiers]
    n_mags = ex[0]["n"]
    title(s, "Completeness is a null axis for the MAG arm",
          sub=f"Synthetic MAGs matched by whole-genome ANI, 100% → {tiers[-1]:.0%} complete")
    ch = vbar(s, M, BODY_TOP + 0.05, 7.5, 4.45, [f"{c:.0%}" for c in tiers],
              [("MAG (query) aligned", [r["median_af_query"] / 100 for r in gi]),
               ("Reference aligned", [r["median_af_ref"] / 100 for r in gi])],
              fmt="0.0%", vmin=0, vmax=1.16, gap=60)
    chart_title(ch, "Median aligned fraction by MAG completeness, source present")

    def arrow_value(card):   # the arrow in the body font, which every renderer carries
        p = card.text_frame.paragraphs[0]
        r0 = p.runs[0]
        a, b = r0.text.split(" → ")
        r0.text = a
        for t, fn in (("  →  ", BODY), (b, HEAD)):
            r = p.add_run()
            r.text = t
            r.font.size, r.font.bold, r.font.name = r0.font.size, True, fn
            r.font.color.rgb = r0.font.color.rgb

    x2 = 8.45
    w2 = W - M - x2
    f1 = [r["genecap_cond_f1"]["mean"] for r in ex]
    cov = [r["coverage_answered"] for r in ex]
    gen = [r["Genus"]["correct"] for r in ex]
    for i, (a, b, lab) in enumerate([
            (f1[0], f1[-1], "gene-capture F1, 100% → 30%"),
            (cov[0], cov[-1], "resolve rate, 100% → 30%"),
            (gen[0], gen[-1], "genus accuracy, 100% → 30%")]):
        arrow_value(stat(s, x2, BODY_TOP + 0.05 + i * 1.5, w2, f"{rd(a)} → {rd(b)}", lab,
                         h=1.2))
    takeaway(s, "Selection gates on the MAG's aligned fraction, which never moves",
             M, BODY_TOP + 4.8, W - 2 * M, h=0.45)
    footer(s, f"Bars: {D['gtdb']['n_genomes']:,}-organism GTDB subsample, self-inclusion  "
              "·  cards: panel, self-exclusion at ANI 95, 0% contamination")
    n_cells = sum(v["n"] for k, v in m.items() if "_x0_" in k)
    notes(s, (
        f"The MAG arm re-runs the same panel organisms as {n_mags:,} synthetic MAGs, matched "
        "to a skani "
        "sketch of the panel by whole-genome ANI instead of 16S identity, and scores them with "
        "the amplicon arm's own truth, metric definitions and conditional-versus-population "
        "denominators, so the two arms are directly comparable. "
        "Self-exclusion removes the source genome, its taxon and every hit at 95 ANI or above "
        "(the species boundary, the analogue of the amplicon arm's τ = 0.987); the "
        f"0%-contamination grid has {n_cells:,} scored cells, {n_mags:,} MAGs at five "
        "completeness tiers under both regimes. "
        f"From 100% to 30% completeness nothing the pipeline decides moves: conditional "
        f"gene-capture F1 {rd(f1[0])} to {rd(f1[-1])}, resolve rate {rd(cov[0])} to "
        f"{rd(cov[-1])}, genus accuracy {rd(gen[0])} to {rd(gen[-1])}. "
        "The bars show why: with the source present the MAG's own aligned fraction stays at "
        f"{rd(gi[0]['median_af_query'], 1)}% at every completeness, because a clean subset of "
        "contigs still aligns end to end, while the reference's aligned fraction falls in step "
        f"with completeness, {rd(gi[0]['median_af_ref'], 1)}% to "
        f"{rd(gi[-1]['median_af_ref'], 1)}%; under self-exclusion the MAG's fraction is flat "
        f"too ({rd(min(r['median_af_query'] for r in ge), 1)}–"
        f"{rd(max(r['median_af_query'] for r in ge), 1)}%) and the reference's still scales "
        f"({rd(ge[0]['median_af_ref'], 1)}% to {rd(ge[-1]['median_af_ref'], 1)}%). "
        "The selector gates on the MAG's aligned fraction and ignores the reference's, so the "
        "pipeline already computes, and discards, an essentially unbiased completeness "
        "estimate. "
        "The prediction is the gene content of the selected reference, not of the MAG, so "
        "completeness can matter only by changing which reference is chosen, and ANI is "
        "robust enough that it rarely does."))
    return s


def s17_crossover(prs, D):
    from pptx.enum.chart import XL_MARKER_STYLE, XL_TICK_LABEL_POSITION
    s = blank(prs)
    rows = D["magx"]
    top, bot = rows[0], rows[-1]
    rule = "exact-tie union" if MAGX_JSON.endswith("_d100.json") else "legacy reducer"
    title(s, "When both answer, the MAG always leads",
          sub=f"Paired within organism, from complete genomes down to "
              f"{bot['completeness']:.0%} drafts")
    cd = CategoryChartData()
    cd.categories = [f"{r['completeness']:.0%}" for r in rows]
    cd.add_series("vs full-length 16S", [r["FullLength16S_delta"] for r in rows],
                  number_format="0.000")
    cd.add_series("vs V4", [r["V4_delta"] for r in rows], number_format="0.000")
    gf = s.shapes.add_chart(XL_CHART_TYPE.LINE_MARKERS, Inches(M), Inches(BODY_TOP + 0.05),
                            Inches(7.55), Inches(4.85), cd)
    ch = gf.chart
    style_chart(ch, size=12)
    ch.legend.font.size = Pt(12)
    va, ca = ch.value_axis, ch.category_axis
    va.minimum_scale, va.maximum_scale, va.major_unit = 0.0, 0.25, 0.05
    va.has_major_gridlines = False          # both lines are labeled at both ends
    va.tick_label_position = XL_TICK_LABEL_POSITION.NONE
    va.format.line.fill.background()
    va.tick_labels.font.size = Pt(11)
    va.tick_labels.number_format, va.tick_labels.number_format_is_linked = "0.00", False
    ca.has_major_gridlines = False
    ca.tick_labels.font.size = Pt(11)
    ca.tick_labels.font.color.rgb = INK
    for sr, col, tcol, key in zip(ch.series, (TEAL, AMBER), (TEAL, AMBER_TXT),
                                  ("FullLength16S_delta", "V4_delta")):
        sr.format.line.color.rgb = col
        sr.format.line.width = Pt(3)
        sr.smooth = False
        sr.marker.style = XL_MARKER_STYLE.CIRCLE
        sr.marker.size = 7
        sr.marker.format.fill.solid()
        sr.marker.format.fill.fore_color.rgb = col
        sr.marker.format.line.color.rgb = col
        for idx in (0, len(rows) - 1):
            dl = sr.points[idx].data_label
            dl.text_frame.text = sg(rows[idx][key])
            dl.position = XL_LABEL_POSITION.ABOVE
            f = dl.text_frame.paragraphs[0].runs[0].font
            f.size, f.bold, f.name = Pt(14), True, BODY
            f.color.rgb = tcol
    chart_title(ch, "MAG − 16S gene-capture F1 by completeness (uneven steps; 0 = a tie)")

    def arrow_value(card):   # the arrow in the body font, which every renderer carries
        p = card.text_frame.paragraphs[0]
        r0 = p.runs[0]
        a, b = r0.text.split(" → ")
        r0.text = a
        for t, fn in (("  →  ", BODY), (b, HEAD)):
            r = p.add_run()
            r.text = t
            r.font.size, r.font.bold, r.font.name = r0.font.size, True, fn
            r.font.color.rgb = r0.font.color.rgb

    P = D["magp"]
    regs = list(REG_LABEL)
    cond = {r: P[f"exclude|c1_x0|{r}|f1"]["conditional"] for r in regs}
    dlt = {r: round(cond[r]["mag"] - cond[r]["amp"], 4) for r in regs}
    pop = P["exclude|c1_x0|FullLength16S|f1"]["population"]
    x2 = 8.45
    w2 = W - M - x2
    for i, (v, lab, col) in enumerate([
            (f"{sg(min(dlt.values()))} to {sg(max(dlt.values()))}",
             f"lead over all {len(regs)} regions at 100%", TEAL),
            (f"{rd(top['resolve_rate'])} → {rd(bot['resolve_rate'])}",
             f"resolve rate, 100% → {bot['completeness']:.0%}: coverage degrades",
             SEA_TXT),
            (f"{rd(pop['mag'])} vs {rd(pop['amp'])}",
             f"over all organisms 16S leads: the MAG arm answers {top['resolve_rate']:.0%}",
             AMBER_TXT)]):
        c = stat(s, x2, BODY_TOP + 0.05 + i * 1.62, w2, v, lab, color=col, h=1.32)
        if "→" in v:
            arrow_value(c)
    ns = [r[k] for r in rows for k in ("FullLength16S_n", "V4_n")]
    footer(s, f"Amplicon cells: depth-{DEPTH} records, {rule}  ·  conditional on both "
              f"arms answering, n = {min(ns):,}–{max(ns):,} per point")

    v1 = [r for r in regs if r.startswith("V1") or r == "FullLength16S"]
    v3 = [r for r in regs if r not in v1]
    widest = max(dlt, key=dlt.get)
    p_max = max(r[k] for r in rows for k in ("FullLength16S_p", "V4_p"))
    notes(s, (
        f"Paired within organism against the amplicon arm's own cells (depth-{DEPTH} records, "
        f"{rule}, as in tab:main), the MAG arm leads full-length 16S by "
        f"{sg(top['FullLength16S_delta'])} in gene-capture F1 at full completeness and still by "
        f"{sg(bot['FullLength16S_delta'])} at {bot['completeness']:.0%}, fifty-fold below "
        "MIMAG's medium-quality floor and not a bin any study would keep; against V4 the lead "
        f"is {sg(top['V4_delta'])} and {sg(bot['V4_delta'])}. "
        f"At {bot['completeness']:.0%} the MAG arm still wins "
        f"{bot['FullLength16S_mag_wins']:,} organisms to {bot['FullLength16S_amp_wins']:,} "
        f"against full-length 16S, and every one of the {2 * len(rows)} paired tests has "
        f"Wilcoxon p ≤ {p_max:.0e}. "
        f"Across all {len(regs)} regions at full completeness the lead follows the variable "
        f"region, not amplicon length: {sg(min(dlt[r] for r in v1))} to "
        f"{sg(max(dlt[r] for r in v1))} against full-length 16S and the two V1-anchored "
        f"regions, {sg(min(dlt[r] for r in v3))} to {sg(max(dlt[r] for r in v3))} against the "
        f"five that start at V3 or later, with {REG_LABEL[widest]} the widest gap. "
        "The reason is structural: the prediction is the gene content of the selected "
        "reference genome, not of the MAG, so completeness matters only if it changes which "
        "reference is chosen, and ANI is robust enough that it rarely does. "
        f"What degrades is coverage, not quality: the resolve rate falls from "
        f"{rd(top['resolve_rate'])} to {rd(bot['resolve_rate'])} as the remaining sequence "
        f"stops clearing skani's screen, while conditional F1 drops by only "
        f"{rd(top['cond_f1'] - bot['cond_f1'])}. "
        "All of this is conditional on both arms answering; over the whole population, scoring "
        f"an abstention as zero, the amplicon arm wins, {rd(pop['amp'])} against "
        f"{rd(pop['mag'])} for full-length 16S, because the MAG arm answers for only about "
        f"{top['resolve_rate']:.0%} of organisms (see the abstention slide)."))
    return s


def af2_inputs():
    """(n newly admitted, their mean F1) and {full-length 16S level: newly admitted above it}
    from af_gate_counterfactual.json; the level keys read '0.7116 (exact-tie union, depth
    100)' and match crossover*.json's FullLength16S_amp at 100%."""
    sm = json.load(open(AF2_JSON))["summary"]
    beat = {float(k.split()[0]): v for k, v in sm["newly_above_full_length_16S_level"].items()}
    return (sm["n_newly_admitted"], sm["mean_f1_newly"]), beat


def s18_abstain(prs, D):
    s = blank(prs)
    ex = D["mag"]["summary"]["c1_x0_exclude"]
    res = ex["coverage_answered"]
    top = D["magx"][0]
    rule = "exact-tie union" if MAGX_JSON.endswith("_d100.json") else "legacy reducer"
    title(s, f"The MAG arm abstains on {100 * (1 - res):.0f}% — and should",
          sub="One gate, not the ANI floor, accounts for nearly all of it")
    labels = [t.split(" — ")[0] for t, _ in AF_SWEEP]
    labels = [t[0].upper() + t[1:] for t in labels]
    ch = hbar(s, M, BODY_TOP + 0.05, 7.45, 4.75, labels, [v for _, v in AF_SWEEP],
              colors=[TEAL, MUTED, AMBER, AMBER, AMBER, RGBColor(0x7F, 0x96, 0x9C)],
              fmt="0.0%", vmin=0, vmax=0.75, gap=50)
    chart_title(ch, "Share with a qualifying surviving hit, as each gate is relaxed")

    fl = top["FullLength16S_amp"]
    AF2_NEW, AF2_BEAT_FL = af2_inputs()
    if fl not in AF2_BEAT_FL:
        raise SystemExit("s18_abstain: %s has no count for the full-length 16S level %s"
                         % (AF2_JSON, fl))
    beat = 100.0 * AF2_BEAT_FL[fl] / AF2_NEW[0]
    f_ok = ex["genecap_cond_f1"]["mean"]
    x2 = 8.45
    w2 = W - M - x2
    takeaway(s, "A looser gate buys worse answers", x2, BODY_TOP + 0.1, w2, h=0.5)
    stat(s, x2, BODY_TOP + 0.8, w2, f"{rd(AF2_NEW[1])} vs {rd(f_ok)}",
         "gene-capture F1, newly admitted vs kept", color=AMBER_TXT, h=1.6)
    stat(s, x2, BODY_TOP + 2.7, w2, f"{beat:.1f}%",
         f"of newly admitted beat full-length 16S ({rd(fl)})", h=1.6)
    footer(s, f"Self-exclusion at ANI 95, 100% complete  ·  16S level: depth-{DEPTH} "
              f"records, {rule}")

    n_ok = ex["n_ok"]
    pooled = (n_ok * f_ok + AF2_NEW[0] * AF2_NEW[1]) / (n_ok + AF2_NEW[0])
    band = D["cmp"]["by_stratum"]["ec"]["ident_bin"]["0.945-0.987"]
    amp_band = band["prfba_exclude" if rule == "exact-tie union" else "prfba_exclude_legacy"]
    sweep = dict(AF_SWEEP)
    keys = [t for t, _ in AF_SWEEP]
    gt = D["gtdb"]
    notes(s, (
        f"At full completeness the MAG arm's resolve rate is {rd(res)}, and the cause of the "
        "abstentions is marker reach rather than MAG quality: among the "
        f"{MAG_REACH[0]:,} scored organisms with a synthetic MAG that share a genus with another "
        "scored panel organism, the "
        f"best surviving hit aligns over a median of only {MAG_REACH[1]}% of the query, and "
        f"{MAG_REACH[2]}% fall under the 15% AF gate. "
        "An amplicon aligns end to end by construction, so in the 0.945–0.987 16S-identity "
        f"band the amplicon arm answers {amp_band['coverage']:.1%} of the time (depth-{DEPTH} "
        f"records, {rule}) where whole-genome ANI answers {BAND_MAG[0] * 100:.0f}–"
        f"{BAND_MAG[1] * 100:.0f}%. "
        "Counterfactually the ANI floor is almost irrelevant and the AF gate is almost "
        f"everything: dropping the floor from 83 to 0 moves the share with a qualifying "
        f"surviving hit from {rd(sweep[keys[0]])} to {rd(sweep[keys[1]])}, while relaxing the "
        f"gate from 15% to 2% moves it to {rd(sweep[keys[3]])}; the resolve rate after "
        f"selection is {rd(res)}. "
        f"The gate is nonetheless the method working: the {AF2_NEW[0]:,} organisms a 2% gate "
        f"would newly answer carry a mean gene-capture F1 of {rd(AF2_NEW[1])} against "
        f"{rd(f_ok)} for those already answered, and only {beat:.1f}% of them exceed the "
        f"full-length 16S level of {rd(fl)}, so relaxing it would buy "
        f"{AF2_NEW[0] / n_ok:.0%} more coverage while pulling the pooled F1 down to "
        f"{rd(pooled)}. "
        f"Reference density also matters: against GTDB r226, about {GTDB_FOLD}-fold denser, "
        f"the same pipeline resolves {rd(gt['summary']['c1_x0_exclude']['resolve_rate'])} of a "
        f"{gt['n_genomes']:,}-organism subsample, with completeness-invariance intact. "
        "Retention depth, the dominant cause of the amplicon arm's self-exclusion "
        f"abstentions, plays almost no part: only {MAG_CAPPED_EMPTIED_X0[0]} of the "
        f"{MAG_CAPPED_EMPTIED_X0[1]:,} uncontaminated records "
        f"({100 * MAG_CAPPED_EMPTIED_X0[0] / MAG_CAPPED_EMPTIED_X0[1]:.2f}%; "
        f"{MAG_CAPPED_EMPTIED[0]} of {MAG_CAPPED_EMPTIED[1]:,} counting the contaminated grid) "
        f"were both capped at 100 hits and emptied by exclusion, and re-searching {MAG_DEPTH_PROBE[0]} capped "
        f"queries and {MAG_DEPTH_PROBE[1]} controls at depth 2,000 changed {MAG_DEPTH_PROBE[2]} "
        "selections, every one from abstention to an answer."))
    return s


def s18c_gem_design(prs, D):
    """Truth-genome vs probabilistic-genome metabolic models: the design
    (gem_flux_validation/DESIGN.md, Amendment 1)."""
    s = blank(prs)
    G, P = D["gem"], D["gemplan"]
    m = G["meta"]
    nb = sum(v["drawn"] for k, v in P["strata"].items() if not k.startswith("archaea"))
    title(s, "Do probabilistic genomes give the same metabolism?",
          sub="One reconstruction for truth and prediction: only gene content varies")
    flow(s, M, BODY_TOP + 0.2, W - 2 * M, 1.75, [
        ("Genome set", "true source · 16S picks · MAG picks · 2 baselines"),
        ("Merge", "one feature per BV-BRC function"),
        ("Draft", "ModelSEED, template of the true lineage"),
        ("ATP correction", "54 ATP media"),
        ("Gapfill", "glucose minimal"),
        ("Read out", f"{m['n_biolog_scored_media']} Biolog · ATP · pFBA · FVA · prFBA")],
        size=15, gap=0.3)
    cw, gap = (W - 2 * M - 2 * 0.3) / 3, 0.3
    y = BODY_TOP + 2.45
    stat(s, M, y, cw, f"{P['n']}", f"panel organisms ({nb} bacteria, {P['n'] - nb} archaea), "
         "all three markers answering", h=1.7)
    stat(s, M + cw + gap, y, cw, f"{m['n_distinct_models']:,}",
         "models, one per distinct function set", h=1.7)
    stat(s, M + 2 * (cw + gap), y, cw, "8",
         "arms per organism, each scored against its truth model", h=1.7)
    footer(s, "gem_flux_validation/DESIGN.md · ModelSEEDpy c2e31a0 · templates 21a8084 · "
              "Gurobi on CPU")
    pins = P["pins"]
    notes(s, (
        "The 16S and MAG validations score the selected reference genomes against the source at "
        "the gene level; this asks whether the object prFBA actually simulates, the metabolic "
        "model, behaves like the truth. For each organism a GEM is built from the true source "
        "genome and from eight other genome sets by one procedure, so that only gene content "
        "varies: full-length 16S and V4 under self-exclusion at 0.987 (the primary 16S arms) and "
        "under self-inclusion (near-ceiling), the 100% and 50% complete synthetic MAGs under "
        "the ANI-95 exclusion, and two baselines, another genus of the same family and another "
        f"phylum on the same template. The sample is {P['n']} of the {P['pool']:,} panel "
        "organisms for which both 16S arms and the complete MAG answer under self-exclusion "
        f"({nb} bacteria stratified by template and V4 selection size, plus every archaeon), so "
        "every number is conditional on all three answering. The 16S selections were recomputed "
        f"and match the stored ones in {P['checks']['s16_vs_prfba_selection']['match']} of "
        f"{P['checks']['s16_vs_prfba_selection']['n']} lists, the MAG picks' anchor genome and "
        "selection size in "
        f"{P['checks']['mag_vs_stored_cells']['match']} of {P['checks']['mag_vs_stored_cells']['n']}. "
        "Procedure: one feature per BV-BRC function string, the released draft rule, the "
        "template of the source's true lineage for every arm, MSATPCorrection on the 54 ATP "
        "media, MSGapfill with its reversals, ModelSEEDpy "
        f"{pins['modelseedpy_commit']}, templates {pins['templates_commit']}. Two departures from "
        "the phenotype readout, both fixed after a truth-only pilot of 15 genomes and before any "
        "probabilistic model was built: gapfilling on glucose minimal, because complete-medium "
        "gapfilling leaves the Biolog panel dead (0 of 329 media grow), and integrating the "
        "gapfiller's auto-sink demand reactions, without which 4 of 5 gram-positive pilot truth "
        "models could not grow on glucose (the biotin-synthesis byproduct cpd02701 needs a "
        "sink). Gates: gapfill succeeds, no biomass or ATP from water and protons, growth on "
        "glucose, no ATP on "
        "the empty medium; a gated truth model makes the organism unscoreable. "
        f"Biolog is scored on {m['n_biolog_scored_media']} media: the six that offer no "
        "compound beyond the glucose gapfill medium are dropped, "
        + ("since every model built grows on five of them "
           if m['nontest_growth']['n_positive_on_all'] == m['nontest_growth']['n_models'] else
           "since nearly every model built grows on five of them ")
        + f"({m['nontest_growth']['n_positive_on_all']:,} of "
        f"{m['nontest_growth']['n_models']:,} grow on all five). This media rule, the 45-test "
        "family and the abstention of the same-family baseline where the NCBI family is "
        "unassigned are Amendment 2, a scoring change made during the main run after a code "
        "review, with partial medians over 19 to 29 organisms seen (DESIGN.md); the as-planned "
        "score over all 329 media is reported beside it (median full-length 16S "
        f"{rd(G['arms']['s16_fl_excl']['metrics']['biolog_jaccard_329']['median'], 2)}, V4 "
        f"{rd(G['arms']['s16_v4_excl']['metrics']['biolog_jaccard_329']['median'], 2)}, same "
        f"family {rd(G['arms']['null_family']['metrics']['biolog_jaccard_329']['median'], 2)}, "
        "other phylum "
        f"{rd(G['arms']['null_template']['metrics']['biolog_jaccard_329']['median'], 2)})"
        + gem_329_changes(G) + ". "
        f"{m['n_models_built']:,} model builds ({m['n_distinct_models']:,} distinct), one CPU "
        "core each, on Gurobi. Gapfilling and ATP correction (about 90% of a model's time) have no "
        "GPU path; MSCommunity's batched GPU LP solver was tried on the 329 Biolog growth LPs "
        "and did not converge on these models (growth called wrongly on 83 to 322 of 329, "
        "slower than Gurobi), so every LP runs on Gurobi. The genome sets are exact-tie union "
        f"builds, PrGR's gene content before {VOTE_DEFAULT_ISO}. Limit found on 2026-12-21: in "
        "this ModelSEEDpy version the gapfiller's ATP screen blocks only its own test reaction, "
        "which cost 31 of the 200 truth models and also affects models that pass (see the slide "
        f"on the gapfill screen). {WHOLE_STRINGS}"))
    return s


GEM_ARMS = [("s16_fl_excl", "Full-length\n16S"), ("s16_v4_excl", "V4\n16S"),
            ("mag_c100_excl", "MAG\n100%"), ("null_family", "Same family,\nother genus"),
            ("null_template", "Same template,\nother phylum")]


def pct0(x):
    """A percentage to whole points, halves rounded up (as gem_flux_validation/scripts/paper_text.py)."""
    from decimal import Decimal, ROUND_HALF_UP
    return str(Decimal(repr(x)).quantize(Decimal("1"), rounding=ROUND_HALF_UP))


def rho2(x):
    """A correlation for the GEM slides; undefined (constant input) prints as n/a."""
    return "n/a" if x is None else rd(x, 2)


def deck_period_end(D):
    """The last month the update decks cover: December once the GEM comparison is scored."""
    return "December" if D.get("gem") is not None else "November"


def gem_q(r):
    """One paired GEM test for the notes: median difference, organisms, BH q."""
    qv = r["q_bh"]
    qs = ("q < 0.001" if qv < 1e-3 else f"q = {qv:.3f}" if qv < 0.1 else f"q = {qv:.2f}")
    md_ = (f"median difference {sg(r['median_diff'])}" if r["median_diff"] != 0 else
           f"median difference 0, mean {sg(r['mean_diff'])}")
    return f"{md_} over {r['n']} organisms, {qs}"


def gem_329_changes(G):
    """The growth-set calls the as-planned 329-media score changes (score.py paired_329)."""
    P3 = G.get("paired_329") or {}
    short = {"s16_fl_excl": "full-length 16S", "s16_v4_excl": "V4", "mag_c100_excl": "MAG 100%",
             "mag_c50_excl": "MAG 50%", "s16_fl_incl": "full-length 16S self-included",
             "s16_v4_incl": "V4 self-included", "null_family": "the same-family baseline",
             "null_template": "the other-phylum baseline"}
    out = []
    for k, r in P3.items():
        if not k.startswith("biolog_jaccard_329|"):
            continue
        r0 = G["paired"][k.replace("biolog_jaccard_329", "biolog_jaccard")]
        if gem_call(r) != gem_call(r0):
            a, b = k.split("|")[1].split("-", 1)
            out.append(f"{short[a]} against {short[b]} is no longer "
                       + {"ahead": "ahead", "behind": "behind", "nd": "indistinguishable"}[gem_call(r0)]
                       + f" ({gem_q(r)})")
    if not P3:
        return ""
    return ("; on that score every growth-set call stands" if not out else
            "; on that score " + "; ".join(out) if len(out) <= 4 else
            f"; on that score {len(out)} growth-set calls change (summary.json paired_329)")


def gem_call(r):
    """The paper's call: q < 0.05 over at least 5 organisms, direction from the median
    difference, the mean breaking a zero median (gem_flux_validation/scripts/paper_text.py)."""
    if r.get("q_bh") is None or r.get("n", 0) < 5 or r["q_bh"] >= 0.05:
        return "nd"
    d = r.get("median_diff") or 0.0
    s = d if d != 0 else (r.get("mean_diff") or 0.0)
    return "ahead" if s > 0 else "behind" if s < 0 else "nd"


def gem_figures(D):
    """Every number of the GEM flux result slide (gem_flux_validation/data/main/summary.json)."""
    G = D["gem"]
    A, meta = G["arms"], G["meta"]
    med = lambda arm, m: A[arm]["metrics"][m]["median"]  # noqa: E731
    pr = lambda m, a, b: G["paired"][f"{m}|{a}-{b}"]  # noqa: E731
    gr = meta["gate_rate_all_organisms"]
    scoreable = meta["org_status"].get("ok", 0)
    meth = ("s16_fl_excl", "s16_v4_excl", "mag_c100_excl")
    primary = ("biolog_jaccard", "flux_glc_internal", "flux_glc_exchange")

    def ahead(r):
        # the paper's call (gem_flux_validation/scripts/paper_text.py): q < 0.05 over at least
        # 5 organisms, direction from the median difference, the mean breaking a zero median
        if r.get("q_bh") is None or r.get("n", 0) < 5 or r["q_bh"] >= 0.05:
            return False
        d = r.get("median_diff") or 0.0
        return d > 0 or (d == 0 and (r.get("mean_diff") or 0.0) > 0)
    beats = all(ahead(pr(m, a, nul)) for m in primary for a in meth
                for nul in ("null_family", "null_template"))
    # arms ahead of both baselines on every primary readout, and the comparisons that are not
    ahead_all = [a for a in meth if all(ahead(pr(m, a, nul)) for m in primary
                                        for nul in ("null_family", "null_template"))]
    misses = [(a, nul, m) for a in meth for nul in ("null_family", "null_template")
              for m in primary if not ahead(pr(m, a, nul))]
    fl_beats_fam = all(ahead(pr(m, "s16_fl_excl", "null_family")) for m in primary)
    incl = {a: min(med(a, m) for m in ("biolog_jaccard", "flux_glc_internal"))
            for a in ("s16_fl_incl", "s16_v4_incl")}
    loops = sum(g["gated"].get(k, 0) for g in gr.values() for k in ("sanity_gate", "gs_atp_empty"))
    allg = sum(sum(g["gated"].values()) for g in gr.values())
    return {"G": G, "A": A, "meta": meta, "med": med, "pr": pr, "gr": gr, "beats": beats,
            "fl_beats_fam": fl_beats_fam, "loop_share": loops / allg if allg else 1.0,
            "loops": loops, "allg": allg,
            "scoreable": scoreable,
            "rho": G["f1_spearman_pooled_excl_and_nulls"]["flux_glc_internal"],
            "rho_b": G["f1_spearman_pooled_excl_and_nulls"]["biolog_jaccard"],
            "n_inf": meta["truth_biolog_informative"], "incl": incl,
            "ahead_all": ahead_all, "misses": misses}


def s18d_gem_result(prs, D):
    """Truth-genome vs probabilistic-genome metabolic models: the result
    (gem_flux_validation/data/main/summary.json, scored under Amendment 2)."""
    s = blank(prs)
    f = gem_figures(D)
    A, med, pr, gr = f["A"], f["med"], f["pr"], f["gr"]
    beats = f["beats"]
    short = {"s16_fl_excl": "Full-length 16S", "s16_v4_excl": "V4", "mag_c100_excl": "MAG"}
    aa = f["ahead_all"]
    title(s, "Predicted models sit closer to truth than baselines" if beats else
          (" and ".join(short[a] for a in aa) + " models beat both baselines") if aa else
          "Predicted models against truth and baselines",
          sub=f"{f['scoreable']} organisms with a usable truth model · self-excluded arms · "
              "medians over organisms")
    ch = vbar(s, M, BODY_TOP + 0.05, 7.6, 4.45, [lab for _, lab in GEM_ARMS],
              [("Biolog growth calls (Jaccard)", [med(a, "biolog_jaccard") for a, _ in GEM_ARMS]),
               ("Glucose pFBA fluxes (Ruzicka)", [med(a, "flux_glc_internal")
                                                  for a, _ in GEM_ARMS])],
              fmt="0.00", vmin=0, vmax=1.12, gap=70, colors=[TEAL, AMBER], cat_size=11)
    chart_title(ch, "Agreement with the truth genome's model (1 = identical)")
    x2 = 8.45
    w2 = W - M - x2
    stat(s, x2, BODY_TOP + 0.05, w2, f"ρ = {rho2(f['rho']['rho'])}",
         "gene-capture F1 vs flux agreement, excluded arms and baselines", h=1.2)
    stat(s, x2, BODY_TOP + 1.55, w2,
         f"{pct0(100 * gr['truth']['pass'] / gr['truth']['built'])}% / "
         f"{pct0(100 * gr['s16_fl_excl']['pass'] / gr['s16_fl_excl']['built'])}%",
         "truth / full-length models pass; the rest fail through a software bug", h=1.2)
    status_chip(s, "PROVISIONAL: TWO MODEL FAULTS")
    stat(s, x2, BODY_TOP + 3.05, w2, f"{f['n_inf']} of {f['scoreable']}",
         "truth models that grow on any scored Biolog medium", h=1.2)
    rho_ok = all(r["rho"] is not None and r["rho"] >= 0.5 for r in (f["rho"], f["rho_b"]))
    mtxt = {"biolog_jaccard": "growth", "flux_glc_internal": "internal flux",
            "flux_glc_exchange": "exchange flux"}
    ntxt = {"null_family": "same family", "null_template": "other phylum"}
    nshort = {"s16_fl_excl": "full-length 16S", "s16_v4_excl": "V4",
              "mag_c100_excl": "the complete MAG"}  # mid-sentence names for the notes
    nntxt = {"null_family": "same-family", "null_template": "other-phylum"}
    nmtxt = {"biolog_jaccard": "growth sets", "flux_glc_internal": "internal fluxes",
             "flux_glc_exchange": "exchange fluxes"}
    def behind(r):
        return (r.get("q_bh") is not None and r["q_bh"] < 0.05 and r.get("n", 0) >= 5
                and ((r.get("median_diff") or 0) < 0
                     or ((r.get("median_diff") or 0) == 0 and (r.get("mean_diff") or 0) < 0)))
    miss = ("; ".join(f"{short[a]} {'<' if behind(pr(m, a, n)) else '≈'} {ntxt[n]} on {mtxt[m]}"
                      for a, n, m in f["misses"])
            if 0 < len(f["misses"]) <= 2 else "")
    v4_exch = f["misses"] and all(a == "s16_v4_excl" and n == "null_family"
                                  and m == "flux_glc_exchange" for a, n, m in f["misses"])
    takeaway(s, ("Gene capture carries through to growth and flux" if beats and rho_ok else
                 "Gene capture carries through; V4 leads its family baseline only slightly"
                 if rho_ok and v4_exch else
                 (("Gene capture carries through · " if rho_ok else "") + miss) if miss else
                 "Each arm's model, scored against the truth genome's"),
             M, BODY_TOP + 4.8, W - 2 * M, h=0.45)
    footer(s, f"Medians · gene content: exact-tie union, before {VOTE_DEFAULT} · Biolog over "
              "truth-informative organisms · gem_flux_validation/data/main/summary.json")
    G, meta = f["G"], f["meta"]

    def q(m, a, b):
        return gem_q(pr(m, a, b))

    def ci(arm, m):
        d = A[arm]["metrics"][m]
        c = d.get("median_ci") or [None, None]
        return f"{rd(d['median'])} [{rd(c[0])}, {rd(c[1])}], n = {d['n']}"

    pw = G["prfba_weighting"]["s16_fl_excl"]["internal"]
    tp = G["truth_profile"]
    notes(s, (
        "Each organism's truth model is compared with the model built, by the same procedure, "
        "from each arm's genome set; bars are medians over organisms. "
        "Biolog Jaccard (growth-positive media sets, over organisms whose truth model grows on "
        f"at least one of the {meta['n_biolog_scored_media']} scored Biolog media): "
        + "; ".join(f"{lab.replace(chr(10), ' ')} {ci(a, 'biolog_jaccard')}"
                    for a, lab in GEM_ARMS) + ". "
        "Glucose flux Ruzicka (signed, internal reactions): "
        + "; ".join(f"{lab.replace(chr(10), ' ')} {ci(a, 'flux_glc_internal')}"
                    for a, lab in GEM_ARMS) + ". "
        f"Against the same-family baseline, full-length 16S: Biolog "
        f"{q('biolog_jaccard', 's16_fl_excl', 'null_family')}, flux "
        f"{q('flux_glc_internal', 's16_fl_excl', 'null_family')}; MAG 100%: Biolog "
        f"{q('biolog_jaccard', 'mag_c100_excl', 'null_family')}, flux "
        f"{q('flux_glc_internal', 'mag_c100_excl', 'null_family')}. "
        f"Full-length 16S against V4: Biolog {q('biolog_jaccard', 's16_fl_excl', 's16_v4_excl')}, "
        f"flux {q('flux_glc_internal', 's16_fl_excl', 's16_v4_excl')} "
        f"(Benjamini-Hochberg over {G['paired']['biolog_jaccard|s16_fl_excl-null_family']['family_size']} "
        "declared tests). "
        "Over the cells of the self-excluded 16S arms, the complete MAG and the two baselines, "
        "the PGFam F1 of an arm's references correlates with its model's flux agreement "
        f"(Spearman {rho2(f['rho']['rho'])}, {f['rho']['n']} cells of {f['rho']['n_organisms']} "
        f"organisms; with Biolog Jaccard {rho2(f['rho_b']['rho'])}); cells of one organism are not "
        "independent, so this is descriptive. "
        f"{f['n_inf']} of {f['scoreable']} truth models grow on any scored Biolog medium "
        f"(median {tp['biolog_npos']['median']:g} of {meta['n_biolog_scored_media']} media"
        + ("; a glucose-gapfilled ModelSEED model grows on few other single carbon, nitrogen, "
           "phosphorus or sulfur sources"
           if tp['biolog_npos']['median'] <= 0.1 * meta['n_biolog_scored_media'] else "")
        + "), so Biolog agreement is scored only on the informative organisms. "
        "Provisional: the gate failures are a software fault, not biology. In ModelSEEDpy "
        "c2e31a0 the gapfiller's ATP screen blocks only its own test reaction, so energy loops "
        "enter unscreened; it costs 31 of the 200 truth models, and models that pass are affected "
        "too. This comparison is to be rebuilt after the 10,000-genome panel, and its absolute "
        "agreement values will move (see the slides on the "
        f"10,000-genome panel and the gapfill screen). {WHOLE_STRINGS} "
        "Absolute values also carry solver noise: 40 "
        "truth models of the 10,000-genome panel re-solved with their reactions in another order "
        "agree with their own stored fluxes at a mean of 0.94 and a minimum of 0.61. "
        "MAG against V4 (Amendment 4, 2026-12-11): the MAG model stays significantly ahead down to "
        "0.2% completeness, the last level with 20 or more pairs, but part of that lead comes from "
        "the two exclusion rules: for 118 of 169 organisms the complete MAG's pick is a genome that "
        "V4's rule had removed, and on the other 51 the median differences are 0 (data/lowc/"
        "RESULTS_lowc.md). "
        "Gates (gapfill succeeds, no biomass or ATP from nothing, growth on glucose, no ATP on "
        f"the empty medium) pass for {gr['truth']['pass']} of {gr['truth']['built']} truth models and "
        f"{gr['s16_fl_excl']['pass']} of {gr['s16_fl_excl']['built']} full-length 16S models; "
        + ("no model fails them. " if not f["allg"] else
           ("every failure is an ATP loop" if f["loops"] == f["allg"] else
            f"{f['loops']} of the {f['allg']} gate failures are ATP loops")
           + ((f", and switching off the reactions the glucose gapfill added removes the loop from "
               + (f"every one of the {D['gemloops']['n_models']} distinct gated models"
                  if D["gemloops"]["n_loop_needs_added"] == D["gemloops"]["n_models"] else
                  f"{D['gemloops']['n_loop_needs_added']} of the "
                  f"{D['gemloops']['n_models']} distinct gated models")
               + ", so the pinned gapfiller returns solutions that fail its own empty-medium "
               "test. ") if D.get("gemloops") else
              " of the kind the pilot traced to reactions the glucose gapfill added. "))
        + "; ".join(f"{lab} with the source present: median {rd(med(a, 'biolog_jaccard'), 2)} on "
                    f"Biolog and {rd(med(a, 'flux_glc_internal'), 2)} on flux"
                    for a, lab in (("s16_fl_incl", "Full-length 16S"), ("s16_v4_incl", "V4")))
        + " (the near-ceiling arms). "
        "The prFBA weighting itself (shipped weights against equal weights, full-length 16S, "
        f"two or more genomes) changes glucose flux agreement by {sg(pw['median'])} at the median "
        f"over {pw['n']} organisms. "
        + (("Against the baselines on growth sets, internal and exchange fluxes, "
            + " and ".join(nshort[a] for a in f["ahead_all"])
            + (" is" if len(f["ahead_all"]) == 1 else " are") + " ahead in every test; "
            + ("the one that is not: " if len(f["misses"]) == 1 else "the tests that are not: ")
            if f["ahead_all"] else
            "Against the baselines on growth sets, internal and exchange fluxes, the tests that "
            "do not find the arm ahead: ")
           + "; ".join(f"{nshort[a]} against the {nntxt[n]} baseline on {nmtxt[m]} "
                       f"({q(m, a, n)})" for a, n, m in f["misses"]) + ". " if f["misses"] else
           "Every arm is ahead of both baselines in every test of growth sets, internal and "
           "exchange fluxes. ")
        + ("Growth sets scored as planned, over all 329 Biolog media (a sensitivity added after "
           "the results were known)" + gem_329_changes(f["G"]) + ". "
           if f["G"].get("paired_329") else "")
        + "Design and amendments: gem_flux_validation/DESIGN.md."))
    return s


def s19_two_panel(prs, D):
    s = blank(prs)
    title(s, "The coverage gap is emptied records",
          sub=f"Full-length 16S · self-exclusion at τ = 0.987 · a {DEPTH}-hit record")
    P = ("original", "kmeans", "random")
    sfx = D["tp3"]["meta"].get("suffix") or ""          # which rule scored the three trees
    rule = ("legacy reducer" if sfx.endswith("_legacy") else
            "exact-tie union" if sfx else "mixed rules")
    cov = tp3_cell(D, "FullLength16S", "exclude_0.987", "genecap_coverage")
    unc = {p: 100 * (1 - cov[p]["crude"]) for p in P}
    E = D["tp3_emptied"]
    surv = ({p: 100 * E["panels"][p]["survivors"]["non_ok_rate"] for p in P} if E else
            {p: 100 * (unc[p] - EMPTIED[p]) / (100 - EMPTIED[p]) for p in P})
    ch = vbar(s, M, BODY_TOP + 0.05, 7.75, 5.0, ["Taxonomy-stratified", "k-means",
                                                  "Uniform random"],
              [("Uncovered (1 − coverage)", [unc[p] for p in P]),
               ("Record emptied by exclusion", [EMPTIED[p] for p in P])],
              fmt='0.0"%"', vmin=0, vmax=40, colors=[MUTED, DEEP])
    ch.value_axis.tick_labels.number_format = '0"%"'
    ch.value_axis.tick_labels.number_format_is_linked = False
    x, w = M + 7.75 + 0.3, W - M - (M + 7.75 + 0.3)
    stat(s, x, BODY_TOP + 0.3, w, f"{min(surv.values()):.1f}–{max(surv.values()):.1f}%",
         "uncovered where the record survives, on every panel", h=1.85)
    stat(s, x, BODY_TOP + 0.3 + 2.15, w,
         f"{SELF_TOP20['original']:.1f}% vs {SELF_TOP20['random']:.1f}%",
         f"source genome among its {DEPTH} hits, stratified vs random", h=1.85)
    footer(s, f"Record depth {DEPTH} · {rule} · coverage = gene capture, crude")
    # uncovered = abstained unless a selected reference carries no gene families
    roots = (D["tp3"]["meta"].get("roots") or {}).values()
    nogf = sum(json.load(open(os.path.join(REPO, os.path.basename(r), "data",
                                           "gene_capture_by_region.json")))
               ["_meta"]["outcome_counts_total"]["exclude_0.987"][k]
               for r in roots for k in ("pred_empty", "pgfam_missing"))
    gf = (" Uncovered is one minus crude gene-capture coverage, which on these trees is the "
          "abstentions alone: " + ("no cell" if nogf == 0 else f"only {nogf:,} cells")
          + " on any panel selects a reference without gene families.") if roots else ""
    clo = "; ".join(f"1 − {rd(EMPTIED[p] / 100)} = {rd(1 - EMPTIED[p] / 100)} against "
                    f"{rd(cov[p]['crude'])}" for p in ("random", "kmeans", "original"))
    # the largest residual of that arithmetic, in points (was hard-coded "a point and a half",
    # which the re-scored values exceed: 2.3 points for the original panel)
    resid_pts = max(100 * abs(round(1 - EMPTIED[p] / 100, 3) - round(cov[p]["crude"], 3))
                    for p in ("random", "kmeans", "original"))
    if E:
        cp = {k: E["tests"]["cmh_survivor_strata"][f"original_vs_{k}"]["p"]
              for k in ("random", "kmeans")}
        ptxt = (f"Cochran-Mantel-Haenszel p = {rd(cp['random'])} stratified against random, "
                f"{rd(cp['kmeans'], 2)} against k-means")
        most = max(surv, key=surv.get) == "original"
        std = E["tests"].get("standardised_non_ok_rate") or {}
        fis = E["tests"]["survivors_pairwise"]["original_vs_random"]["fisher_p"]
        std_most = max(std, key=std.get) if std else None
        PANEL_NAME = {"original": "stratified", "kmeans": "k-means", "random": "random"}
        # since the 2026-11 re-score (most gene-less survivors became answers) the rates are
        # lower and the CMH tests no longer separate the panels: say which holds, and name
        # the test each significance statement refers to
        cmh = (" Crude, the surviving-record rates run opposite to the coverage gap, the "
               "best-covered stratified panel leaving the most survivors uncovered"
               if most else " The surviving-record rates do not follow the coverage gap")
        if std and std_most != max(surv, key=surv.get):
            cmh += (", but standardized to the pooled mix of deleted-hit strata the "
                    f"{PANEL_NAME.get(std_most, std_most)} panel leaves the most ("
                    + ", ".join(f"{PANEL_NAME.get(k, k)} {rd(100 * v, 1)}%"
                                for k, v in sorted(std.items(), key=lambda kv: -kv[1])) + ")")
        cmh += (f" ({ptxt})." if cp["random"] < 0.05 else
                f"; the unstratified Fisher test separates the stratified and random panels "
                f"(p = {rd(fis)}), but stratified by the number of deleted hits the panels do not "
                f"differ significantly ({ptxt}).")
    else:
        cmh = ""
    notes(s, (
        "On full-length 16S under self-exclusion at τ = 0.987, with all three panels scored "
        f"at record depth {DEPTH} under the {rule}, self-exclusion deletes all {DEPTH} "
        f"retained hits for {EMPTIED['original']}% of stratified-panel queries, "
        f"{EMPTIED['kmeans']}% of k-means and {EMPTIED['random']}% of random. Where the "
        f"record survives, only {surv['original']:.1f}%, {surv['kmeans']:.1f}% and "
        f"{surv['random']:.1f}% go uncovered; where it is emptied, every query goes uncovered "
        f"by construction, with no evidence either way about rank {DEPTH + 1}.{gf} So the "
        f"cross-panel coverage difference is, to within {resid_pts:.1f} points, the difference in "
        f"how often the record empties: {clo}.{cmh} Self-inclusion is panel-dependent for a "
        "related "
        f"reason: the source genome is among its amplicon's {DEPTH} retained hits for "
        f"{SELF_TOP20['original']}% of amplicons on the stratified panel but "
        f"{SELF_TOP20['kmeans']}% and {SELF_TOP20['random']}% on the k-means and random "
        "panels. The misses are exact ties filling the whole record "
        f"({SELF_SAT['original']}%, {SELF_SAT['kmeans']}% and {SELF_SAT['random']}% of "
        "amplicons) or the source's sequence credited to another genome by the index, which "
        f"keeps one genome per distinct sequence ({SELF_CRED['original']}%, "
        f"{SELF_CRED['kmeans']}% and {SELF_CRED['random']}%). A miss still finds an "
        "exact-identity relative, but a different genome, so self-inclusion on a "
        "database-representative panel mixes true self-recovery with recovery of a "
        "16S-identical neighbor."))
    return s


def s20_panel_space(prs, D):
    s = blank(prs)
    title(s, "Stratified over-samples sparse space; random does not",
          sub="Where each panel's picks fall, from the sparsest tenth of 16S space to the densest")
    d = D["dec3"]
    cw = 8.6
    ch = vbar(s, M, BODY_TOP + 0.05, cw, 4.35, [str(i) for i in range(1, 11)],
              [("All sequences", d["population"]), ("Taxonomy-stratified", d["og"]),
               ("k-means", d["km"]), ("Uniform random", d["rnd"])],
              fmt="0%", vmin=0, vmax=0.27, gap=35, axis=True, cat_size=12,
              colors=[RGBColor(0xA7, 0xB8, 0xBC)] + [PANEL_COLORS[p]
                                                     for p in ("original", "kmeans", "random")])
    for sr in ch.series:
        no_labels(sr)                                       # 40 bars: read against the axis
    ch.value_axis.major_unit = 0.05
    ch.value_axis.tick_labels.number_format = "0%"
    ch.value_axis.tick_labels.number_format_is_linked = False
    chart_title(ch, "Share of picks by density decile (1 = sparsest)")
    # three_panel/plot_space_three.py --slide draws four panels; two of its maps, cropped
    img = os.path.join(REPO, "three_panel", "F_panel_space_three_slide.png")
    ix, iw, ih = M + cw + 0.45, 1.8, 2.0
    for i, (left, right, lab, p) in enumerate(((0.0, 0.195, "Stratified picks", "original"),
                                               (0.4844, 0.6794, "Random picks", "random"))):
        pic = s.shapes.add_picture(img, Inches(ix), Inches(BODY_TOP + 0.05 + i * 2.35), Inches(iw),
                                   Inches(ih))
        pic.crop_left, pic.crop_right = left, 1 - right
        pic.crop_top, pic.crop_bottom = 0.11, 0.26
        pic.name = f"Map: {lab}"
        para(textbox(s, ix + iw + 0.12, BODY_TOP + 0.75 + i * 2.35, 0.95, 0.6), lab, size=13,
             bold=True, color=PANEL_COLORS[p], first=True, space_after=0)
    sp = lambda k: 100 * sum(d[k][:2])        # noqa: E731  two sparsest deciles
    takeaway(s, f"Two sparsest deciles: {sp('og'):.0f}% of stratified picks, "
                f"{sp('rnd'):.0f}% of random, {sp('population'):.0f}% of sequences",
             M, 6.15, W - 2 * M, h=0.45)
    footer(s, f"Local density in the full 1024-d embedding, not the map · {d['n_og']:,} of the "
              f"stratified panel's 10,000 picks are on the map; all k-means and random picks are")
    pop = [100 * v for v in d["population"]]
    notes(s, (
        "Each panel's picks are placed on density deciles of the "
        f"{D['knn']['n']:,} clusterable full-length 16S sequences. Density is the cosine "
        "distance to the 21st nearest neighbor in the full 1024-dimensional embedding, not "
        "in the UMAP projection, which keeps neighborhoods but not densities; the ranking is "
        f"stable in k (Spearman {D['knn']['spearman_21_50']:.3f} between k = 21 and k = 50). "
        f"The stratified panel over-weights the sparse space hardest: {sp('og'):.1f}% of its "
        f"on-frame picks come from the two sparsest deciles, which hold "
        f"{sp('population'):.1f}% of sequences, against {sp('km'):.1f}% for k-means. The "
        f"random panel tracks the population: {sp('rnd'):.1f}% from the two sparsest "
        f"deciles, and {100 * d['rnd'][9]:.1f}% of its picks in the densest decile against "
        f"the population's {100 * d['population'][9]:.1f}% (stratified "
        f"{100 * d['og'][9]:.1f}%, k-means {100 * d['km'][9]:.1f}%). The dense deciles are "
        "where a handful of species carry thousands of near-identical operons, which is "
        "where self-exclusion empties a record, as the next slides show. The gray bars "
        "are each decile's share of all sequences: the density measure is heavily tied, so "
        f"the deciles hold {min(pop):.1f}–{max(pop):.1f}% of sequences rather than 10% each. "
        f"Only {d['n_og']:,} of the stratified panel's organisms are on frame (the rest have "
        "short or atypical 16S, or a sequence the index credits to no admissible taxon). The "
        "manuscript's version of this figure (F16) still shows only the stratified and k-means "
        "panels."))
    return s


# ----------------------------------------- the controlled, shared-reference arm
def s15_kfold_design(prs, D):
    """The controlled design as one flow: panel, blocked folds, one reference, one key."""
    s = blank(prs)
    title(s, "A controlled test: one reference, one answer key",
          sub="Both methods are built on, and scored in, BV-BRC's annotation")
    g, f, kp = D["kg"], D["kf"], D["kplan"]
    mg = g["meta"]
    cg = g["contrasts"]["prfba_nestedcv__vs__picrust2"]["ec"]
    cf = f["contrasts"]["prfba_nestedcv__vs__picrust2"]["ec"]
    ref = g["headline"]["reference_density_genomes"]
    sesoi = mg["frozen"]["sesoi_delta_f1"]
    n_base = sum(1 for k in g["arms"] if k.startswith("base_"))
    flow(s, M, BODY_TOP + 0.4, W - 2 * M, 1.6, [
        (f"{mg['n_eligible']:,} genomes", "dereplicated panel"),
        (f"{mg['n_folds']} folds", "genera held out"),
        (f"{ref:,} references", "median, shared by both"),
        ("2 methods", "PICRUSt2 rebuilt on the shared set"),
        ("1 answer key", "BV-BRC ECs")], size=17, gap=0.36)
    for i, (v, lab, col) in enumerate([
            (f"{mg['n_cells_scored']:,}", "scored cells", TEAL),
            (f"{cg['bootstrap_n_groups']:,}", "holdout groups", TEAL),
            (f"{sesoi}", "smallest F1 change that counts, set beforehand", AMBER_TXT)]):
        card = stat(s, M + i * 4.144, BODY_TOP + 2.6, 3.845, v, lab, color=col, h=2.0,
                    vsize=40)
        for p in card.text_frame.paragraphs:          # centered, like the flow above
            p.alignment = PP_ALIGN.CENTER
    footer(s, f"Leave-genus-out, the primary rank; leave-family-out adds "
              f"{f['meta']['n_cells_scored']:,} cells in {cf['bootstrap_n_groups']} groups")
    winners = {v["inner_winner"] for blk in (g, f) for v in blk["nested_cv"].values()
               if isinstance(v, dict)}
    notes(s, (
        "This is the experiment the dialect slide said was needed: both methods are confined, "
        f"fold by fold, to one species-dereplicated reference ({ref:,} genomes, median per "
        "fold; PICRUSt2's alignment, tree and trait table rebuilt from it with its own tooling) "
        "and scored in one EC vocabulary, BV-BRC's, against the same truth. "
        "Holdout blocks are the connected components of a leakage graph joining genomes that "
        "share a genus, an identical amplicon or a 16S identity of at least "
        f"{mg['frozen']['tau_amplicon']}, packed into {kp['k']} folds; the planned "
        f"{mg['frozen']['k_folds']} were impossible because the largest component holds "
        f"{100 * kp['largest_component'] / kp['n_eligible']:.1f}% of the "
        f"{kp['n_eligible']:,} eligible genomes. "
        f"Leave-genus-out is primary ({mg['n_cells_scored']:,} scored cells, cluster bootstrap "
        f"over {cg['bootstrap_n_groups']:,} holdout groups, effective n {cg['n_eff']:,}); "
        f"leave-family-out is secondary ({f['meta']['n_cells_scored']:,} cells, "
        f"{cf['bootstrap_n_groups']} groups, effective n {cf['n_eff']:,}). "
        f"The smallest effect of interest ({sesoi} population F1), the selection mode, the "
        "controls and the exit criteria were fixed before the run; leave-one-fold-out "
        "selection chose the "
        + (f"{winners.pop()} reducer in every fold at both ranks"
           if len(winners) == 1 else "mode per fold") +
        ", so the arm the next slide calls PrGR, pre-registered, is that rule. "
        f"The {n_base} baselines are a constant (the most prevalent ECs), nn1 (copy the top-ranked "
        "surviving reference), a family donor (a random same-family genome), random abstain "
        "(PrGR's forced answers declined at random to its coverage) and clade-max (the best "
        "genome of the nearest surviving clade, chosen against the truth: an oracle bound). "
        f"Panel caveat: an HMM check finds {D['hmm']['n_not_16s']} of "
        f"{D['hmm']['n_records']:,} panel records are not 16S and {D['hmm']['n_low_cover']} "
        "cover less than 80% of the model. Sources: region_validation/shared_reference/data/"
        "summary_genus.json, data_family/summary_family.json and data/fold_plan.json."))
    return s


def s16_kfold_result(prs, D):
    """The controlled result: one chart, the gap, and what the design's rule says of it."""
    s = blank(prs)
    title(s, "On one shared reference, PICRUSt2 leads by "
             f"{rd(-D['kg']['contrasts']['prfba_nestedcv__vs__picrust2']['ec']['delta_f1_population'], 2)}",
          sub="EC F1 over all queries · genus held out · both read and are scored in BV-BRC's annotation")
    g, f = D["kg"], D["kf"]
    GRAY = RGBColor(0xA7, 0xB8, 0xBC)
    arms = [("base_clade_max", "Clade-max oracle", GRAY),
            ("picrust2", "PICRUSt2", AMBER),
            ("prfba_nestedcv_forced", "PrGR, forced to answer", TEAL),
            ("base_nn1", "Copy nearest reference", GRAY),
            ("prfba_nestedcv", "PrGR, pre-registered (legacy rule)", TEAL),
            ("prfba_exact_tie", "PrGR, exact-tie (earlier rule)", TEAL),
            ("base_random_abstain", "Random abstain", GRAY),
            ("base_constant", "Constant floor", GRAY)]
    pop = lambda blk, k: blk["arms"][k]["ec"]["population"]["f1"]["value"]   # noqa: E731
    arms.sort(key=lambda a: -pop(g, a[0]))
    ch = hbar(s, M - 0.1, BODY_TOP - 0.05, 8.15, 5.2, [lab for _, lab, _ in arms],
              [pop(g, k) for k, _, _ in arms], colors=[c for _, _, c in arms], fmt="0.000",
              vmin=0.0, vmax=0.9, gap=45)
    ch.value_axis.tick_labels.number_format = "0.0"
    ch.value_axis.tick_labels.number_format_is_linked = False

    cg = g["contrasts"]["prfba_nestedcv__vs__picrust2"]["ec"]
    cf = f["contrasts"]["prfba_nestedcv__vs__picrust2"]["ec"]
    fg = g["contrasts"]["prfba_nestedcv_forced__vs__picrust2"]["ec"]
    cnn = g["contrasts"]["prfba_nestedcv__vs__base_nn1"]["ec"]
    p2nn = g["contrasts"]["picrust2__vs__base_nn1"]["ec"]
    rx = 8.85
    rw = W - M - rx
    stat(s, rx, BODY_TOP, rw, sg(cg["delta_f1_population"]),
         f"PrGR − PICRUSt2, all queries · 95% CI {sg(cg['ci95'][0])} to {sg(cg['ci95'][1])}",
         color=AMBER_TXT, h=1.5)
    # where the sign changes: on the queries PrGR answers, the same exact-tie rule on both designs
    af = D["cons"]["all"]["answered_f1"]
    ans = af["prfba_exact_tie"] - af["picrust2"]
    bf, bp, _ = both_answer_f1(D)
    if not (ans < 0 < bf - bp):
        raise SystemExit("s16_kfold_result: the answered-query contrast no longer changes sign")
    stat(s, rx, BODY_TOP + 1.7, rw, sg(ans),
         f"where PrGR answers, exact-tie rule: as shipped it led by {rd(bf - bp)}",
         color=AMBER_TXT, h=1.5)
    stat(s, rx, BODY_TOP + 3.4, rw, sg(fg["delta_f1_population"]),
         "forced to answer: still behind", color=TEAL, h=1.5)

    # validity: the include-self ceiling control and the phenotype gate (notes only)
    c12_failed = "C12" in (g["headline"].get("hard_controls_failed") or [])
    rule = {v["inner_winner"] for v in g["nested_cv"].values() if isinstance(v, dict)}
    footer(s, f"Top and bottom cards: the pre-registered arm · the default since {VOTE_DEFAULT}, the "
              f"relatives' vote, scores {rd(D['cons']['all']['pop_f1']['CV'])} · "
              f"cluster bootstrap, {cg['bootstrap_n_groups']:,} groups")

    ff = f["contrasts"]["prfba_nestedcv_forced__vs__picrust2"]["ec"]
    c2m = D["ctl"]["C2"]["measured"]
    notes(s, (
        f"Every arm is scored on the same {g['meta']['n_cells_scored']:,} cells against the "
        "same answer key, with abstentions counted as zero. "
        f"PrGR reaches population EC F1 {rd(pop(g, 'prfba_nestedcv'))} against PICRUSt2's "
        f"{rd(pop(g, 'picrust2'))} ({sg(cg['delta_f1_population'])}, 95% CI "
        f"{sg(cg['ci95'][0])} to {sg(cg['ci95'][1])}); forced to answer it reaches "
        f"{rd(pop(g, 'prfba_nestedcv_forced'))} and still trails by "
        f"{rd(abs(fg['delta_f1_population']))}, so about two thirds of the deficit is "
        "abstention and the rest is in the answers. What reverses is the comparison on the queries "
        f"PrGR answers: under the same exact-tie rule it led PICRUSt2 by {rd(bf - bp)} as shipped "
        f"({rd(bf)} against {rd(bp)}, each on its own reference) and trails by {rd(-ans)} here "
        f"({rd(af['prfba_exact_tie'])} against {rd(af['picrust2'])}). Over all queries PrGR was "
        "already narrowly behind as shipped. "
        "The bar the design registered is nn1, copying the single top-ranked surviving "
        f"reference: forced PrGR only ties it ({rd(pop(g, 'prfba_nestedcv_forced'))} against "
        f"{rd(pop(g, 'base_nn1'))}, a margin with no paired test), the abstaining arm falls "
        f"{rd(abs(cnn['delta_f1_population']))} below it, and PICRUSt2 clears it by "
        f"{rd(p2nn['delta_f1_population'])}. "
        f"At leave-family-out the gap widens to {sg(cf['delta_f1_population'])} (forced "
        f"{sg(ff['delta_f1_population'])}) and PrGR's skill score falls to "
        f"{sg(f['arms']['prfba_nestedcv']['ec']['skill_score'], 2)}, a point estimate whose "
        "interval against the prevalence floor spans zero; clade-max is an oracle chosen "
        "against the truth, a ceiling and not a method to beat. "
        f"These numbers do not depend on the as-shipped record depth: each fold ran its own "
        f"alignment at k2 = {g['meta']['frozen']['prfba']['k2']}, and 'PrGR' is the "
        f"{'/'.join(sorted(rule))} rule that leave-one-fold-out selection picked in every fold "
        f"(the exact-tie rule, PrGR's gene content until {VOTE_DEFAULT_ISO}, scores "
        f"{rd(pop(g, 'prfba_exact_tie'))}; the consensus vote that replaced it has its own slides). "
        f"Validity: the include-self ceiling control C2 passes (PrGR source recovery "
        f"{c2m['prfba_source_recovery']:.2f}, PICRUSt2 {rd(c2m['picrust2_mean_ec_f1'])} "
        f"against a soft {c2m['picrust2_soft_threshold']} flag; data_c2/summary_incself.json "
        "and data/controls.json), " + (
            "but the gapfill validity gate C12 fails, so the design's rule marks this "
            "leave-genus-out artifact invalid; no EC number changes, and the next three slides "
            "show why it fails and how the fix would clear it. " if c12_failed else
            f"and the gapfill validity gate C12 passes under {D['amend_text']} (post hoc and "
            "disclosed: corrected templates, the gapfiller's reversals"
            + (" and an updated ModelSEEDpy" if D["amend_label"] == "A-C13" else "") + "), so the "
            "leave-genus-out artifact is valid; rescoring changed no EC number, and the next "
            "three slides show why C12 failed in the pre-registered run and how the fix "
            "cleared it. C12 was run on complete medium; it does not cover gapfilling on "
            "glucose (see the slide on the gapfill screen). ") +
        "Sources: shared_reference/data/summary_genus.json and data_family/summary_family.json."))
    return s


def _cons_ci(v, d=3):
    """'a to b' for a {"est", "ci95"} block, signed."""
    return f"{sg(v['ci95'][0], d)} to {sg(v['ci95'][1], d)}"


def _cons_ci_mag(v, d=3):
    """'a to b' for a {"est", "ci95"} block whose bounds share a sign, in magnitude form (for
    sentences that state the size of a gap: "trails by 0.006 (0.003 to 0.011)")."""
    lo, hi = sorted(abs(x) for x in v["ci95"])
    return f"{rd(lo, d)} to {rd(hi, d)}"


def _card(slide, x, y, w, h, head, body, *, head_color=INK, fill=LIGHT):
    box = rect(slide, x, y, w, h, fill)
    tf = box.text_frame
    tf.margin_left = tf.margin_right = Inches(0.2)
    tf.margin_top = tf.margin_bottom = Inches(0.12)
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    tf.word_wrap = True
    para(tf, head, size=17, bold=True, color=head_color, font=HEAD, first=True, space_after=4)
    para(tf, body, size=15, color=INK, space_after=0)
    return box


def s16b_vote_method(prs, D):
    """The consensus vote's two launch gates (the rule itself is drawn on s06_synthetic; the notes
    here hold the full method)."""
    C = D["cons"]
    lg = D["upd"]["launch"]
    lo, c12 = lg["overall"], lg["c12"]
    if lg["verdict"] != "PASS" or c12["verdict"] != "PASS" or c12["gated"]:
        raise SystemExit("s16b_vote_method: a launch gate no longer passes")
    s = blank(prs)
    title(s, f"The vote lifts gene-family F1 from {rd(lo['f1_union'], 2)} to {rd(lo['f1_vote'], 2)}",
          sub="Its two launch tests, both set beforehand and passed · same hits, same abstentions as "
              "the union")
    ch = vbar(s, M, BODY_TOP + 0.05, 8.3, 4.65, ["F1", "Precision", "Recall"],
              [(f"Exact-tie union (until {VOTE_DEFAULT})",
                [lo["f1_union"], lo["precision_union"], lo["recall_union"]]),
               ("Relatives' vote (the default)",
                [lo["f1_vote"], lo["precision_vote"], lo["recall_vote"]])],
              fmt="0.00", vmin=0, vmax=0.95, gap=70, colors=[RGBColor(0xA7, 0xB8, 0xBC), SEAFOAM],
              cat_size=15, label_size=15)
    chart_title(ch, f"Gene families against the true genome, {lo['n_amplicons']:,} amplicons")
    x2 = 9.3
    stat(s, x2, BODY_TOP + 1.2, W - M - x2, f"{c12['gated']} of {c12['vote_rows']}",
         "models built from the vote, gapfilled on complete medium, make ATP from nothing",
         color=SEA_TXT,
         h=1.9)
    tf = takeaway(s, "Fewer wrong genes for a little less recall", M, BODY_TOP + 4.85, W - 2 * M,
                  h=0.45)
    tf.paragraphs[0].alignment = PP_ALIGN.CENTER
    footer(s, "Launch tests of 17 Dec · 10,000-genome panel, source removed · the vote was designed "
              "post hoc · picrust2_matching_review/CONSENSUS_RUN_RULE.md")
    p1 = C["all"]
    notes(s, (
        "The consensus vote is PrGR's default gene content: adopted as the official method on "
        f"2026-12-16, the 16S builder's default since {VOTE_DEFAULT_ISO}. It was designed, and "
        "first evaluated on the controlled genus-blocked benchmark, after the pre-registered "
        "comparison there had been read, so its evaluation is post hoc. "
        "It uses exactly the neighborhood of the released E3 estimator: the first 100 hits "
        "of the query's record that pass the reliability gate (coverage ≥ 0.90, |SW − edlib| "
        "≤ 0.02) and the 0.865 family floor, one per species, each weighted by "
        "exp(−(id₁ − id)/0.02). For every BV-BRC gene family (PGFam), q is the weighted share "
        "of those relatives whose genome carries it; the predicted gene content is every family "
        "with q ≥ 0.5. ECs are the families' ECs (this map reproduces the truth EC set of all "
        "8,872 panel genomes); reactions are the families' ModelSEED reactions. "
        "q is E3 without its family prior. E3 only prices functions that are already there; "
        "the vote uses q to decide which families are there, so "
        "a family most relatives carry enters although no tied reference carries it, and one "
        "that only a tied reference carries but most relatives lack is dropped. "
        f"Abstention is copied from the exact-tie selector ({100 * C['abstained_share']:.1f}% "
        "of cells), so both answer exactly the same cells. A forced variant, for comparison "
        "with the forced arms and PICRUSt2 at full coverage, answers the declined cells by "
        "voting over the hits that pass the reliability gate without the family floor; when "
        "no hit passes the gate it falls back to the forced legacy selection at equal weights "
        "(3 cells), and when that is empty too it predicts nothing (32 of 63,871 cells). "
        "Gene families, not ECs, are the unit, because the probabilistic genome the vote feeds "
        "must carry genes, with function strings and weights, for the reconstruction and "
        "prFBA's objective to attach reactions and probabilities to; an EC-unit vote scores "
        f"{rd(p1['secondary']['CV_ec_minus_CV_answered']['est'], 4)} higher on answered cells "
        "and is a diagnostic only. "
        "Launched form, the default until 2026-12-30: each voted family takes the function strings of all its features from "
        "the first of its eight highest-weight carriers whose BV-BRC annotation holds it; "
        "functions that the selected references carry only on features without a family are added "
        "unvoted; the released E3 estimate sets the probability; a query "
        "whose vote is empty keeps the union genome. The MAG pipeline's own genomes do not use it "
        "yet. Since 2026-12-30 the default vote counts function strings instead of families (decided 2026-12-23, see the "
        "function-string slide of this section); every result on this and the next slides is the family vote's. "
        "Launch gates (2026-12-17, both pre-declared). Gene capture: on the 10,000-genome panel, "
        f"source removed at 0.987, {lo['n_amplicons']:,} answered and scoreable amplicons, "
        f"gene-family F1 {rd(lo['f1_union'])} to {rd(lo['f1_vote'])} "
        f"({sg(lo['delta_f1'])}, 95% CI {rd(lo['delta_f1_ci95'][0])} to "
        f"{rd(lo['delta_f1_ci95'][1])}; bar: lower bound above −0.005), "
        f"{sg(lg['n1']['delta_f1'])} for one selected genome and {sg(lg['n2+']['delta_f1'])} for "
        "two or more, higher in every region; precision "
        f"{rd(lo['precision_union'])} to {rd(lo['precision_vote'])}, recall "
        f"{rd(lo['recall_union'])} to {rd(lo['recall_vote'])}. Energy: {c12['gated']} of "
        f"{c12['vote_rows']} models built from vote content make ATP or biomass from water and "
        f"protons. These are {c12['genomes']} genomes of the controlled benchmark, not of the "
        "10,000-genome panel, each with its genus held out and each built through two gapfill "
        "pipelines, gapfilled on complete medium (control C12; bar: no truth model and at most 10% of "
        "the models; for glucose, see the slide on the gapfill screen). Rules and results: "
        "GENECAP_GATE_PREDECLARE.md with genecap_vote_gate.json, and C12_VOTE_PREDECLARE.md with "
        "C12_VOTE_RESULT.json. Both depth-100 deployments were rebuilt "
        f"in this form and uploaded to KBase on {KBASE_D100['date_vote']} "
        f"({KBASE_D100['codif']['n']:,} and {KBASE_D100['emilykin']['n']:,} genomes), none failed. "
        "History: a 400-genome pilot (2026-12-09, rule written before its predictions) then "
        "the full run (rule written 2026-12-11 before any prediction outside the pilot); the "
        "kernel itself (K = 100, τ = 0.02) was tuned on these folds for E3, so nothing here is "
        "blind. Manuscript: sections 'Gene content by a weighted vote of "
        "relatives' (Methods) and 'A weighted vote of relatives narrows the controlled gap' "
        "(Results)."))
    return s


def s16c_vote_result(prs, D):
    """The vote on the controlled benchmark's population F1 axis, with the two endpoints."""
    C = D["cons"]
    g = D["kg"]
    pop = lambda k: g["arms"][k]["ec"]["population"]["f1"]["value"]   # noqa: E731
    cp = C["all"]["pop_f1"]
    if abs(cp["prfba_exact_tie"] - pop("prfba_exact_tie")) > 5e-4 or \
            abs(cp["picrust2"] - pop("picrust2")) > 5e-4:
        raise SystemExit("s16c_vote_result: consensus snapshot no longer matches summary_genus")
    s = blank(prs)
    title(s, "Voting narrows the gap; abstention keeps the rest",
          sub="Population EC F1 · leave-genus-out · the same cells as the k-fold result")
    GRAY = RGBColor(0xA7, 0xB8, 0xBC)
    arms = [("Clade-max oracle", pop("base_clade_max"), GRAY),
            ("PICRUSt2", pop("picrust2"), AMBER),
            ("Consensus vote, forced", cp["CV_forced"], SEAFOAM),
            ("Legacy rule, forced", pop("prfba_nestedcv_forced"), TEAL),
            ("Copy nearest reference", pop("base_nn1"), GRAY),
            ("Consensus vote (default)", cp["CV"], SEAFOAM),
            ("Legacy rule (pre-registered)", pop("prfba_nestedcv"), TEAL),
            ("Exact-tie union (earlier rule)", pop("prfba_exact_tie"), TEAL),
            ("Constant floor", pop("base_constant"), GRAY)]
    arms.sort(key=lambda a: -a[1])
    ch = hbar(s, M - 0.1, BODY_TOP - 0.05, 8.15, 5.2, [a[0] for a in arms],
              [a[1] for a in arms], colors=[a[2] for a in arms], fmt="0.000",
              vmin=0.0, vmax=0.9, gap=45)
    ch.value_axis.tick_labels.number_format = "0.0"
    ch.value_axis.tick_labels.number_format_is_linked = False
    a = C["all"]
    P1, P2 = a["P1_CV_minus_exact_tie_pop"], a["P2_CV_minus_picrust2_answered"]
    gp = a["secondary"]["CV_minus_picrust2_pop"]
    rx = 8.85
    rw = W - M - rx
    stat(s, rx, BODY_TOP, rw, sg(P1["est"]),
         f"vote − exact-tie · same cells · CI {_cons_ci(P1)}", color=SEA_TXT, h=1.45)
    fp = C["fp"]["all"]
    stat(s, rx, BODY_TOP + 1.6, rw, sg(fp["P2"]["est"], 4),
         f"vote − PICRUSt2, cells it answers · CI {_cons_ci(fp['P2'], 4)}", color=AMBER_TXT,
         h=1.45)
    stat(s, rx, BODY_TOP + 3.2, rw, sg(gp["est"]),
         f"vote − PICRUSt2, all cells: the {100 * C['abstained_share']:.1f}% declined",
         color=AMBER_TXT, h=1.45)
    footer(s, f"{C['n_cells']:,} cells · cluster bootstrap, {C['n_groups']:,} groups · "
              "a change of 0.02 counts · declared post hoc")
    o = C["outside_pilot"]
    fo = C["fp"]["outside_pilot"]
    sec = a["secondary"]
    notes(s, (
        "Population F1 is the benchmark's primary scale (abstention scores 0), so the vote is "
        "shown on the k-fold result's axis rather than on answered cells alone. "
        f"P1: the vote reaches {rd(cp['CV'])} against the exact-tie rule's "
        f"{rd(cp['prfba_exact_tie'])} at identical coverage, {sg(P1['est'])} (95% CI "
        f"{_cons_ci(fp['P1'])}), clearing the 0.02 SESOI with its whole interval; outside the "
        f"pilot's groups {sg(fo['P1']['est'])} ({_cons_ci(fo['P1'])}). Those outside-pilot "
        "cells are not fresh evidence: E3's thresholded gain over the union, which the EC-unit "
        "vote reproduces, had been scored on every answered cell before the vote was proposed, "
        "so P1 was largely predictable. Against the legacy reducer (the pre-registered PrGR "
        f"arm) the gain is {sg(fp['CV_minus_legacy_pop']['est'])} "
        f"({_cons_ci(fp['CV_minus_legacy_pop'])}), its lower bound at the threshold. "
        "Both answer the same cells from the "
        "same hits, so the gain is all inference: on the "
        f"{a['n_answered']:,} answered cells the vote scores {rd(a['answered_f1']['CV'])} "
        f"against {rd(a['answered_f1']['prfba_exact_tie'])} (exact-tie) and "
        f"{rd(a['answered_f1']['base_nn1'])} (nn1). "
        f"P2: on those cells it trails PICRUSt2 ({rd(a['answered_f1']['picrust2'])}) by "
        f"{rd(abs(fp['P2']['est']), 4)} (difference vote − PICRUSt2 {sg(fp['P2']['est'], 4)}, "
        f"CI {_cons_ci(fp['P2'], 4)}); outside the pilot by {rd(abs(fo['P2']['est']), 4)} "
        f"(difference {sg(fo['P2']['est'], 4)}, CI {_cons_ci(fo['P2'], 4)}), an interval that "
        "excludes 0: within the SESOI, slightly below PICRUSt2, not a tie. "
        f"PICRUSt2 still leads in population F1 by {rd(abs(fp['CV_minus_picrust2_pop']['est']))} "
        f"({_cons_ci_mag(fp['CV_minus_picrust2_pop'])}) because the vote declines the same "
        f"{100 * C['abstained_share']:.1f}% of cells as the selector; the abstaining vote is "
        f"still below nn1 ({rd(cp['CV'])} vs {rd(pop('base_nn1'))}). Forced to answer, the "
        f"vote reaches {rd(cp['CV_forced'])}, {sg(sec['CV_forced_minus_legacy_forced_pop']['est'])} "
        "over the forced legacy arm, and trails PICRUSt2 by "
        f"{rd(abs(fp['CVf_minus_picrust2_pop']['est']))} "
        f"({_cons_ci_mag(fp['CVf_minus_picrust2_pop'])}), against 0.031 for the forced legacy "
        "arm (0.033 for the forced exact-tie rule). "
        "The gain over exact-tie holds in every fold and every region. "
        "Gene families scored directly (PGFam F1, answered cells): vote "
        f"{rd(a['pgfam_f1']['CV_answered']['est'])} against "
        f"{rd(a['pgfam_f1']['exact_tie_reps_answered']['est'])} for the exact-tie union, a "
        "gain in precision (0.73 vs 0.51) at slightly lower recall (0.48 vs 0.51). "
        "Sources: consensus_constants.json (snapshot of picrust2_matching_review/consensus/work) "
        "and shared_reference/data/summary_genus.json."))
    return s


def s16d_vote_tiers(prs, D):
    """By rank-1 identity: level with PICRUSt2 above the family floor, behind below it."""
    C = D["cons"]
    st = C["all"]["strata"]
    bands = [("tier=<0.865", "< 0.865 (PrGR declines)"), ("tier=0.865-0.945", "0.865–0.945"),
             ("tier=>=0.945", "≥ 0.945")]
    s = blank(prs)
    title(s, "Near PICRUSt2 above the floor, furthest below it",
          sub="EC F1 by identity of the nearest surviving reference · forced arms")
    cats = [f"{lab}\n{st[k]['n']:,} cells" for k, lab in bands]
    vbar(s, M, BODY_TOP, 8.4, 5.1, cats, [
        ("Consensus vote, forced", [st[k]["CV_forced"] for k, _ in bands]),
        ("PICRUSt2", [st[k]["picrust2"] for k, _ in bands]),
        ("Legacy rule, forced", [st[k]["prfba_legacy_forced"] for k, _ in bands]),
    ], colors=[SEAFOAM, AMBER, TEAL], fmt="0.000", vmin=0.0, vmax=1.0, gap=70)
    lo, mid, hi = (st[k] for k, _ in bands)
    rx = 9.3
    rw = W - M - rx
    ft = C["fp"]["all"]["tiers"]
    fm, fl, fh = ft["0.865-0.945"], ft["<0.865"], ft[">=0.945"]
    fot = C["fp"]["outside_pilot"]["tiers"]
    stat(s, rx, BODY_TOP + 0.2, rw, sg(fm["forced_minus_picrust2"]["est"], 4),
         f"forced vote − PICRUSt2 at 0.865–0.945 · CI {_cons_ci(fm['forced_minus_picrust2'], 4)}",
         color=SEA_TXT, h=1.45)
    stat(s, rx, BODY_TOP + 1.8, rw, f"{100 * fl['share_of_forced_gap']:.0f}%",
         "of the forced gap to PICRUSt2 lies below the floor", color=AMBER_TXT, h=1.45)
    footer(s, "Below 0.865 every cell is declined by PrGR; the forced arms answer it · "
              "post hoc")
    notes(s, (
        "Cells binned by the identity of the nearest surviving reference. At ≥ 0.945 the "
        f"forced vote is level with PICRUSt2: {rd(hi['CV_forced'])} vs {rd(hi['picrust2'])} "
        f"({hi['n']:,} cells; difference {sg(fh['forced_minus_picrust2']['est'], 4)}, CI "
        f"{_cons_ci(fh['forced_minus_picrust2'], 4)}; exact-tie {rd(hi['prfba_exact_tie'])}). At "
        f"0.865–0.945 it is slightly below: {rd(mid['CV_forced'])} vs {rd(mid['picrust2'])} "
        f"({mid['n']:,} cells; {sg(fm['forced_minus_picrust2']['est'], 4)}, CI "
        f"{_cons_ci(fm['forced_minus_picrust2'], 4)}; outside the pilot's groups "
        f"{sg(fot['0.865-0.945']['forced_minus_picrust2']['est'], 4)}, CI "
        f"{_cons_ci(fot['0.865-0.945']['forced_minus_picrust2'], 4)}; exact-tie "
        f"{rd(mid['prfba_exact_tie'])}). The bars use the forced "
        "vote, which equals the vote except on the few above-floor cells the selector declines "
        f"({100 * mid['abstained']:.2f}% and {100 * hi['abstained']:.2f}%). "
        f"Below the floor ({lo['n']:,} cells, all declined by the selector) the forced "
        f"vote reaches {rd(lo['CV_forced'])}, between forced legacy PrGR "
        f"({rd(lo['prfba_legacy_forced'])}) and PICRUSt2 ({rd(lo['picrust2'])}). Of the forced "
        f"vote's population gap to PICRUSt2, {100 * fl['share_of_forced_gap']:.0f}% lies below "
        f"the floor and {100 * fm['share_of_forced_gap']:.0f}% in the 0.865–0.945 band "
        f"(outside the pilot's groups {100 * fot['<0.865']['share_of_forced_gap']:.0f}% and "
        f"{100 * fot['0.865-0.945']['share_of_forced_gap']:.0f}%; the ≥ 0.945 band is slightly "
        "negative there): most of what is left lies where a vote over the hit record has no "
        "near relative."))
    return s


def s16e_vote_calibration(prs, D):
    """Reliability of q in the admitted bins, by identity tier."""
    C = D["cons"]
    R = C["reliability_by_tier"]
    mid, hi = R["0.865-0.945"], R[">=0.945"]
    keep = ["[0.5,0.7)", "[0.7,0.9)", "[0.9,1.0)"]
    pick = lambda rows: [next(r for r in rows if r["bin"] == b) for b in keep]   # noqa: E731
    m, h = pick(mid), pick(hi)
    cal = C["all"]["calibration"]
    s = blank(prs)
    title(s, "q is overconfident when relatives are distant",
          sub="Families the vote admits (q ≥ 0.5): share present in the truth genome")
    cats = ["q 0.5–0.7", "q 0.7–0.9", "q 0.9–1.0"]
    vbar(s, M, BODY_TOP, 8.4, 5.1, cats, [
        ("Mean q (0.865–0.945)", [r["mean_q"] for r in m]),
        ("Present, identity 0.865–0.945", [r["obs"] for r in m]),
        ("Present, identity ≥ 0.945", [r["obs"] for r in h]),
    ], colors=[RGBColor(0xA7, 0xB8, 0xBC), SEAFOAM, TEAL], fmt="0.00", vmin=0.0, vmax=1.0, gap=70)
    rx = 9.3
    rw = W - M - rx
    stat(s, rx, BODY_TOP + 0.2, rw, f"{100 * m[0]['obs']:.0f}%",
         f"present at q 0.5–0.7, mid identity (mean q {m[0]['mean_q']:.2f})",
         color=AMBER_TXT, h=1.45)
    bs = C["fp"]["brier_sample"]
    stat(s, rx, BODY_TOP + 1.8, rw, f"{rd(cal['brier_q']['est'])} vs {rd(cal['brier_kn']['est'])}",
         f"Brier error: q vs tied references' k/n ({rd(bs['kn_isotonic_oof']['est'])} once k/n is "
         "recalibrated)", color=SEA_TXT, h=1.45)
    footer(s, "Candidate families per answered cell · weighted to the full candidate set · "
              "threshold kept at 0.5")
    a3 = C["part3_a"]["all"]
    notes(s, (
        "Reliability of q among the families the vote admits, by rank-1 identity tier "
        "(pairs weighted to the full candidate population; work/ec/reliability_by_tier.txt). "
        f"At 0.865–0.945, families admitted at q 0.5–0.7 (mean {m[0]['mean_q']:.2f}) are present "
        f"{100 * m[0]['obs']:.0f}% of the time, and at q ≥ 0.9 {100 * m[2]['obs']:.0f}%; at "
        f"≥ 0.945 the same bins are present {100 * h[0]['obs']:.0f}% and "
        f"{100 * h[2]['obs']:.0f}%. So at mid identity the 0.5 threshold admits a band of "
        "families (q 0.5–0.7) that are more often absent than present. The threshold stays (it "
        "defines the vote; Andrew's decision). A logistic calibration of q on (1 − id₁), "
        "cross-fitted by fold, lowers the Brier score over all candidate families (the "
        f"100-family sample per cell) from {rd(a3['brier_raw']['est'], 4)} to "
        f"{rd(a3['brier_cal']['est'], 4)} ({sg(a3['brier_cal_minus_raw']['est'], 4)}, CI "
        f"{_cons_ci(a3['brier_cal_minus_raw'], 4)}), most of it in the 0.865–0.945 band "
        f"({rd(a3['by_tier']['0.865-0.945']['brier_raw'], 4)} → "
        f"{rd(a3['by_tier']['0.865-0.945']['brier_cal'], 4)}); whether it would price prFBA's "
        "objective better is untested. "
        f"Against k/n of the tied references, q's Brier is {rd(cal['brier_q']['est'], 4)} vs "
        f"{rd(cal['brier_kn']['est'], 4)}, over candidate families (q > 0 or k/n > 0; median "
        "22,620 per cell). Most of that gap is calibration k/n could gain alone: k/n is 0 or 1 "
        f"for {100 * bs['kn_weight_share_at_0_or_1']:.0f}% of the candidate weight, a family "
        f"at k/n = 1 is present {100 * bs['kn1_presence_rate']:.0f}% of the time, and k/n "
        "recalibrated out of fold by isotonic regression (100-family sample per cell, weighted "
        f"to the full set) reaches {rd(bs['kn_isotonic_oof']['est'], 4)}; q still lowers Brier "
        f"by {rd(abs(bs['q_minus_kn_isotonic']['est']), 4)} (CI "
        f"{rd(abs(bs['q_minus_kn_isotonic']['ci95'][1]), 4)} to "
        f"{rd(abs(bs['q_minus_kn_isotonic']['ci95'][0]), 4)}). These are not comparable with "
        "the E3 slide's Brier scores, which are over the EC vocabulary."))
    return s


def s16f_vote_extensions(prs, D):
    """Five refinements; four against the vote, the tree kernel in its own EC vote (its in-vote
    result on the card), on the SESOI's scale."""
    C = D["cons"]
    a = C["all"]
    bc = C["part3_bc"]
    pk = bc["picked"]
    conf = bc["confirm_outside_pilot_delta_vs_CV"]
    pat = C["patristic"]
    r1 = a["part2"]
    trf = C["fp"].get("trees")          # the tree kernel outside the pilot (clarification 14)
    bars = [("Reaction vote (the blend):\nrejected, see its flux slide",
             r1["delta_Rrxn_minus_Rfam"]["est"], RGBColor(0xA7, 0xB8, 0xBC))]
    if not trf:     # once confirmed, the tree kernel has its own slide; its in-vote result is the card
        bars.append(("Tree kernel vs tuned identity (pilot only)",
                     pat["delta_patristic_cv_minus_identity_cv"]["est"], MUTED))
    bars += [("Down-weight near-identical 16S", conf[pk["redundancy"]]["est"], TEAL),
             ("Flatten dense genera", conf[pk["genus"]]["est"], TEAL)]
    s = blank(prs)
    top = max(b[1] for b in bars)
    title(s, f"Extensions to the vote gain at most {rd(top)} F1" if trf else
          "Five refinements: real gains, all small",
          sub="Each changes one thing in the vote · the lower two were set on a pilot, then confirmed "
              "outside it")
    box = (M - 0.1, BODY_TOP, 8.4, 4.6)
    ch = hbar(s, *box, [b[0] for b in bars], [b[1] for b in bars],
              colors=[b[2] for b in bars], fmt="+0.0000", vmin=0, vmax=0.022, gap=55, cat_size=13)
    threshold_line(s, box, pin_plot(ch, 0.35, 0.2, 0.62, 0.77), 0, 0.022, 0.02,
                   "0.02: what counts")
    chart_title(ch, "Gain in F1 over the vote")
    rx = 9.3
    rw = W - M - rx
    a3 = C["part3_a"]["all"]
    stat(s, rx, BODY_TOP + 0.2, rw, sg(a3["brier_cal_minus_raw"]["est"], 4),
         "Brier error, from calibrating q on distance (a fourth, small gain)", color=SEA_TXT, h=1.45)
    n_out = C["fp"]["outside_pilot"]["distinct_answered_queries"]
    n_all = C["fp"]["all"]["distinct_answered_queries"]
    cpuh = 64 * n_out / n_all                    # the pilot's ~64 CPU-h for every answered query
    if trf:
        stat(s, rx, BODY_TOP + 1.8, rw, sg(trf["S_minus_CV"]["est"], 4),
             f"tree weights inside the vote, cells it answers · CI {_cons_ci(trf['S_minus_CV'], 4)}",
             color=MUTED, h=1.45)
    else:
        stat(s, rx, BODY_TOP + 1.8, rw, f"~{round(n_out, -3):,.0f}",
             f"local trees to test the tree kernel outside the pilot (~{cpuh:.0f} CPU-h)",
             color=MUTED, h=1.45)
    tf = takeaway(s, "The blend is rejected; the other extensions are open" if trf else
                  "All distinguishable from zero; adoption is open", M, BODY_TOP + 4.85,
                  W - 2 * M, h=0.5)
    tf.paragraphs[0].alignment = PP_ALIGN.CENTER
    footer(s, "Reaction F1 for the first bar, EC F1 for the others · cluster bootstrap · "
              "post hoc")
    def blk(v, d=4):
        return f"{sg(v['est'], d)} ({_cons_ci(v, d)})"
    notes(s, (
        "Each extension changes one thing, but they were not all tested the same way. Genus "
        "and redundancy had a setting chosen on the pilot's groups and were confirmed outside "
        "them, paired against the vote. The reaction-level vote and the calibration have "
        "nothing to choose and are reported on all answered cells, the calibration "
        "cross-fitted by fold. The tree kernel was tuned on the pilot's cells, against an "
        "identity kernel re-tuned the same way on the same neighborhoods, and "
        + ("then confirmed outside the pilot's groups with both widths fixed (clarification 14; "
           "next slide). " if trf else "not yet confirmed outside them. ")
        + f"Reaction-level vote: admits every reaction a weighted majority of relatives can make, "
        "whichever family provides it; it can only add reactions (every relative carrying a "
        f"family carries its reactions). It adds {r1['additions_per_cell']:.0f} per answered "
        f"cell, {100 * r1['addition_truth_rate']:.0f}% of them true (the family vote's own "
        f"reactions are {100 * r1['Rfam_precision_pooled']:.0f}% precise), and raises reaction "
        f"F1 from {rd(r1['rxn_f1_Rfam']['est'])} to {rd(r1['rxn_f1_Rrxn']['est'])}, "
        f"{blk(r1['delta_Rrxn_minus_Rfam'])}. Its gate passed, so it was tested on flux: added to "
        "the voted genome it raised flux through reactions the organism lacks, and it is not "
        "adopted (Andrew, 2026-12-22; see the slide on the reaction blend). "
        "Genus flattening (each genus's total weight replaced by its largest member weight "
        "times (total/max)^β; β = 0 gives each genus the weight of its nearest member, β = 1 "
        f"leaves the vote unchanged; β = 0.5 chosen on the pilot's groups): "
        f"{blk(conf[pk['genus']])} outside the pilot. Redundancy weights (each neighbor's "
        "weight divided by its kernel-weighted count of near-identical neighbors in the "
        f"aligned 16S; τr = 0.01 chosen on the pilot's groups): {blk(conf[pk['redundancy']])}. "
        "Calibration of q on (1 − id₁), cross-fitted: Brier "
        f"{blk(a3['brier_cal_minus_raw'])}, mostly at 0.865–0.945. "
        f"Tree kernel: patristic distance on local FastTree trees, pilot's {pat['n_cells']:,} "
        f"cells only, on the pilot's own neighborhoods (EC numbers, one hit per genome, the query's "
        "true domain only, no "
        f"family floor), τd = 0.08 in all five leave-one-fold-out splits: F1 "
        f"{rd(pat['f1_cv'], 4)} against {rd(pat['identity_f1_cv'], 4)} for an identity kernel "
        f"tuned the same way (τ = 0.015), {blk(pat['delta_patristic_cv_minus_identity_cv'])}. "
        + ((f"Outside the pilot's groups ({trf['T_minus_I']['n']:,} cells, a new local tree per "
            f"query): {rd(trf['T_minus_I']['a'], 4)} against {rd(trf['T_minus_I']['b'], 4)}, "
            f"{blk(trf['T_minus_I'])}, on the next slide. Inside the vote itself (its own "
            "neighborhood and families, tree weights in place of identity weights, cells it "
            f"answers) it adds nothing: {blk(trf['S_minus_CV'])}, the card. ")
           if trf else "")
        + "Every extension's primary contrast is distinguishable from zero and every F1 gain over "
        "all cells is below a third of the 0.02 SESOI. The vote was frozen before these were "
        "tested; none is part of its reported results. The reaction-level vote is rejected; "
        "whether to adopt any of the others is open."))
    return s


def s16f2_vote_trees(prs, D):
    """The tree kernel outside the pilot (clarification 14): where it helps, and inside the vote."""
    C = D["cons"]
    tr, f = C["trees"], C["fp"]["trees"]
    pr, sc = tr["primary"], tr["secondary"]
    bt, ph = f["by_tier"], f["posthoc"]
    nb = bt["<0.865"]["n"]
    bars = [(f"Below the family floor, where the\nvote abstains ({nb:,} cells)", bt["<0.865"]["est"], SEAFOAM),
            (f"Identity 0.865–0.945 ({bt['0.865-0.945']['n']:,})", bt["0.865-0.945"]["est"], TEAL),
            (f"Identity ≥ 0.945 ({bt['>=0.945']['n']:,})", bt[">=0.945"]["est"], TEAL),
            (f"Inside the vote, against its\nown weights ({f['S_minus_CV']['n']:,})",
             f["S_minus_CV"]["est"], MUTED)]
    s = blank(prs)
    title(s, "Tree kernel gains mostly where the vote abstains",
          sub=f"Patristic vs identity kernel · {pr['n_cells']:,} cells outside the pilot · "
              f"{tr['trees_meta']['built'] - tr['n_ctl_trees']:,} new local trees")
    box = (M - 0.1, BODY_TOP, 8.4, 4.6)
    ch = hbar(s, *box, [b[0] for b in bars], [b[1] for b in bars],
              colors=[b[2] for b in bars], fmt="+0.0000;−0.0000;0.0000", vmin=-0.004, vmax=0.022,
              gap=55, cat_size=13)
    from pptx.enum.chart import XL_TICK_LABEL_POSITION
    ch.category_axis.tick_label_position = XL_TICK_LABEL_POSITION.LOW   # clear of the negative bar
    dl = ch.series[0].points[len(bars) - 1].data_label          # the first bar reaches the line:
    dl.has_text_frame = True                                    # its value goes inside
    dl.text_frame.text = sg(bars[0][1], 4)
    fr = dl.text_frame.paragraphs[0].runs[0].font
    fr.size, fr.bold, fr.name, fr.color.rgb = Pt(14), True, BODY, WHITE
    dl.position = XL_LABEL_POSITION.INSIDE_END
    threshold_line(s, box, pin_plot(ch, 0.35, 0.2, 0.62, 0.77), -0.004, 0.022, 0.02,
                   "0.02: what counts")
    chart_title(ch, "Change in EC F1: tree weights minus identity weights")
    rx = 9.3
    rw = W - M - rx
    stat(s, rx, BODY_TOP + 0.2, rw, sg(f["T_minus_I"]["est"], 4),
         f"all cells · CI {_cons_ci(f['T_minus_I'], 4)} · confirms the pilot", color=SEA_TXT,
         h=1.45)
    b2, b3 = ph["below_floor_T_minus_picrust2"], ph["below_floor_T_minus_CV_forced"]
    stat(s, rx, BODY_TOP + 1.8, rw, f"{rd(b2['a'])} vs {rd(b2['b'])}",
         f"tree vote vs PICRUSt2 below the floor (forced vote {rd(b3['b'])}) · post hoc",
         color=AMBER_TXT, h=1.45)
    tf = takeaway(s, "Adds below the floor; nothing inside the vote", M, BODY_TOP + 4.85,
                  W - 2 * M, h=0.5)
    tf.paragraphs[0].alignment = PP_ALIGN.CENTER
    footer(s, f"EC F1 · cluster bootstrap, {pr['n_groups']:,} groups · τd = {tr['tau_d']}, "
              f"τ = {tr['tau_i']} fixed from the pilot · folds 1–4 · clarification 14")
    def blk(v, d=4):
        return f"{sg(v['est'], d)} ({_cons_ci(v, d)})"
    c = tr["controls"]
    st = pr["status_cells"]
    ss = sc["status_cells"]
    notes(s, (
        "Clarification 14 of the consensus rule, written after Andrew's go-ahead and before any "
        "tree outside the pilot was built. One local FastTree tree (-nt -gtr -gamma, the pilot's "
        "binary and alignment) per query outside the pilot's groups, on the pilot's own "
        "neighborhoods: EC numbers, the first 100 hits passing the reliability gate (200 when "
        "fewer than 3 neighbors survive), one per genome, reference genomes of the query's true "
        "domain only (as PICRUSt2's arm), no family floor. Patristic weights exp(−(d − dmin)/τd) at the pilot's τd = "
        f"{tr['tau_d']}, against identity weights at the pilot's τ = {tr['tau_i']}; both fixed "
        "before the run. "
        f"Primary: {rd(f['T_minus_I']['a'], 4)} against {rd(f['T_minus_I']['b'], 4)}, "
        f"{blk(f['T_minus_I'])} over {pr['n_cells']:,} cells ({st['tree']:,} with a tree; "
        f"{st.get('lt3', 0)} cells with fewer than 3 neighbors copy their union under both "
        f"kernels); against identity at τ = 0.02 {blk(f['T_minus_C'])}. Confirmed. Each kernel's "
        "grid outside the pilot peaks at the pilot's width. "
        f"By rank-1 identity: below the family floor {blk(bt['<0.865'])}, 0.865–0.945 "
        f"{blk(bt['0.865-0.945'])}, ≥ 0.945 {blk(bt['>=0.945'])}. The prediction differs from the "
        f"identity kernel's on {100 * pr['share_cells_T_differs_I']:.0f}% of cells. "
        "Secondary (what adoption into the vote would mean): tree weights in place of identity "
        "weights inside the vote's own neighborhood and families, τd re-chosen on the pilot's "
        f"answered cells ({sc['selection_pilot_cells']['pick']}), on the {f['S_minus_CV']['n']:,} "
        f"answered cells outside the pilot: {blk(f['S_minus_CV'])}, not captured; against an "
        f"identity kernel re-tuned the same way {blk(f['S_minus_SI'])}. "
        f"{100 * (ss['tip_missing'] + ss['no_tree']) / f['S_minus_CV']['n']:.0f}% of those cells "
        "have no local tree or a vote neighbor missing from it and keep the vote's prediction. "
        "Post hoc, descriptive (chosen after these results were read): below the floor the "
        f"tree vote scores {rd(b2['a'])} against PICRUSt2's {rd(b2['b'])} ({blk(b2, 3)}) and the "
        f"forced vote's {rd(b3['b'])} ({blk(b3, 3)}); part of that lead over the forced vote is "
        "unit and neighborhood (restricted to the query's true domain, unlike the forced "
        "vote's), since the identity kernel on the same neighborhoods already "
        f"leads it by {blk(ph['below_floor_I_minus_CV_forced'], 3)}. Over all "
        f"{ph['all_T_minus_picrust2']['n']:,} cells outside the pilot, forced to "
        f"answer, the tree vote scores {rd(ph['all_T_minus_picrust2']['a'])} against PICRUSt2's "
        f"{rd(ph['all_T_minus_picrust2']['b'])} on the same cells ({blk(ph['all_T_minus_picrust2'])}), "
        "within the SESOI; it is an EC-number vote, so it yields no gene-associated genome. On the "
        f"vote's {ph['answered_I_minus_CV']['n']:,} answered cells outside the pilot, the same "
        "neighborhoods at identity weights already score "
        f"{blk(ph['answered_I_minus_CV'])} above the vote, of which the EC unit is "
        f"{blk(ph['answered_CV_ec_minus_CV'])}, against "
        f"{rd(C['all']['secondary']['CV_ec_minus_CV_answered']['est'], 4)} on all "
        f"{C['n_answered']:,} answered cells. "
        f"Controls passed: the vote recomputed equals the stored vote ({c['c1_cv_mismatch_outside']} "
        f"mismatches); pilot neighborhoods rebuilt {c['c2_pilot_hoods_equal'][0]:,}/"
        f"{c['c2_pilot_hoods_equal'][1]:,}; {c['control3_rebuilt_pilot_trees']['equal']} of "
        f"{c['control3_rebuilt_pilot_trees']['n']} rebuilt pilot trees give identical distances; "
        "distance code equals Bio.Phylo to 3e-16. Compute: FastTree has no GPU path; 12 workers "
        "on FM's CPU, about 3.5 hours (TF saturated, poplar under the weekend exception). "
        "Source: consensus/work/trees (summary.json, cells.csv.gz, posthoc_paired.json)."))
    return s


def s16g_vote_flux(prs, D):
    """The vote's two flux tests: Stage O (truth-absent flux) and the GEM harness."""
    C = D["cons"]
    so, gem = C["stage_o"], C["gem"]
    sof = C["fp"].get("stage_o") or so      # full precision: the summary's 5-dp bounds re-round
    wu, wc = sof["within"]["union"]["mean_taf_mid"], sof["within"]["cons"]["mean_taf_mid"]
    s = blank(prs)
    title(s, "Vote models: less truth-absent flux, no Biolog gain",
          sub="Two flux tests, both post hoc: 360 amplicons (chart) and 169 organisms (last card)")
    status_chip(s, "GROWTH AND GLUCOSE: PROVISIONAL")
    GRAY = RGBColor(0xA7, 0xB8, 0xBC)
    bars = [("Union, genes priced alike", wu["two_tier/lin/G0/X100"]["B"], TEAL),
            ("Union, E3 prices", wu["est/lin/G0/X1"]["B"], TEAL),
            ("Union, perfect prices", wu["oracle/lin/G0/X100"]["B"], GRAY),
            ("Vote, genes priced alike", wc["two_tier/lin/G0/X100"]["B"], SEAFOAM),
            ("Vote, E3 prices", wc["est/lin/G0/X1"]["B"], SEAFOAM)]
    ch = hbar(s, M - 0.1, BODY_TOP, 8.15, 4.6, [b[0] for b in bars], [b[1] for b in bars],
              colors=[b[2] for b in bars], fmt="0.000", vmin=0.0, vmax=0.16, gap=50, cat_size=13)
    chart_title(ch, "Share of flux on reactions the organism lacks (all amplicons)")
    q1 = sof["Q1_two_tier_taf_mid"]["B"]
    pr = gem["primary"]
    n_sig = sum(1 for v in pr.values() if v.get("q_bh") is not None and v["q_bh"] < 0.05)
    fb = pr["biolog_jaccard|cons_fl-s16_fl_excl"]
    pf = gem["pgfam_f1"]["v4"]["cons_minus_shipped"]
    rx = 8.85
    rw = W - M - rx
    stat(s, rx, BODY_TOP, rw, sg(q1["est"]),
         f"vote − union, that flux, genes priced alike · CI {sg(q1['ci95'][0])} to "
         f"{sg(q1['ci95'][1])}", color=SEA_TXT, h=1.45)
    stat(s, rx, BODY_TOP + 1.6, rw, sg(pf["mean_diff"]),
         "gene-family F1, vote − exact-tie union, V4 16S (all 200 organisms)",
         color=SEA_TXT, h=1.45)
    stat(s, rx, BODY_TOP + 3.2, rw, f"{n_sig} of {len(pr)}",
         "growth and glucose-flux contrasts significant (169 organisms)", color=AMBER_TXT,
         h=1.45)
    tf = takeaway(s, "Better gene content; no gain in Biolog growth or glucose flux",
                  M, BODY_TOP + 4.85, W - 2 * M, h=0.5)
    tf.paragraphs[0].alignment = PP_ALIGN.CENTER
    footer(s, "Chart: a change of 0.01 counts, cluster bootstrap · growth and glucose: paired "
              "Wilcoxon, corrected over 4 · consensus/work/stage_o, flux_gem")
    sa, ua = sof["secondary"], sof["within"]
    rb = so["rebuild_control"]
    sec = gem["secondary"]
    fi = pr["flux_glc_internal|cons_fl-s16_fl_excl"]
    vb, vi = pr["biolog_jaccard|cons_v4-s16_v4_excl"], pr["flux_glc_internal|cons_v4-s16_v4_excl"]
    vr = sec["rxn_jaccard_final|cons_v4-s16_v4_excl"]
    vg = sec["gapfill_new|cons_v4-s16_v4_excl"]
    pc = gem["factorial"]["fl"]["pricing_on_cons"]
    pv = gem["factorial"]["v4"]["pricing_on_cons"]
    def ci(v, d=3, k="ci95"):
        return f"{sg(v[k][0], d)} to {sg(v[k][1], d)}"
    def cim(v, d=3):
        return _cons_ci_mag(v, d)
    QA, QB = sof["Q1_two_tier_taf_mid"]["A"], sof["Q1_two_tier_taf_mid"]["B"]
    TA, TB = sof["Q2_tuned_taf_mid"]["A"], sof["Q2_tuned_taf_mid"]["B"]
    notes(s, (
        "Two flux tests, declared in the vote's rule before any consensus model was built and detailed "
        "in clarifications written before any of their results were scored. In the chart, 'priced "
        "alike' is the two-tier objective (every gene-backed reaction at p = 1), 'E3 prices' the tuned "
        "objective (E3's p, exchange weight 1), and 'perfect prices' the oracle, which charges only "
        "the reactions the source genome lacks. Stage O: each of the "
        "objective test's 360 amplicons rebuilt with the vote's EC set in place of the union's, "
        "everything else unchanged (same harness, pins c2e31a0/21a8084). At matched two-tier pricing, "
        f"truth-absent flux falls by {rd(abs(QB['est']))} (CI {cim(QB)}) at population weights and by "
        f"{rd(abs(QA['est']))} in the multi-genome strata (CI {cim(QA)}), four times Stage O's 0.01 "
        f"SESOI; under the tuned objective by {rd(abs(TB['est']))} (CI {cim(TB)}) and "
        f"{rd(abs(TA['est']))} (CI {cim(TA)}). Caveat: each model's TAF is divided by its own "
        "gene-backed flux and charges only reactions the model has that the source lacks, so it credits "
        "the vote's precision and not its recall: in the multi-genome strata the vote's models hold "
        f"{abs(sa['n_gene_backed']['A']['est']):.0f} fewer gene-backed reactions at a static precision "
        f"{sg(sa['static_precision_gb']['A']['est'])} higher, and are gapfilled with "
        f"{sa['n_gapfilled']['A']['est']:.1f} more; at population weights (single-genome selections "
        f"carry {so['pooling_weights']['B']['n1']:.3f} of the weight) they hold about as many "
        f"({sg(sa['n_gene_backed']['B']['est'], 0)}, CI {ci(sa['n_gene_backed']['B'], 0)}), at a "
        f"static precision {sg(sa['static_precision_gb']['B']['est'])} higher, and are gapfilled with "
        f"{abs(sa['n_gapfilled']['B']['est']):.1f} fewer. In the multi-genome strata pricing adds less "
        f"on the vote's content (tuned − two-tier {sg(ua['cons']['tuned_minus_two_tier']['A']['est'])} "
        f"vs {sg(ua['union']['tuned_minus_two_tier']['A']['est'])} on the union's), and the vote at "
        f"two-tier pricing ({rd(wc['two_tier/lin/G0/X100']['A'])}) is below the union under oracle "
        f"pricing ({rd(wu['oracle/lin/G0/X100']['A'])}); at population weights neither difference is "
        "distinguishable from zero. "
        f"Rebuild control: {rb['n_match']} of {rb['n']} union models reproduced exactly; the eighth "
        "found a different gapfill solution of the same size (TAF moved by 0.0005). "
        "GEM harness: the consensus genomes capture the organism's own gene families better (mean F1 "
        f"{sg(gem['pgfam_f1']['fl']['cons_minus_shipped']['mean_diff'])} full-length 16S, "
        f"{sg(pf['mean_diff'])} V4), but none of the four primary contrasts is significant after BH: "
        f"full-length Biolog {sg(fb['mean_diff'])} (CI {ci(fb, k='mean_diff_ci')}, median 0, "
        f"q {fb['q_bh']:.3f}), internal flux {sg(fi['mean_diff'])}; V4 {sg(vb['mean_diff'])} and "
        f"{sg(vi['mean_diff'])}. V4 final reaction sets agree better ({sg(vr['mean_diff'])}, "
        f"uncorrected) but need {vg['mean_diff']:.1f} more gapfilled reactions. Pricing the vote's "
        "functions at q instead of 1 lowered the full-length 16S models' prFBA glucose-flux "
        f"agreement ({sg(pc['mean_diff'])}, CI {ci(pc, k='mean_diff_ci')}; V4 {sg(pv['mean_diff'])}, "
        f"CI {ci(pv, k='mean_diff_ci')}). Reaction-level vote models: Biolog "
        f"{sg(gem['refinements']['cons_fl_r1']['biolog_jaccard']['mean_diff'])}, p 0.052, not "
        "adopted after the flux test on the next slide; gapfill "
        "scores from q_r: more gapfilled reactions the truth draft carries with a gene, slightly "
        "worse flux. Controls passed (empty scores reproduced all 20 control organisms, 16 with a "
        "scoreable truth model; penalty factor exact; stored fluxes reproduced 338/338). "
        "The GEM half uses the ModelSEEDpy version whose gapfill screen was off: 121 of its 1,020 "
        "models made ATP from nothing and are excluded, and the models that pass are affected too, "
        "so its absolute flux values are provisional; the Stage O models, gapfilled on complete "
        "medium, have no leak. The GEM half's models were also built from whole function names, which "
        "lose most reactions of genes whose name lists several functions (see the slide on "
        "multi-function names); the Stage O models are built from EC sets and hold no such names."))
    return s


def s17_phenotype(prs, D):
    """The phenotype readout, dark: media called wrong, the tests, and the two controls."""
    s = blank(prs)
    background(s, DEEP)
    title(s, "Where PrGR answers, ATP barely registers the gap", dark=True,
          sub=f"Media called wrong per genome · EC F1 gap here only {sg(PHENO_EC_GAP, 3)}")
    pa, pg = D["phatp"], D["phgf"]
    A = {k: v["controlled"] for k, v in pa["arms"].items()}
    c = pa["contrasts"]["prfba_exact_tie__vs__picrust2"]["controlled"]
    cnn = pa["contrasts"]["prfba_exact_tie__vs__base_nn1"]["controlled"]
    mcn_all = c["mcnemar_per_medium"]
    mcn = {m: v for m, v in mcn_all.items() if v.get("q_bh") is not None and v["q_bh"] < 0.05}
    mcn_pic = sum(1 for v in mcn.values() if v["c"] > v["b"])      # c: PICRUSt2 right, PrGR wrong
    n_tested = sum(1 for v in mcn_all.values() if v.get("p") is not None)
    CARD = RGBColor(0x0A, 0x4A, 0x55)
    GRAY = RGBColor(0x6B, 0x87, 0x8D)
    rows = [("PICRUSt2", "picrust2", AMBER), ("PrGR", "prfba_exact_tie", MINT),
            ("Copy nearest reference", "base_nn1", GRAY), ("Constant floor", "base_constant", GRAY)]
    ch = hbar(s, M - 0.1, BODY_TOP - 0.05, 6.9, 3.85, [r[0] for r in rows],
              [A[k]["atp_hamming"]["mean"] for _, k, _ in rows], colors=[r[2] for r in rows],
              fmt="0.00", vmin=0.0, vmax=8.0, dark=True, gap=55)
    ch.value_axis.tick_labels.number_format = "0"
    ch.value_axis.tick_labels.number_format_is_linked = False
    ch.value_axis.major_unit = 2

    gx = 7.55
    more = lambda v: "more" if v > 0 else "fewer"                          # noqa: E731
    nn_sig = cnn["q_bh"] < 0.05          # n.s. on the re-scored sample (q 0.51): no win color
    for i, (value, label, col) in enumerate([
            (sg(c["delta_atp_hamming"], 2), f"{more(c['delta_atp_hamming'])} media wrong than "
             f"PICRUSt2 · p = {c['wilcoxon_p']:.2f}", AMBER),
            (sg(cnn["delta_atp_hamming"], 2), f"{more(cnn['delta_atp_hamming'])} than the "
             f"nearest copy · q = {cnn['q_bh']:.3f}" if nn_sig else
             f"vs the nearest copy · q = {cnn['q_bh']:.2f}, n.s.", MINT if nn_sig else WHITE)]):
        card = stat(s, gx, BODY_TOP + 0.1 + i * 1.9, W - M - gx, value, label, color=col,
                    h=1.6, tint=CARD)
        card.text_frame.paragraphs[1].runs[0].font.color.rgb = WHITE

    # the validity check behind the gapfilled half; its cause and fix have their own slides
    gated = len(D["phgf_gated"])
    truth_rows = pg["meta"]["n_gated_out"].get("truth", 0)
    ident = (pg["meta"].get("identity_control") or {}).get("pass")
    by = BODY_TOP + 3.98
    rect(s, M, by, W - 2 * M, 1.08, CARD)
    pill = rect(s, M + 0.2, by + 0.35, 0.85, 0.38, AMBER if gated else MINT, adj=0.3)
    ptf = pill.text_frame
    ptf.margin_left = ptf.margin_right = ptf.margin_top = ptf.margin_bottom = 0
    ptf.vertical_anchor = MSO_ANCHOR.MIDDLE
    para(ptf, "OPEN" if gated else "FIXED", size=11.5, bold=True, color=INK,
         align=PP_ALIGN.CENTER, first=True)
    tf = textbox(s, M + 1.3, by + 0.17, W - 2 * M - 1.5, 0.8, anchor=MSO_ANCHOR.MIDDLE)
    para(tf, "Some gapfilled models made ATP from nothing", size=15, bold=True, color=WHITE,
         font=HEAD, first=True, space_after=1)
    para(tf, f"{truth_rows} truth rows in {gated} genomes, zero allowed" if gated else
         f"First run: {sum(D['phgf_pre']['meta']['n_gated_out'].values())} rows · now: 0 of "
         f"{pg['meta']['n_models']:,}, on complete medium", size=13, color=WHITE, space_after=0)
    n_atp = pa["meta"]["n_candidates_eligible"]
    footer(s, f"{c['n_pairs']} ATP-informative of {n_atp:,} genomes · PrGR = "
              "exact-tie rule · Wilcoxon signed-rank; BH-adjusted McNemar", dark=True)

    med = lambda k, m: A[k][m]["median"]                                  # noqa: E731
    c12 = D["ctl"]["C12"]["measured"]
    notes(s, (
        "Each arm's predicted EC set goes through one fixed ModelSEED reconstruction, and the "
        f"model is asked on which of {len(mcn_all)} media it can make ATP; only {n_tested} ever "
        "carry signal, and "
        "the score is the number of media called wrong against the model built from the truth "
        "genome's own annotation (which, rebuilt, scores "
        f"{A['truth']['atp_hamming']['mean']:.2f}). "
        f"Over the {c['n_pairs']} ATP-informative genomes (PrGR answers all "
        f"{n_atp:,} assayed), where its EC-F1 gap to PICRUSt2 is "
        f"only {sg(PHENO_EC_GAP, 3)}, PrGR calls {abs(c['delta_atp_hamming']):.2f} "
        f"{'more' if c['delta_atp_hamming'] > 0 else 'fewer'} media wrong than PICRUSt2 "
        f"(Wilcoxon p = {c['wilcoxon_p']:.2f}, BH q = {c['q_bh']:.2f}): no detectable mean "
        "difference, a null and not an equivalence. "
        f"Per medium, PICRUSt2 is ahead on {mcn_pic} of {n_tested} testable media "
        f"({', '.join(sorted(mcn))}; BH-adjusted McNemar q "
        + (f"= {rd(max(v['q_bh'] for v in mcn.values()))}" if len(mcn) == 1 else
           f"{rd(min(v['q_bh'] for v in mcn.values()))} to "
           f"{rd(max(v['q_bh'] for v in mcn.values()))}")
        + f"){'' if mcn_pic == len(mcn) else f' and PrGR on {len(mcn) - mcn_pic}'}. "
        + (f"Against copying the nearest reference, the baseline it ties on ECs, PrGR calls "
           f"{abs(cnn['delta_atp_hamming']):.2f} {more(cnn['delta_atp_hamming'])} media wrong "
           f"(q = {cnn['q_bh']:.3f}). " if nn_sig else
           f"Against copying the nearest reference, the baseline it ties on ECs, the difference "
           f"is {sg(cnn['delta_atp_hamming'], 2)} media (Wilcoxon p = {cnn['wilcoxon_p']:.2f}, "
           f"BH q = {cnn['q_bh']:.2f}): not significant, so the phenotype does not favor PrGR "
           "over that baseline either. ") +
        "PICRUSt2's drafts share more of the truth's reactions (median reaction Jaccard "
        f"{med('picrust2', 'rxn_jaccard_draft'):.3f} against "
        f"{med('prfba_exact_tie', 'rxn_jaccard_draft'):.3f}); on reaction Jaccard, "
        "essentiality and growth PrGR is indistinguishable from the nearest-reference "
        "baseline, and those readouts are unpaired medians with no paired test specified. "
        f"The identity control C11 {'passes' if ident else 'FAILS'}: one EC set built twice "
        "gives identical models. "
        + ((f"The validity gate C12 still fails its zero-tolerance leg: {gated} of "
            f"{pg['meta']['n_candidates_eligible']} gapfilled truth models ({truth_rows} rows, "
            "one build shared by both pipelines) make ATP from water and protons, while its "
            f"fraction leg passes ({sum(pg['meta']['n_gated_out'].values())} of "
            f"{pg['meta']['n_models']:,} rows, {100 * c12['gated_fraction']:.2f}% against a "
            f"{100 * c12['max_gated_fraction']:.0f}% ceiling); those "
            "genomes are dropped from every arm's gapfilled comparison, and the next two "
            "slides show the cause and a validated fix. ") if gated else
           (f"The validity gate C12 passes under {D['amend_text']} (templates 21a8084 with the "
            "gapfiller's reversals applied"
            + (", on ModelSEEDpy c2e31a0" if D["amend_label"] == "A-C13" else "")
            + ", post hoc and disclosed): no gapfilled model of any "
            f"arm makes ATP or biomass from water and protons (0 of {pg['meta']['n_models']:,} "
            f"rows, against {sum(D['phgf_pre']['meta']['n_gated_out'].values())} in the "
            f"pre-registered run, {D['phgf_pre']['meta']['n_gated_out'].get('truth', 0)} of "
            "them truth rows), so every genome stays in every arm's gapfilled comparison. "
            + rerun_sentence(D) +
            " The pass holds for complete medium, on which these models were gapfilled. The "
            "gapfiller's own ATP screen was off in this run too (re-run on 20 models, it blocked "
            "only its own test reaction in all 20), and gapfilled on glucose instead, 11 of 30 of "
            "the same genomes chosen because their panel models leak do leak, and 2 of 30 others."
            " The next two slides show the pre-registered failure's cause and the fix. ")) +
        f"The phenotype arm uses the exact-tie rule on {n_atp:,} "
        f"pre-specified genomes (ATP) and a {pg['meta']['n_candidates_eligible']}-genome "
        "gapfilled subsample; sources: shared_reference/data/phenotype_atp"
        + (f"{D['amend_tag']}/ and phenotype_gf{D['amend_tag']}/")
        + "phenotype_summary.json, data/controls.json."))
    return s


# ------------------------------------------------ why the MAG arm exists at all
def s19_mag_why(prs, D):
    from decimal import Decimal, ROUND_HALF_UP

    def pc(x, d=1):   # a stored fraction as a percent, half away from zero
        v = (Decimal(repr(x)) * 100).quantize(Decimal(1).scaleb(-d), rounding=ROUND_HALF_UP)
        return f"{v:.{d}f}%"

    s = blank(prs)
    ssu, fd = D["ssu"], D["feed"]
    ret = {r["completeness"]: r for r in D["ret"]["clean"]}
    iso, mag = ssu["by_kind"]["isolate"], ssu["by_kind"]["MAG"]
    mag_hi = ssu["by_kind_completeness"]["MAG"]["95-100"]
    title(s, "Most real MAGs have no 16S to give",
          sub="Share of genomes carrying a full-length 16S (≥ 1,200 bp)")
    hbar(s, M, BODY_TOP + 0.05, 7.45, 4.75,
         ["Isolate genomes", "Real MAGs", "Real MAGs, 95–100% complete",
          "Our synthetic MAGs, complete", "Our synthetic MAGs, 30% complete"],
         [iso["has_ssu_ge1200"], mag["has_ssu_ge1200"], mag_hi["has_ssu_ge1200"],
          ret[1.0]["full"], ret[0.3]["full"]],
         colors=[TEAL, AMBER, AMBER, SEAFOAM, SEAFOAM], fmt="0%", vmin=0, vmax=1.0, gap=55)

    x2 = 8.45
    w2 = W - M - x2
    uc = fd["union_over_contigs"]
    takeaway(s, "Fed to PICRUSt2, each contig becomes an organism", x2, BODY_TOP + 0.1, w2,
             h=0.85)
    stat(s, x2, BODY_TOP + 1.15, w2, f"{uc['n_ec']:,} vs {fd['n_truth_ec']}",
         "EC numbers asserted vs true, one MAG", color=AMBER_TXT, h=1.6)
    stat(s, x2, BODY_TOP + 3.0, w2, rd(uc["precision"]),
         f"precision; its one 16S alone scores {rd(fd['fulllength16s_amplicon']['precision'])}",
         h=1.6)
    footer(s, f"GTDB r232: {mag['n']:,} MAGs, {iso['n']:,} isolates  ·  synthetic: "
              f"{ret[1.0]['n']:,} panel genomes")
    nc = fd["n_contigs"]
    notes(s, (
        f"Across GTDB r232 ({ssu['n_genomes']:,} genomes; a metadata census, while every "
        f"search in this deck uses the r226 sketch), {pc(mag['has_ssu_ge1200'])} of the "
        f"{mag['n']:,} MAGs carry a full-length 16S (at least 1,200 bp) against "
        f"{pc(iso['has_ssu_ge1200'])} of the {iso['n']:,} isolate genomes, and only "
        f"{pc(mag['has_ssu'])} of MAGs carry any SSU fragment at all, so a 16S method cannot "
        "be run on most of the genomes people actually assemble. "
        f"Even the best real MAGs, 95–100% complete, carry one in only "
        f"{pc(mag_hi['has_ssu_ge1200'])} of cases. "
        f"Our synthetic MAGs are kinder: full-length 16S survives in {pc(ret[1.0]['full'])} of "
        f"complete drafts, about {ret[1.0]['full'] / mag_hi['has_ssu_ge1200']:.0f} times the "
        "rate in real MAGs at 95–100% completeness, and in "
        f"{pc(ret[0.3]['full'])} at 30% completeness, so the synthetic arm understates the "
        "problem. "
        f"Nor are contigs a substitute: fed one bacterial genome's {nc} contigs, PICRUSt2's "
        f"default run refuses all {nc} for aligning poorly to its reference, and forced "
        f"through it treats each contig as its own organism — {fd['distinct_closest_refs']} "
        f"different closest references, {fd['domains']['arc']} of {nc} contigs called "
        f"archaeal, and a union asserting {uc['n_ec']:,} EC numbers against "
        f"{fd['n_truth_ec']} real ones (precision {rd(uc['precision'])}). "
        f"{fd['no16s_contigs']['nsti_lt_0_15']} of the {fd['no16s_contigs']['n']} contigs that "
        "carry no 16S are still reported at NSTI below 0.15, which reads as a confident "
        "placement. "
        "The one full-length 16S that genome does carry scores precision "
        f"{rd(fd['fulllength16s_amplicon']['precision'])}: the marker works when it is there; "
        "the problem is that usually it is not."))
    return s


def s20_mag_build(prs, D):
    s = blank(prs)
    clean = D["ret"]["clean"]
    lo = clean[-1]["completeness"]
    title(s, "Fragment first, so every genome degrades alike",
          sub="Bases never mutated: a draft loses sequence, not identity")
    steps = [("Fragment", f"~{FRAG_MEAN_KB} kb, {FRAG_MIN_KB} kb floor"),
             ("Drop", f"whole pieces, 100% → {lo:.0%}"),
             ("Label", "MAG id on every header")]
    gap, fw = 0.42, W - 2 * M
    flow(s, M, BODY_TOP + 0.15, fw, 1.3, steps, size=18, gap=gap)
    bw = (fw - gap * (len(steps) - 1)) / len(steps)

    # a storyboard under each step: one deposited contig, cut, thinned, labeled
    lens = [5, 2, 4, 3, 6, 2, 3, 5, 4, 3]          # schematic piece lengths
    keep = [1, 0, 1, 1, 0, 1, 0, 1, 1, 0]          # which pieces survive the drop
    pad, pg, ph = 0.3, 0.06, 0.3
    sw = bw - 2 * pad
    unit = (sw - pg * (len(lens) - 1)) / sum(lens)

    def strip(x0, y, mode):
        x = x0
        for ln, k in zip(lens, keep):
            pw = ln * unit
            if mode == "cut" or k:
                rect(s, x, y, pw, ph, TEAL, shape=MSO_SHAPE.RECTANGLE)
                if mode == "label":         # a narrow flag on each surviving piece
                    rect(s, x, y - 0.13, 0.05, 0.13, AMBER, shape=MSO_SHAPE.RECTANGLE)
            elif mode == "drop":
                rect(s, x, y, pw, ph, WHITE, shape=MSO_SHAPE.RECTANGLE, line=MUTED)
            x += pw + pg

    ys = BODY_TOP + 1.85
    xs = [M + i * (bw + gap) + pad for i in range(3)]
    rect(s, xs[0], ys, sw, ph, MUTED, shape=MSO_SHAPE.RECTANGLE)    # the deposited contig
    strip(xs[0], ys + 0.55, "cut")
    strip(xs[1], ys + 0.275, "drop")
    strip(xs[2], ys + 0.275, "label")

    def arrow_value(card):   # the arrow in the body font, which every renderer carries
        p = card.text_frame.paragraphs[0]
        r0 = p.runs[0]
        a, b = r0.text.split(" → ")
        r0.text = a
        for t, fn in (("  →  ", BODY), (b, HEAD)):
            r = p.add_run()
            r.text = t
            r.font.size, r.font.bold, r.font.name = r0.font.size, True, fn
            r.font.color.rgb = r0.font.color.rgb

    n_clean = sum(r["n"] for r in clean)
    cards = [(f"{PANEL_CLOSED_PCT}%", "panel genomes: one contig", TEAL),
             (f"{n_clean:,}", f"drafts, {len(clean)} completeness levels", TEAL),
             (f"{SKANI_COLLIDE[0]} → {SKANI_COLLIDE[1]}",
              "same-header queries → skani results", AMBER_TXT)]
    for i, (v, lab, col) in enumerate(cards):
        c = stat(s, M + i * (bw + gap), BODY_TOP + 3.3, bw, v, lab, color=col, h=1.5)
        if "→" in v:
            arrow_value(c)
    footer(s, "Random generator seeded by a CRC32 of the genome id · mag_validation/synth_mags.py")
    cr = D["ret"]["c100_reasons"]
    notes(s, (
        "Each panel genome is degraded in two steps rather than one. "
        f"First every deposited contig is cut into synthetic contigs of about {FRAG_MEAN_KB} kb "
        f"mean length with a {FRAG_MIN_KB} kb floor (MetaBAT2's default minimum contig "
        "length); this is required rather than cosmetic, because "
        f"{PANEL_CLOSED_PCT}% of panel genomes are a single deposited contig and "
        f"{PANEL_LT10_PCT}% have fewer than ten, so dropping deposited contigs could not reach a fine completeness "
        "grid and would make degradation severity depend on each reference's assembly "
        "quality, across a panel whose assemblies run from one contig to 15,664. "
        f"Then whole fragments are dropped at random until the target completeness is met, "
        f"giving {n_clean:,} uncontaminated drafts at {len(clean)} levels from 100% down to "
        f"{lo:.0%}; bases are never mutated, because skani compares k-mer sketches and what "
        "a MAG suffers is incompleteness, not divergence. "
        "Every contig header is prefixed with the MAG id because skani keys a query on its "
        f"first header and silently collapses collisions: {SKANI_COLLIDE[0]} variants "
        f"sharing one header came back as {SKANI_COLLIDE[1]} results, with no warning. "
        "The synthesizer can also splice in fragments from a different-phylum donor, but it "
        "overshot its contamination dose at low completeness, so every contamination claim "
        "was withdrawn and all results use the 0%-contamination grid. "
        f"The {FRAG_MIN_KB} kb floor has a cost: at full completeness "
        f"{cr['16s_only_on_contigs_dropped_by_min_frag']:,} MAGs lose their only 16S to it, "
        f"and {cr['genome_has_no_16s']} source genomes never had one. "
        "The random generator is seeded from a CRC32 of the genome id "
        "(mag_validation/synth_mags.py), so a given draft is byte-identical across runs and "
        "machines."))
    return s



# ------------------------------------------- the synthetic-genome step, re-examined
def s06b_weighting(prs, D):
    s = blank(prs)
    title(s, "Under k/n, most queries had no weight at all",
          sub="Union builds, before 17 Dec · why E3 now prices single genomes too")
    ch = hbar(s, M, BODY_TOP + 0.05, 7.6, 3.9, ["Controlled benchmark", "Deployment run"],
              [BENCH_N1 / 100, DEPLOY_N1 / 100], colors=[TEAL, MUTED], fmt="0.0%", vmin=0,
              vmax=1, gap=110, cat_size=14)
    chart_title(ch, "Answered queries for which one genome is selected")
    x2 = M + 7.6 + 0.4
    stat(s, x2, BODY_TOP + 1.05, W - M - x2, "k/n = 1",
         "for every function of a single selected genome: nothing to grade", color=AMBER_TXT,
         h=1.9)
    tf = takeaway(s, "E3 now grades single genomes too", M, 5.75, W - 2 * M)
    tf.paragraphs[0].alignment = PP_ALIGN.CENTER
    footer(s, f"Benchmark: exact-tie rule, k/n weights · deployment: {DEPLOY_ASVS:,} real ASVs, "
              "100-hit records")
    notes(s, "These counts describe the k/n weight of the union builds, in use for multi-genome "
             "selections until 2026-11-12 and for single-genome selections until 2026-12-17. "
             "Since then E3 grades single-genome selections too, so the weight is "
             "active on every answered query; this is the problem that change answers. "
             "The selector usually returns a single reference, and k/n then gave p = 1 for every "
             "function, so prFBA reduced to a two-level parsimony objective: that held for "
             f"{BENCH_N1}% of answered amplicons on the controlled benchmark under the "
             f"exact-tie rule, and for {DEPLOY_N1}% of answered ASVs in a {DEPLOY_ASVS:,}-ASV "
             "deployment run at the same 100-hit record depth. "
             "Where that weight was active its commonest fractional value was 0.5, and the "
             "selection size tracks database redundancy rather than query confidence: it is "
             "largest where one reference would suffice and falls to one where the query is "
             "novel, so k/n allocated the hedge inversely to need. Where several genomes are "
             f"merged they are often not a pangenome: {XPHYLUM_BENCH}% of the benchmark's "
             f"multi-genome tie sets span phyla, against {XPHYLUM_DEPLOY[0]}% of two-genome and "
             f"{XPHYLUM_DEPLOY[1]}% of larger deployment merges. The gene-content benchmarks "
             "in this deck score content without weights (the union or, on its own slides, the "
             "vote), so no accuracy number in them tests the weighting. Two slides do: the next tests p "
             "itself against the truth genomes, and the one after solves the prFBA objective "
             "on 360 benchmark amplicons in a declared, post-hoc in-silico test. On prior art: attaching a likelihood to each reaction on the "
             "same ModelSEED/KBase stack is likelihood-based gapfilling (Benedict 2014), the "
             "objective is GIMME's with prevalence in place of expression (Becker and Palsson "
             "2008), and pangenome profiles from a 16S call (PanFP) and nearest-genome copying "
             "(Piphillin) precede it; what is new is the combination of exact-tie selection at "
             "database depth with abstention.")
    return s


def s06d_wobj(prs, D):
    """The post-hoc weighted-objective test: one bar chart of degeneracy by objective, two
    stat cards for the flux effect; every number is read from its summary.json."""
    w = D["wobj"]
    v, c, chk = w["verdict"], w["contrasts"], w["checks"]
    if v.get("harness_defect"):
        raise SystemExit("weighted_objective/summary.json: harness defect; not reporting")
    cnt = "faces.opt.n_var_1e-3"
    pool = lambda ck, met: c[ck][met]["multi"]                      # noqa: E731
    base = pool("real-two_tier", cnt)["mean_comparator_weighted"]   # two-tier, stratum-weighted
    real = base + pool("real-two_tier", cnt)["mean_delta_weighted"]
    arms = [("two-tier (p = 1)", base),
            ("plain parsimony", real - pool("real-uniform", cnt)["mean_delta_weighted"]),
            ("real p", real),
            ("shuffled p", base + pool("shuffled-two_tier", cnt)["mean_delta_weighted"])]
    mid = pool("real-two_tier", "taf_face_mid")
    orc = pool("oracle-two_tier", "taf_face_mid")
    head = mid["mean_delta_weighted"] / orc["mean_delta_weighted"]
    n1 = chk["n1_real_identical_two_tier"]
    for ok, claim in (
            (v["H1"].startswith("detectable but below SESOI"), "H1 is below the SESOI"),
            (v["H1s_specific_to_p"], "the flux effect is specific to p"),
            (v["positive_control_oracle_expressible"], "the oracle can move flux"),
            (v["H2"].startswith("reduces degeneracy") and "NOT specific to p" in v["H2"]
             and v["H2_confirmed_at_1e-7_face"], "H2 reduces degeneracy, not specific to p"),
            (arms[3][1] < arms[2][1] < arms[0][1], "shuffled < real < two-tier"),
            (n1["identical"] == n1["n"], "n = 1: real and two-tier identical"),
            (chk["released_check"]["pass"] == chk["released_check"]["n"],
             "released_check passes on every amplicon")):
        if not ok:
            raise SystemExit("s06d_wobj: no longer true: " + claim)
    s = blank(prs)
    title(s, "The earlier weight broke ties; so did any gradation",
          sub="The weight before E3, k/n: did it steer flux toward true functions?")
    cw = 7.35
    chart_title(hbar(s, M, BODY_TOP + 0.05, cw, 4.2, [a for a, _ in arms],
                     [x for _, x in arms], colors=[MUTED, MUTED, TEAL, AMBER], fmt="0.0",
                     vmin=0, gap=70),
                "Gene-backed reactions left free among equally good solutions")
    rx, sw = M + cw + 0.4, (W - 2 * M - cw - 0.4 - 0.3) / 2
    pts = lambda x: sg(100 * x, 2)                                  # noqa: E731
    stat(s, rx, BODY_TOP + 0.35, 2 * sw + 0.3,
         f"{pts(mid['mean_delta_weighted'])} pts",
         f"truth-absent flux, % of gene-backed, real p vs two-tier [{pts(mid['ci_group'][0])}, "
         f"{pts(mid['ci_group'][1])}]; 1 pt would count", h=1.5)
    stat(s, rx, BODY_TOP + 2.15, 2 * sw + 0.3, f"{rd(100 * head, 0)}%",
         "of what an oracle weighting achieves", h=1.5)
    tf = takeaway(s, "Exchange term dominates: the weights only pick among ties", M, 5.75,
                  W - 2 * M)
    tf.paragraphs[0].alignment = PP_ALIGN.CENTER
    n_multi = pool("real-two_tier", cnt)["n"]
    footer(s, f"Declared post hoc · {n_multi} multi-genome + {n1['n']} single-genome amplicons, "
              "leave-genus-out benchmark · pooled n ≥ 2, 95% group-cluster CI")
    dg = pool("real-two_tier", cnt)
    rs = pool("real-shuffled", "taf_face_mid")
    rsc = pool("real-shuffled", cnt)
    mn = pool("real-two_tier", "taf_face_min")
    exs = chk["exchange_term_rel_spread_ex100"]
    notes(s, "The weight tested here is k/n, in use before E3. "
             "A declared, post-hoc in-silico test of the prFBA objective (design and results: "
             "region_validation/shared_reference/WEIGHTED_OBJECTIVE_TEST.md and "
             "WEIGHTED_OBJECTIVE_RESULTS.md). Each amplicon's union is built into a gapfilled "
             "ModelSEED model, and the objective is solved with real p, with every gene-backed "
             "p = 1 (what a single-genome selection gives), with p shuffled among the gene-"
             "backed reactions, with plain parsimony, and with an oracle that prices only the "
             "reactions the source genome's own draft lacks. Flux is measured over the whole "
             "optimal face, as a fraction of the two-tier arm's gene-backed flux. Real p lowers "
             f"truth-absent flux by {pts(mid['mean_delta_weighted'])} points "
             f"[{pts(mid['ci_group'][0])}, {pts(mid['ci_group'][1])}] at the face midpoint, below the "
             f"1-point smallest effect of interest; at the face minimum the interval includes 0 "
             f"({pts(mn['mean_delta_weighted'])} [{pts(mn['ci_group'][0])}, {pts(mn['ci_group'][1])}]). "
             f"Real minus shuffled p is {pts(rs['mean_delta_weighted'])} points; the oracle "
             f"reaches {pts(orc['mean_delta_weighted'])} points, so p achieves "
             f"{rd(100 * head, 0)}% of what the oracle weighting achieves. Degeneracy falls "
             f"from {rd(base, 1)} to {rd(real, 1)} variable gene-backed reactions "
             f"({sg(dg['mean_delta_weighted'], 1)} [{sg(dg['ci_group'][0], 1)}, "
             f"{sg(dg['ci_group'][1], 1)}]), but shuffled p leaves fewer still ({rd(arms[3][1], 1)}; "
             f"real minus shuffled {sg(rsc['mean_delta_weighted'], 1)}), so the tie-breaking "
             "comes from any gradation of the costs, not from p's information. The exchange "
             "term is about 99% of the objective and is the same under every weighting on "
             f"{exs['n_le_1e-6']} of {exs['n']} amplicons, so the internal weights only choose "
             "among solutions of equal exchange flux. At n = 1 the "
             f"weighted and two-tier objectives return identical solutions ({n1['identical']} of "
             f"{n1['n']}). The released single-model path of MSProbability.prFBA does not run "
             "as shipped; the test used a corrected copy, checked on every amplicon against the "
             "released source run with its two failing lines corrected "
             f"({chk['released_check']['pass']} of {chk['released_check']['n']}); a fix is pushed on "
             "ModelSEEDpy branch fix-prfba-single-model (b6857a0, 09856f5), merged into "
             f"freiburgermsu/ModelSEEDpy main as pull request #{MSPROB_PR} on 2026-11-17. "
             "Truth is an annotation-level proxy; the decision rules were amended after a "
             "10-amplicon smoke, before the full run.")
    return s


# ------------------------------------------------------------ the random panel
def s21_random_panel(prs, D):
    s = blank(prs)
    title(s, "Three panels, from flattened to the database's mix",
          sub="Same size and pipeline; sampled on three different principles")
    P = ("original", "kmeans", "random")
    C = {k: composition(v) for k, v in D["sel3"].items()}
    ids = {k: {e["genome_id"] for e in v} for k, v in D["sel3"].items()}
    rows = [["", "Taxonomy-stratified", "k-means (16S)", "Uniform random"],
            ["Archaea"] + [f"{C[p]['arc_pct']:.1f}%" for p in P],
            ["Phyla"] + [f"{C[p]['phyla']}" for p in P],
            ["Named genera"] + [f"{C[p]['genera']:,}" for p in P],
            ["Genus Gini"] + [f"{C[p]['gini']:.3f}" for p in P]]
    tbl = table(s, M, BODY_TOP + 0.15, 8.3, rows, col_w=[1.85, 2.35, 2.05, 2.05], size=17,
                row_h=0.8)
    for j, p in enumerate(P, 1):                 # each panel's color, as in its figure
        tbl.cell(0, j).fill.fore_color.rgb = PANEL_COLORS[p]
    pool = D["random_meta"]["n_admissible_genomes"]
    shared = len(ids["original"] & ids["kmeans"] & ids["random"])
    x = M + 8.3 + 0.35
    stat(s, x, BODY_TOP + 0.15, W - M - x, f"{pool:,}",
         "admissible organisms: the pool behind k-means and random", h=1.85)
    stat(s, x, BODY_TOP + 0.15 + 2.15, W - M - x, f"{shared}",
         "organisms in all three panels: largely disjoint samples", h=1.85)
    takeaway(s, "Random is the null: no correction, the pool's own skew", M, 6.0,
             W - 2 * M)
    footer(s, f"Each panel 10,000 organisms · random panel drawn uniformly, seed "
              f"{D['random_meta']['seed']}")
    ov = lambda a, b: len(ids[a] & ids[b])   # noqa: E731
    notes(s, (
        "We asked whether the benchmark panel decides the answer, so the 16S validation and "
        "the core of the MAG validation were repeated on two further panels of the same size. "
        "The taxonomy-stratified original square-root-flattens availability, up-weights rare "
        "phyla and archaea and keeps one organism per species; the k-means panel takes the "
        "organism nearest each of 10,000 k-means++ centroids over the "
        f"{D['random_meta']['n_admissible_sequences']:,} full-length 16S embeddings; the random "
        f"panel draws 10,000 organisms uniformly (seed {D['random_meta']['seed']}) from the same "
        f"{pool:,} admissible organisms, with the original panel's representative-16S rule. "
        "The random panel is the null: it applies no correction, so Archaea fall to "
        f"{C['random']['arc_pct']:.1f}% against {100 * POOL_ARCHAEA / pool:.1f}% of the pool, "
        f"its largest genus contributes {C['random']['largest']} organisms "
        f"({C['original']['largest']} on the stratified panel), and it holds "
        f"{C['random']['species']:,} species against {C['kmeans']['species']:,} for k-means "
        f"and {C['original']['species']:,} for the stratified panel. The three schemes order "
        "identically on every diversity axis, the stratified panel most even and the random "
        f"panel most concentrated. They overlap little: {ov('original', 'kmeans')} organisms "
        f"stratified and k-means, {ov('original', 'random')} stratified and random, "
        f"{ov('kmeans', 'random')} k-means and random, {shared} in all three. Before any "
        "comparison, each comparison's crude column was required to reproduce the panel's own "
        f"scorer exactly: {3 * len(D['tp3']['cells'])} of {3 * len(D['tp3']['cells'])} "
        f"amplicon cells and {3 * len(D['tp3g']['cells'])} of {3 * len(D['tp3g']['cells'])} "
        "GTDB cells."))
    return s


def s22_three_panel(prs, D):
    s = blank(prs)
    title(s, "Coverage falls on the random panel; quality holds",
          sub="Phylum-standardized, 113 shared phyla · self-exclusion at τ = 0.987")
    P = ("original", "kmeans", "random")
    labs = ("Taxonomy-stratified", "k-means", "Uniform random")
    regs = list(REG_LABEL)
    sfx = D["tp3"]["meta"].get("suffix") or ""          # which rule scored the three trees
    rule = ("legacy reducer" if sfx.endswith("_legacy") else
            "exact-tie union" if sfx else "mixed rules")
    cell = lambda r, ep: tp3_cell(D, r, "exclude_0.987", ep)            # noqa: E731
    eps = [("genus_coverage", "Genus coverage"),
           ("genecap_coverage", "Gene-capture coverage"),
           ("genus_cond_acc", "Genus accuracy (answered)"),
           ("genecap_cond_f1", "Gene-capture F1 (answered)")]
    vbar(s, M, BODY_TOP + 0.05, 7.75, 5.0, [lab for _, lab in eps],
         [(lab, [cell("V4", ep)[p]["phystd"] for ep, _ in eps]) for p, lab in zip(P, labs)],
         fmt="0.00", vmin=0, vmax=1.0, colors=[PANEL_COLORS[p] for p in P])
    est = lambda r, ep, k: cell(r, ep)[k]["est"]                          # noqa: E731
    rmo, kmo, rmk = ("delta_random_minus_original", "delta_kmeans_minus_original",
                     "delta_random_minus_kmeans")
    covc = [cell(r, ep)[rmo] for r in regs for ep in ("genus_coverage", "genecap_coverage")]
    cov = [c["est"] for c in covc]
    gen = [est(r, "genus_cond_acc", k) for r in regs for k in (rmo, kmo)]
    fam = max(abs(est(r, "family_cond_acc", k)) for r in regs for k in (rmo, kmo, rmk))
    f1 = max(abs(est(r, "genecap_cond_f1", k)) for r in regs for k in (rmo, kmo, rmk))
    every = "every region" if all(c["excludes_zero"] for c in covc) else "by region"
    gtxt = ((f"up to {sg(max(gen), 2)}", "conditional genus accuracy, alternative panels higher")
            if min(gen) > 0 else (f"≤ {rd(max(map(abs, gen)), 2)}",
                                  "conditional genus accuracy, either direction"))
    x, w, h, gap = M + 7.75 + 0.3, W - M - (M + 7.75 + 0.3), 1.45, 0.3
    for i, (v, lab, col) in enumerate([
            (f"{sg(max(cov), 2)} to {sg(min(cov), 2)}",
             f"coverage, random − stratified, {every}", AMBER_TXT),
            gtxt + (TEAL,),
            (f"≤ {rd(f1, 3)}", "conditional gene-capture F1, any two panels", TEAL)]):
        stat(s, x, BODY_TOP + 0.05 + i * (h + gap), w, v, lab, color=col, h=h)
    footer(s, f"Chart: V4 · record depth {DEPTH} · {rule} · 1,000 phylum-stratified "
              "bootstrap replicates")
    v4g = cell("V4", "genus_coverage")
    keep = [cell(r, ep)[rmo]["est"] / (cell(r, ep)["random"]["crude"]
                                       - cell(r, ep)["original"]["crude"])
            for r in regs for ep in ("genus_coverage", "genecap_coverage")]
    gci = sum(cell(r, "genus_cond_acc")[rmo]["excludes_zero"] for r in regs)
    f1r = [-est(r, "genecap_cond_f1", rmo) for r in regs]
    notes(s, (
        "Every rate here is phylum-standardized over the 113 phyla present in all three "
        "panels, restricted to organisms with a full-length best 16S, under self-exclusion "
        f"at τ = 0.987, with all three panels scored at record depth {DEPTH} under the {rule}; "
        "intervals are 1,000 phylum-stratified bootstrap replicates. The chart shows "
        f"V4: genus coverage is {rd(v4g['original']['phystd'])}, "
        f"{rd(v4g['kmeans']['phystd'])} and {rd(v4g['random']['phystd'])} on the stratified, "
        f"k-means and random panels, a random-minus-stratified difference of "
        f"{sg(v4g[rmo]['est'])} ({sg(v4g[rmo]['ci'][0])} to {sg(v4g[rmo]['ci'][1])}) against "
        f"{sg(v4g['random']['crude'] - v4g['original']['crude'])} crude. In every region, "
        f"genus and gene-capture coverage fall by {rd(-max(cov), 2)} to {rd(-min(cov), 2)} on "
        "the random panel, every interval excludes zero, and the standardized gap keeps "
        f"{100 * min(keep):.0f}–{100 * max(keep):.0f}% of the crude one, so composition is a "
        "minority of it. Quality given an answer moves far less. Conditional genus accuracy "
        "is higher on both alternative panels than on the stratified one in every region, by "
        f"up to {rd(max(gen), 2)} (random minus stratified excludes zero in {gci} of "
        f"{len(regs)} regions). Conditional family accuracy differs by at most {rd(fam, 2)} "
        "between any two panels, and conditional gene-capture F1 by at most "
        f"{rd(f1, 3)}: it is lower on the random panel by {rd(min(f1r), 3)} to "
        f"{rd(max(f1r), 3)}, an order of magnitude below the coverage gap; the MAG arm, "
        "scored against each panel as its own reference, stays within the same bound."))
    return s


def s23_reversal(prs, D):
    import csv
    s = blank(prs)
    title(s, "Against a dense reference the sign reverses",
          sub="Same panels: 16S coverage falls, genome resolve rate rises")
    P = ("original", "kmeans", "random")
    labs = ("Taxonomy-stratified", "k-means", "Uniform random")
    sfx = D["tp3"]["meta"].get("suffix") or ""          # which rule scored the three trees
    rule = ("legacy reducer" if sfx.endswith("_legacy") else
            "exact-tie union" if sfx else "mixed rules")
    v4 = tp3_cell(D, "V4", "exclude_0.987", "genus_coverage")
    gt = next(c for c in D["tp3g"]["cells"]
              if c["regime"] == "exclude" and c["completeness"] == 1.0)
    vbar(s, M, BODY_TOP + 0.05, 7.75, 4.5,
         ["16S V4 · genus coverage", "MAG vs GTDB · resolve rate"],
         [(lab, [v4[p]["phystd"], gt[p]["phystd"]]) for p, lab in zip(P, labs)],
         fmt="0.00", vmin=0, vmax=0.9, colors=[PANEL_COLORS[p] for p in P])
    takeaway(s, "The coverage gap tracks the record, not the organisms", M, 6.18, 7.75)

    def emptied(path):
        """% of MAGs whose GTDB record is capped (100 hits) under inclusion and empty
        under species exclusion -- the genome-scale counterpart of an emptied record."""
        rows = list(csv.DictReader(open(path)))
        inc = {r["mag"]: int(r["n_hits"]) for r in rows if r["regime"] == "include"}
        exc = [r for r in rows if r["regime"] == "exclude"]
        return 100 * sum(inc.get(r["mag"], 0) >= 100 and int(r["n_hits"]) == 0
                         for r in exc) / len(exc)
    ge = {p: emptied(os.path.join(REPO, *f)) for p, f in (
        ("original", ("mag_validation", "out_gtdb", "gtdb_cells_2000.csv")),
        ("kmeans", ("mag_validation_km", "out_gtdb", "gtdb_cells.csv")),
        ("random", ("mag_validation_rnd", "out_gtdb", "gtdb_cells.csv")))}
    dg = gt["delta_random_minus_original"]
    x, w = M + 7.75 + 0.3, W - M - (M + 7.75 + 0.3)
    stat(s, x, BODY_TOP + 0.3, w, sg(dg["est"], 2),
         f"random − stratified against GTDB, 95% CI {sg(dg['ci'][0], 2)} to "
         f"{sg(dg['ci'][1], 2)}", color=SEA_TXT, h=1.85)
    stat(s, x, BODY_TOP + 0.3 + 2.15, w,
         "< 1%" if max(ge.values()) < 1 else f"{max(ge.values()):.1f}%",
         f"GTDB records emptied by exclusion; 16S: {EMPTIED['original']}–"
         f"{EMPTIED['random']}%", color=TEAL, h=1.85)
    footer(s, "Phylum-standardized · GTDB r226, exclusion at ANI ≥ 95 · 16S at record "
              f"depth {DEPTH}, {rule}")
    n = D["tp3g"]["meta"]["n_genomes"]
    dex = [c["delta_random_minus_original"]["est"] for c in D["tp3g"]["cells"]
           if c["regime"] == "exclude"]
    mag = max(abs(c[k]["est"]) for c in D["tp3p"]["cells"] if c["regime"] == "exclude"
              for k in c if k.startswith("delta_cond_f1"))
    amp = max(abs(c[k]["est"]) for c in D["tp3"]["cells"]
              if c["regime"] == "exclude_0.987" and c["endpoint"] == "genecap_cond_f1"
              for k in c if k.startswith("delta_"))
    notes(s, (
        "The GTDB arm settles whether the amplicon coverage gap reflects the organisms or the "
        "record. It searches synthetic MAGs of an approximately 20% phylum-proportional "
        f"subsample of each panel ({n['original']:,}, {n['kmeans']:,} and {n['random']:,} "
        f"scored organisms) against the {GTDB_REPS:,} species-representative genomes of GTDB "
        "r226, excluding the source species at ANI 95, with a record 100 hits deep"
        + (", as deep as the amplicon record" if DEPTH == 100 else "")
        + ". Species exclusion empties a depth-capped GTDB record for "
        f"under 1% of MAGs ({ge['original']:.1f}%, {ge['kmeans']:.1f}% and "
        f"{ge['random']:.1f}%), against {EMPTIED['original']}%, {EMPTIED['kmeans']}% and "
        f"{EMPTIED['random']}% of full-length 16S queries. With identity measured over the "
        "genome, the alternative panels resolve more novel organisms, not fewer: "
        f"{rd(gt['random']['phystd'])} and {rd(gt['kmeans']['phystd'])} against "
        f"{rd(gt['original']['phystd'])} at full completeness, standardized over the "
        f"{D['tp3g']['meta']['n_common_phyla']} shared phyla, a random-minus-stratified "
        f"difference of {sg(dg['est'])} ({sg(dg['ci'][0])} to {sg(dg['ci'][1])}) that stays "
        f"between {sg(min(dex))} and {sg(max(dex))} at every completeness down to 30%. The "
        f"median best surviving relative sits at {GTDB_BEST_ANI['random']} and "
        f"{GTDB_BEST_ANI['kmeans']} ANI for the random and k-means panels against "
        f"{GTDB_BEST_ANI['original']} for the stratified one: "
        "organisms drawn in proportion to the database come from well-sampled clades, while "
        "the stratified panel reaches into sparse ones. What this licenses: the headline "
        "self-exclusion coverage is a property of the stratified panel at record depth "
        f"{DEPTH}, a lower bound whose tightness depends on the panel, and the claim that "
        "replicates on all three panels is the conditional one: standardized conditional "
        f"gene-capture F1 differs by at most {rd(max(amp, mag), 3)} between any two panels in "
        "either arm."))
    return s


# --------------------------------------------------------------- the audit
def s24_audit(prs, D):
    s = blank(prs)
    title(s, "How the work was checked",
          sub="Checks since the Nov 1 deck · each claim re-derived from the primary files")
    ok, n = D100_REPORT_CHECK
    cw, gap = (W - 2 * M - 2 * 0.3) / 3, 0.3
    for i, (v, lab, col) in enumerate([
            (f"{ok} / {n}", "depth-100 report claims confirmed", TEAL),
            (" · ".join(map(str, MS_D100_ROUNDS)),
             f"manuscript findings in {len(MS_D100_ROUNDS)} rounds, all fixed", AMBER_TXT),
            (f"{TEMPLATE_PR_ROUNDS} rounds", "ModelSEED PR reviews; one caught a NadX block",
             TEAL)]):
        stat(s, M + i * (cw + gap), BODY_TOP + 0.05, cw, v, lab, color=col, h=1.5)
    tax = sum(r["abstention"]["exclude_0.987"]["all"]["all"]["n_abstained"]
              for r in D["tax"]["regions"].values())
    sel = D["sel_legacy_abst"]
    rows = [["Fault caught", "Status"],
            ["Gapfiller's ATP screen blocked only its own test", "fixed · panel rebuilt 25 Dec"],
            ["Model builder skips names with several functions", "split in the rebuilt panel"],
            ["BV-BRC lookup by accession missed copies", "recounted: 67 MAGs, not 0"],
            ["Dropped-bin refinement ran without coverage", "rerun: 16 genomes, not 17"],
            [f"Legacy abstentions: {tax:,} vs {sel:,}", "open"],
            ["Source-taxon mismatch, k-means/random", "open"]]
    tbl = table(s, M, BODY_TOP + 1.85, W - 2 * M, rows, col_w=[8.6, W - 2 * M - 8.6],
                size=16, row_h=0.47, emph_col=1)
    for i, row in enumerate(rows[1:], 1):
        if row[1] == "open":
            for r in tbl.cell(i, 1).text_frame.paragraphs[0].runs:
                r.font.color.rgb = AMBER_TXT
    footer(s, "Report check: region_validation_d100/D100_VS_D20.md section 5 · PR texts: "
              "region_validation/shared_reference/")
    mm = SRC_TAXON_MISMATCH
    notes(s, (
        "Since the last deck, the depth-100 rerun and everything built on it went through "
        "adversarial checks that re-derive each claim from the primary files. The report "
        "comparing the depth-100 rerun with the earlier results "
        "(region_validation_d100/D100_VS_D20.md) was "
        f"checked claim by claim by independent verifiers: {ok} of {n} claims confirmed, "
        "with the corrections listed in its section 5. The manuscript's depth-100 revision "
        f"went through three verification rounds, with {MS_D100_ROUNDS[0]}, "
        f"{MS_D100_ROUNDS[1]} and {MS_D100_ROUNDS[2]} findings, every one applied; a fourth "
        "re-derived every number the switch to the exact-tie union changed or added, about "
        f"580, found none wrong, and found {MS_D100_ROUNDS[3]} text and figure defects, all "
        "fixed (region_validation_d100/UNION_VERIFICATION.md). The "
        f"ModelSEED template PR texts went through {TEMPLATE_PR_ROUNDS} rounds of review; one "
        "caught that the first fix set NadX to the database's reverse direction, which "
        "blocks the first step of NAD synthesis in organisms without NadB, so the fix became "
        "five reactions with L-aspartate oxidase (rxn08167) restricted forward. Faults "
        "caught on the way: the ModelSEEDpy fork's MSBuilder.build_and_gapfill drops the "
        "gapfiller's reversals; amendment A-C12 applies them in this project's own gapfill step, "
        "and the fork is fixed on a branch whose own build_and_gapfill now reproduces the "
        "harness's models, while the unfixed builder returned all four test models unable to "
        "grow (PR text: region_validation/shared_reference/PR_ModelSEEDpy_gapfill_reversals.md; "
        f"opened on 2026-10-29 as freiburgermsu/ModelSEEDpy PR #{REVERSALS_PR}, merged into main on 2026-11-17). "
        "The editable ModelSEEDpy install moved under the first A-C12 launch, so both passes "
        "were rerun pinned to the pre-registered commit, which reproduces every stored row; "
        "the commits it had moved to fix two real build defects (demand reactions built as "
        "free sources of six drain compounds, invisible to the validity gate, and an "
        "ATP-correction step that could undo its own loop filter), so amendment A-C13 reran "
        "both passes on them; four manuscript "
        "figures were still the earlier renders under the revised captions and were "
        "re-rendered. "
        "Two later faults are in the same library. The gapfiller's ATP screen (2026-12-21), "
        "meant to keep energy loops out, blocked only its own ATP test reaction in all 84 panel "
        "models re-run, so 1,840 of 10,000 truth models failed the gate and passing models are "
        f"affected too. {GAPFILL_FIXES}. The model builder (2026-12-22) looked up a name that lists "
        "several functions as one, which lost about 100 gene-backed reactions per model, in truth and "
        f"predictions alike. {PANEL_REBUILD[0].upper()}{PANEL_REBUILD[1:]} (see the slides on the gapfill "
        "screen and on multi-function names). "
        "Two results were corrected while the manuscript was being updated. The clearinghouse counts "
        "had matched genomes to BV-BRC by accession only: 67 of the 485 abstaining salterns MAGs have an "
        "independent relative that BV-BRC has annotated, where the first count said none, and 41,743 "
        "leftover contigs lie on genomes that BV-BRC has annotated, not 5,389 (12,341 of them on genomes not built from the "
        "same samples). The refinement of dropped bins had run without coverage evidence; repeated, it "
        "gives 16 genomes, not 17. "
        "Two stay open: the legacy reducer's two scoring passes disagree on self-exclusion "
        f"abstentions ({tax:,} in score_taxacc's estimator path against {sel:,} in the "
        f"gene-capture selection), and in {mm[0]}–{mm[1]} full-length rows per k-means and "
        "random tree the cells' source taxon differs from the truth file's, an effect of at "
        f"most {mm[2]} points on the emptied share. Earlier audits checked "
        f"{sum(AUDIT_CLAIMS)} manuscript claims ({sum(AUDIT_DEFECTS)} defects corrected) and "
        f"{DECK_AUDIT[0]} deck claims plus {FIX_AUDIT[0]} over the fixes ({DECK_AUDIT[1]} and "
        f"{FIX_AUDIT[1]} defects), all fixed, and our own runs caught "
        f"{len(PIPELINE_CAUGHT)} pipeline faults before that. The results added since the "
        "Nov 1 deck were checked the same way, each in its own file: Stage E re-derived "
        "independently from the raw inputs, every E0–E3 number to within 5e-8 "
        "(region_validation/shared_reference/data/pfunc_estimators/verification/"
        "VERIFICATION.md); Stage O re-derived with separate code, every confirm-half number "
        "reproduced (data/objective_tuning/verification/VERIFICATION.md); and the "
        "seven-reaction template fix validated through gapfilling against amendment A-C13 "
        "(ModelSEEDTemplates-draftloops validation/REPORT.md)."))
    return s


def s06c_calibration(prs, D):
    import csv
    import re
    from pptx.chart.data import XyChartData
    from pptx.enum.chart import XL_MARKER_STYLE
    from pptx.enum.dml import MSO_LINE_DASH_STYLE
    from pptx.oxml.ns import qn
    if not D["calib_ok"]:
        raise SystemExit("calibration/assertions.json: a required check failed; not reporting")
    s = blank(prs)
    title(s, "The earlier weight, p = k/n, was overconfident",
          sub="Why E3 replaced it · where k/n varies: selections of two or more genomes")
    # observed presence at each exact p: multi-genome selections, and n = 1 for contrast
    pts = {}
    with open(os.path.join(SR, "data", "calibration", "reliability.csv")) as fh:
        for r in csv.DictReader(fh):
            if (r["analysis"], r["run"], r["space"], r["stratum_kind"], r["denominator"],
                    r["bin_scheme"]) != ("primary_controlled", "exact_tie|d100", "ec", "all",
                                         "union", "exact_or_decile"):
                continue          # "d100" here is reference density 1.0, not record depth
            m = re.fullmatch(r"n=(\d+),p=(\d+)/(\d+)", r["bin"])
            if m and r["pop"] == ("single" if m.group(1) == "1" else "multi"):
                pts.setdefault(int(m.group(1)), []).append(
                    (float(r["mean_p"]), float(r["obs_freq"])))
    for v in pts.values():
        v.sort()
    E = D["calib"]["ec"]
    mu, n2 = E["multi|all=all"], E["n2|all=all"]
    slope = mu["union"]["calib_slope_wls"]
    skill = n2["union"]["bss_vs_const"]
    dF1 = E["all|all=all"]["binary"]["p_ge_0.5"]["d_macro_F1_vs_union"]
    sesoi = D["calib"]["meta"]["sesoi_delta_f1"]
    share2 = n2["n_cells"] / mu["n_cells"]
    # the slide's claims, checked against the data they summarize
    for ok, claim in (
            (all(b[1] > a[1] for nn in (2, 3, 4) for a, b in zip(pts[nn], pts[nn][1:])),
             "presence rises with p within n = 2, 3, 4"),
            (slope["hi"] < 1, "the calibration slope's CI lies below 1 (overconfident)"),
            (skill["lo"] < 0 < skill["hi"], "the n = 2 skill CI spans 0"),
            (abs(dF1["est"]) < sesoi, "thresholding moves macro F1 by less than the SESOI")):
        if not ok:
            raise SystemExit("s06c_calibration: no longer true: " + claim)
    num = lambda x, d: sg(x, d) if x < 0 else rd(x, d)   # noqa: E731
    # the reliability diagram
    cd = XyChartData()
    srs = ([("calibrated", [(0.0, 0.0), (1.0, 1.0)])]
           + [(f"{nn} genomes", pts[nn]) for nn in (2, 3, 4)] + [("one genome", pts[1])])
    longest = max(len(xy) for _, xy in srs)
    for name, xy in srs:
        se = cd.add_series(name)
        # repeat the last point: LibreOffice drops XY series shorter than the longest one
        for xv, yv in list(xy) + [xy[-1]] * (longest - len(xy)):
            se.add_data_point(xv, yv)
    gf = s.shapes.add_chart(XL_CHART_TYPE.XY_SCATTER_LINES, Inches(M), Inches(BODY_TOP),
                            Inches(7.35), Inches(5.25), cd)
    ch = gf.chart
    style_chart(ch, legend=True, size=12)
    ch.legend.font.size = Pt(12)
    for ax, lab in ((ch.category_axis, "p(function) = k / n"),
                    (ch.value_axis, "observed presence")):
        ax.minimum_scale, ax.maximum_scale, ax.major_unit = 0, 1, 0.25
        ax.has_major_gridlines = True
        ax.major_gridlines.format.line.color.rgb = RGBColor(0xDC, 0xE6, 0xE6)
        ax.major_gridlines.format.line.width = Pt(0.75)
        ax.format.line.color.rgb = RGBColor(0xC8, 0xD4, 0xD6)
        ax.tick_labels.font.size = Pt(12)
        ax.tick_labels.font.color.rgb = MUTED
        ax.tick_labels.number_format, ax.tick_labels.number_format_is_linked = "0.00", False
        ax.has_title = True
        atf = ax.axis_title.text_frame
        atf.text = lab
        for r in atf.paragraphs[0].runs:
            r.font.size, r.font.bold, r.font.name = Pt(13), False, BODY
            r.font.color.rgb = INK
    dot, diamond = XL_MARKER_STYLE.CIRCLE, XL_MARKER_STYLE.DIAMOND
    styles = [(MUTED, 1.5, None, True), (SEAFOAM, 2.5, dot, False), (TEAL, 2.5, dot, False),
              (DEEP, 2.5, dot, False), (AMBER, 0, diamond, False)]
    for se, (col, wid, mk, dash) in zip(ch.series, styles):
        se.smooth = False
        if wid:
            se.format.line.color.rgb = col
            se.format.line.width = Pt(wid)
            if dash:
                se.format.line.dash_style = MSO_LINE_DASH_STYLE.DASH
        else:
            se.format.line.fill.background()
        if mk is None:
            se.marker.style = XL_MARKER_STYLE.NONE
        else:
            se.marker.style = mk
            se.marker.size = 10 if mk == dot else 13
            se.marker.format.fill.solid()
            se.marker.format.fill.fore_color.rgb = col
            se.marker.format.line.color.rgb = WHITE
    # label the two points the argument rests on: p = 1/2 of a two-way tie, and n = 1
    half = next(i for i, (xv, _) in enumerate(pts[2]) if abs(xv - 0.5) < 1e-6)
    for se, i, yv, pos in ((ch.series[1], half, pts[2][half][1], XL_LABEL_POSITION.LEFT),
                           (ch.series[4], 0, pts[1][0][1], XL_LABEL_POSITION.BELOW)):
        dl = se.points[i].data_label
        dl.has_text_frame = True
        dl.text_frame.text = rd(yv, 3)
        dl.position = pos
        for r in dl.text_frame.paragraphs[0].runs:
            r.font.size, r.font.bold = Pt(13), True
            r.font.color.rgb = INK
        dLbl = dl._dLbl                  # a white backing, so the label never sits on a line
        sp = dLbl.makeelement(qn("c:spPr"), {})
        fill = sp.makeelement(qn("a:solidFill"), {})
        fill.append(fill.makeelement(qn("a:srgbClr"), {"val": "FFFFFF"}))
        sp.append(fill)
        dLbl.find(qn("c:tx")).addnext(sp)
    # three numbers
    sx, sw = 8.3, W - M - 8.3
    for i, (v, lab, col) in enumerate([
            (rd(slope["est"], 2), "calibration slope, two or more genomes (1 = calibrated)", TEAL),
            (num(skill["est"], 3), "skill over a constant, 2-way ties: CI spans 0", AMBER_TXT),
            (sg(dF1["est"], 4), f"macro F1 gain from p ≥ 0.5 ({sesoi} would count)", AMBER_TXT)]):
        stat(s, sx, BODY_TOP + 0.05 + i * 1.45, sw, v, lab, color=col, h=1.15)
    takeaway(s, "Presence rose with k/n, but more slowly", sx, 5.95, sw, size=17)
    footer(s, "Controlled genus-blocked benchmark · exact-tie rule, full reference density · EC "
              "level · intervals in the notes")
    pooled = E["all|all=all"]["union"]          # p = 1: agreeing references vs a single one
    p1m, p1s = pooled["obs_p1_multi"], pooled["obs_p1_single"]
    three = ", ".join(rd(yv, 3) for _, yv in pts[3])
    big = mu["clusters"]["group"]["largest_share_points"]
    sk3, sk4 = (E[k]["union"]["bss_vs_const"]["est"] for k in ("n3|all=all", "n4+|all=all"))
    notes(s, "k/n was the weight of every build until E3 replaced it (multi-genome selections "
             "on 2026-11-12, every selection on 2026-12-17); the results here are why. "
             "This asks whether p(function) = k/n behaves as a probability that the function is "
             "present in the organism the amplicon came from, scored against the truth genomes "
             "of the controlled genus-blocked benchmark (exact-tie selector, full "
             f"reference density, EC level; the {mu['n_cells']:,} multi-genome selections among "
             f"{E['all|all=all']['n_cells']:,} scored cells). Where k/n varies, it ranks correctly: "
             "within selections of two, three and four genomes, observed presence rises strictly with "
             f"p (for three genomes {three} at p = 1/3, 2/3 and 1). It is overconfident: the "
             f"probability-scale calibration slope is {rd(slope['est'], 2)} "
             f"[{rd(slope['lo'], 2)}, {rd(slope['hi'], 2)}] "
             f"({rd(D['pfe']['all']['E0']['union_slope_wls']['est'], 2)} over all cells, one-genome "
             "cells included, where every p is 1 and k/n cannot rank at all; the slide on the four "
             "estimates uses all cells), a function at p = 1/2 is present "
             f"only {rd(pts[2][half][1], 3)} of the time, and p = 1 from two or more agreeing "
             f"references is present {rd(p1m['est'], 3)}, against {rd(p1s['est'], 3)} from a "
             "single reference. Over a constant confidence, p adds skill only for ties of "
             f"three or more genomes ({num(sk3, 3)} for three, {num(sk4, 3)} for more); for "
             f"two-way ties, {share2:.0%} of multi-genome cells, the Brier skill is "
             f"{num(skill['est'], 3)} [{num(skill['lo'], 3)}, {num(skill['hi'], 3)}], an "
             "interval that includes zero. Keeping only functions with p ≥ 0.5 changes the "
             f"benchmark's macro F1 by {sg(dF1['est'], 4)} [{rd(dF1['lo'], 4)}, "
             f"{rd(dF1['hi'], 4)}], far below the pre-registered {sesoi}. Caveats: the folds "
             "are genus-blocked, so every number is cross-genus transfer and pessimistic for "
             "deployment; intervals are cluster bootstraps over holdout groups, one of which "
             f"carries {big:.0%} of the multi-genome points; every join, invariant and leakage "
             "check in assertions.json passes. The revised manuscript draft reports this "
             "calibration.")
    return s


def s17b_c12_cause(prs, D):
    """Why C12 fails: five loop families, each closed by one MSGapfill reaction."""
    import csv
    with open(os.path.join(SR, "EGC_C12_gated_models.csv")) as fh:
        rows = list(csv.DictReader(fh))
    n_leak, n_genomes = len(rows), len({r["genome"] for r in rows})
    s = blank(prs)
    title(s, f"ATP from nothing in {n_leak} models, one reaction each",
          sub=("First run, before the fix · " if D["c12_rescored"] else "")
              + "each a closed loop that one gapfilled reaction completes")
    n_models = D["vts"]["baseline"]["n"]
    rev = [r for r in rows if r["cut_bounds"] == "[-1000.0, 0.0]"]     # added in reverse
    fams = {}
    for r in rows:
        k = r["msgapfill_cut"].replace("_c0", "")
        fams.setdefault(k, [0, r["cut_bounds"] == "[-1000.0, 0.0]", r["uphill_step"]])[0] += 1
    order = sorted(fams, key=lambda k: -fams[k][0])
    # enzyme names: ModelSEED database / the text of ModelSEEDTemplates PR #11
    enzyme = {"rxn09180": "Protoporphyrinogen oxidase", "rxn10966": "Nitrate reductase",
              "rxn08167": "Aspartate oxidase", "rxn00381": "Adenylylsulfate hydrolase",
              "rxn00084": "NADPH–H₂O₂ oxidoreductase"}
    label = {k: enzyme[k] + (" reversed" if fams[k][1] else " + catalase")
             + (" + NadX" if "NadX" in fams[k][2] else "") + f"\n{k}" for k in order}
    ch = hbar(s, M - 0.1, BODY_TOP - 0.05, 7.6, 4.9, [label[k] for k in order],
              [fams[k][0] for k in order], colors=[TEAL if fams[k][1] else DEEP for k in order],
              fmt="0", vmin=0, vmax=17, gap=50)
    chart_title(ch, "Models whose loop ends when this gapfilled reaction is removed")

    rx = 8.45
    rw = W - M - rx
    stat(s, rx, BODY_TOP, rw, f"{n_leak} / {n_models}",
         f"rebuilt models leak · {n_genomes} genomes", color=AMBER_TXT, h=1.35)
    for i, (sw, head, sub) in enumerate([
            (DEEP, "Template direction",
             "catalase only 2 H₂O + O₂ → 2 H₂O₂"),
            (TEAL, "Negative reverse penalty",
             f"reverse made cheaper · {len(rev)} of {n_leak}"),
            (RGBColor(0xA7, 0xB8, 0xBC), "Fork drops reversals", "growth only, no leak")]):
        y = BODY_TOP + 1.65 + i * 1.17
        rect(s, rx, y, rw, 0.87, LIGHT, shape=MSO_SHAPE.RECTANGLE)
        rect(s, rx, y, 0.14, 0.87, sw, shape=MSO_SHAPE.RECTANGLE)
        tf = textbox(s, rx + 0.32, y + 0.06, rw - 0.45, 0.75, anchor=MSO_ANCHOR.MIDDLE)
        para(tf, head, size=14.5, bold=True, color=INK, font=HEAD, first=True, space_after=1)
        para(tf, sub, size=12.5, color=MUTED, space_after=0)
    footer(s, f"{n_models} gapfilled models of {n_genomes} genomes, rebuilt · teal: added backwards "
              "· gapfilled on complete medium")

    base = D["vts"]["baseline"]
    kcal = next(r["uphill_step"].split(" kcal/mol")[0].split()[-1].lstrip("+") for r in rows
                if "rxn00006" in r["uphill_step"])                 # the catalase step's dG
    n_truth = sum(r["arm"] == "truth" for r in rows)   # one truth build serves both pipelines
    n_rows = sum(D["phgf_pre"]["meta"]["n_gated_out"].values())
    assert n_rows == n_leak + n_truth, "leaking models no longer match C12's gated rows"
    notes(s, (
        "The benchmark's validity check on its models (control C12: a gapfilled model must not make "
        f"ATP or biomass from water and protons) failed in the pre-registered run, on gapfilled "
        "models only: rebuilding every gapfilled model of the "
        f"{n_genomes} affected genomes ({n_models} models, truth first, exactly as the pipeline "
        f"orders them) reproduces the stored rows, and {n_leak} of them make ATP on water and "
        f"protons alone: these are C12's {n_rows} gated rows, since each of the {n_truth} truth "
        "models is shared by both pipelines and counts twice; "
        + ("none makes biomass. " if all(float(r["max_empty_biomass"]) == 0 for r in rows)
           else "some also make biomass. ")
        + "Every leak is a closed internal cycle (zero net exchange, persisting with every "
        "exchange closed), and in each leaking model exactly one reaction added by the final "
        "MSGapfill step is a single cut that abolishes the loop: the bars count those cuts, "
        + ", ".join(f"{k} {fams[k][0]}" for k in order) + ". "
        f"The catalase loop accounts for {n_leak - len(rev)}: every template allows catalase "
        f"(rxn00006) only as 2 H2O + O2 to 2 H2O2, uphill by {kcal} kcal/mol, and rxn09180 "
        "(anaerobic protoporphyrinogen oxidase) closes it. "
        f"In the other {len(rev)} the culprit (rxn10966, rxn08167 with draft NadX, rxn00381, "
        "rxn00084) is reversible in the template and carries a negative reverse penalty, so "
        "the gapfilling objective prices the reverse below the forward direction and adds it "
        "reversed. "
        "Separately, the ModelSEEDpy fork this pipeline runs (MSBuilder.build_and_gapfill, "
        "inlined in phenotype_fold.gapfill_block) integrates the gapfiller's new reactions but "
        f"drops its reversals; that causes no leak but left {base['no_growth']} of the "
        f"{n_models} models unable to grow (upstream ModelSEEDpy applies them). "
        "Later context (2026-12-21): the gapfiller has a screen meant to keep such loops out, "
        "and in ModelSEEDpy c2e31a0 it was found to block only its own ATP test reaction. That "
        "was shown for amendment A-C13 and for the 10,000-genome panel; that it was also off in "
        "this earlier run is an inference from the version dates. "
        "The failure is a reconstruction-pipeline artifact that touches every arm, truth "
        "included, not a property of any method. "
        "Sources: region_validation/shared_reference/EGC_C12_REPORT.md and "
        "EGC_C12_gated_models.csv (column msgapfill_cut)."))
    return s


def s17c_c12_fix(prs, D):
    """The validated fix, what running it involves, and what it would change."""
    import csv
    n_fix = {3: "Three", 4: "Four", 5: "Five", 6: "Six"}.get(len(C12_FIX_RXNS),
                                                           str(len(C12_FIX_RXNS)))
    s = blank(prs)
    title(s, f"{n_fix} template fixes clear the complete-medium leaks",
          sub="Catalase and the four other loop reactions set to their forward direction only")
    V = D["vts"]
    b0, br, fx = V["baseline"], V["base+rev"], V["PR1v2+rev"]
    commit = fx["templates"].rsplit("(", 1)[1].rstrip(")")      # "five-reaction fix (21a8084)"
    with open(os.path.join(SR, "EGC_C12_gated_models.csv")) as fh:
        n_genomes = len({r["genome"] for r in csv.DictReader(fh)})
    n_gf = D["phgf_pre"]["meta"]["n_candidates_eligible"]
    n_atp = D["phatp_pre"]["meta"]["n_candidates_eligible"]
    f1 = lambda k: rd(D["kg"]["arms"][k]["ec"]["population"]["f1"]["value"])   # noqa: E731
    table(s, M, BODY_TOP, 7.2, [
        [f"{fx['n']} models", "Shipped", "Reversals only", "Fix + reversals"],
        ["Leaking", f"{b0['leaking']}", f"{br['leaking']}", f"{fx['leaking']}"],
        ["New leaks", "n/a", f"{br['new_leaks']}", f"{fx['new_leaks']}"],
        ["Not growing", f"{b0['no_growth']}", f"{br['no_growth']}", f"{fx['no_growth']}"],
        ["Growth ratio", "n/a", "reference", f"{fx['passing_growth_median_ratio']:.3f}"]],
        col_w=[2.1, 1.5, 1.75, 1.85], size=15, row_h=0.56, emph_col=3)

    ox = 8.1                      # what passing the gate would mean, as one card
    card = rect(s, ox, BODY_TOP, W - M - ox, 2.8, DEEP)
    tf = card.text_frame
    tf.margin_left = tf.margin_right = Inches(0.3)
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    done = D["c12_rescored"]                  # the amended run has been scored
    c12 = D["ctl"]["C12"]
    passed = done and c12["status"] == "pass"
    if done:
        gm = D["phgf"]["meta"]
        para(tf, "The check passes" if passed else "The check still fails", size=28, bold=True,
             color=MINT if passed else AMBER, font=HEAD, first=True, space_after=6)
        para(tf, "EC numbers unchanged", size=16, color=WHITE, space_after=4)
        para(tf, f"{sum(gm['n_gated_out'].values())} of {gm['n_models']:,} gapfilled rows "
                 f"gated, all {n_gf} genomes, on complete medium", size=16, color=WHITE,
             space_after=0)
    else:
        para(tf, "C12 should pass", size=28, bold=True, color=MINT, font=HEAD, first=True,
             space_after=6)
        para(tf, "EC numbers unchanged", size=16, color=WHITE, space_after=4)
        para(tf, f"{n_gf - n_genomes} gapfilled genomes not yet tested", size=16, color=AMBER,
             space_after=0)

    flow(s, M, BODY_TOP + 3.15, W - 2 * M, 1.4, [
        ("Amend the protocol", "post hoc, disclosed"),
        ("ATP pass", f"{n_atp:,} genomes · " + ("re-run" if done else C12_RUN_HOURS['atp'])),
        ("Gapfilled pass", f"{n_gf} genomes · " + (
            f"{sum(D['phgf']['meta']['n_gated_out'].values())} gated" if done
            else C12_RUN_HOURS['gf'])),
        ("Rescore", ("all checks pass · valid" if passed else "controls and folds"))],
        size=17, gap=0.4)
    tf = takeaway(s, "Gapfilled on glucose, loops came back: see the gapfill-screen slide", M,
                  BODY_TOP + 4.78, W - 2 * M, color=AMBER_TXT, h=0.45)
    tf.paragraphs[0].alignment = PP_ALIGN.CENTER
    footer(s, f"ModelSEEDTemplates {commit}, validated first on the {n_genomes} affected "
              "genomes · " + (("amended run 2026-10-29, re-run on the re-scored data 2026-11-16"
                               if D["amend_label"] == "A-C13" else
                               "run 2026-10-27/28, ModelSEEDpy pinned at the pre-registered commit")
                              if done else "run not started; needs the authors' go-ahead"))

    outcome = ""
    if done:
        cg = D["c12cmp"]["all"]
        g_after, g_before = cg["gate"]["n_gated_after"], cg["gate"]["n_gated_before"]
        n_new = sum(cg["gate"]["new_leaks"].values())
        ng_b, ng_a = cg["growth"]["non_growing_before"], cg["growth"]["non_growing_after"]
        outcome = (
            "The amendment has since run (SPEC section 14, with ModelSEEDpy pinned to the "
            "commit the pre-registered run used, after the first launch was found importing a "
            "moved editable install)"
            + (", and amendment A-C13 (section 15) reran it on ModelSEEDpy c2e31a0, which "
               "fixes the builder's demand reactions and an ATP-correction step; the figures "
               "below are A-C13's" if D["amend_label"] == "A-C13" else "")
            + ". On the 2026-10-29 sample, the pre-registered run's own, the ATP pass on the "
            "corrected templates reproduced the pre-registered pass row for row, and the "
            f"gapfilled pass gated {g_after} of {cg['n_rows']:,} rows against {g_before}, with "
            f"{n_new} new leaks in all {n_gf} genomes, the {n_gf - n_genomes} outside the "
            f"validation included, and {ng_a} non-growing models against {ng_b} "
            "(c13_vs_prereg_compare_*.json). " + rerun_sentence(D, rowforrow_said=True)
            + " Rescored, C11 and C12 "
            f"{'pass' if passed else 'do not both pass'} ({sum(D['phgf']['meta']['n_gated_out'].values())} "
            f"of {D['phgf']['meta']['n_models']:,} gapfilled rows gated) and the leave-genus-out "
            f"artifact is {'valid' if D['kg']['headline'].get('valid') else 'still invalid'}; the "
            "amendment changes no EC number "
            f"({f1('prfba_nestedcv')} against {f1('picrust2')} population EC F1). ")
    notes(s, (
        f"The fix restricts {n_fix.lower()} template reactions to their physiological direction "
        f"({', '.join(C12_FIX_RXNS)}; ModelSEEDTemplates {commit}) and applies the reversals "
        "the gapfiller proposes, which the pipeline's ModelSEEDpy fork drops. "
        f"Rebuilt from the patched template files over all {fx['n']} gapfilled models of the "
        f"{n_genomes} affected genomes, it takes the leaking models from {br['leaking']} to "
        f"{fx['leaking']} with {fx['new_leaks']} new leaks; every model grows "
        f"({fx['no_growth']} non-growers, against {b0['no_growth']} as shipped, all of them "
        "dropped reversals), and the models that already passed keep their growth (median "
        f"ratio {fx['passing_growth_median_ratio']:.3f} against the original templates with "
        "reversals applied). "
        + (outcome if done else (
        "Adopting it changes pre-registered pipeline settings, so it needs a SPEC amendment "
        "that records it was decided after C12 failed, and both phenotype passes must be "
        f"re-run on one template version: the ATP pass ({n_atp:,} genomes, "
        f"{D['phatp_pre']['meta']['n_models']:,} models, no gapfilling, about "
        f"{C12_RUN_HOURS['atp']}), because the change also alters its un-gapfilled drafts, "
        f"and the gapfilled pass ({n_gf} genomes, {D['phgf_pre']['meta']['n_models']:,} models, "
        f"about {C12_RUN_HOURS['gf']}), then the C11 identity control and the fold rescoring. "
        f"C12 should then pass, since all {D['phgf_pre']['meta']['n_gated_out']['truth']} gated "
        "truth rows sit in the validated genomes, "
        "and the leave-genus-out artifact becomes valid if every other hard control holds, "
        f"with its EC numbers unchanged ({f1('prfba_nestedcv')} against {f1('picrust2')}). "
        "The phenotype readouts move: small shifts in the ATP readout through the drafts, "
        f"larger ones in the gapfilled readouts as the {n_genomes} genomes return to every "
        "arm's denominator and growth counts the reversals; the headline null is unlikely to "
        "flip but must be re-checked. "
        f"The risk is the other {n_gf - n_genomes} gapfilled genomes, which were not part of "
        "the validation: a new leak there would leave C12 failing. ")) +
        "Limit: this holds for gapfilling on complete medium. Gapfilled on glucose, the same "
        "templates still gave ATP from nothing in 1,840 of the 10,000-genome panel's 9,996 truth "
        "models (18.4%), because the gapfiller's screen was off (see the slide on the gapfill "
        "screen). "
        "Sources: region_validation/shared_reference/C12_FIX_PLAN.md, C12_SCOPE.md and data/"
        "template_direction_audit/validation_summary.json (entries baseline, base+rev and "
        "PR1v2+rev)."))
    return s


def s14b_rule(prs, D):
    """The selection-rule decision that depth 100 forces: union vs legacy, side by side."""
    s = blank(prs)
    background(s, DEEP)
    c = D["cmpd"]["d100"]["by_region"]["ec"]["all"]["all"]
    # since the 2026-11 re-score the legacy reducer leads PICRUSt2 on the as-shipped population
    # axis and the union trails it: the title says the choice has that cost (computed)
    legacy_pop_ahead = (c["prfba_exclude_legacy"]["population"]["f1"]["value"]
                        > c["prfba_exclude"]["population"]["f1"]["value"])
    title(s, "One rule throughout: the exact-tie union"
          + (", at a population cost" if legacy_pop_ahead else ""), dark=True,
          sub="Decided 2026-10-27 · the legacy reducer stays a user option")
    regs = list(REG_LABEL)

    def kept(tree):
        a = [D["taxd"][tree]["regions"][r]["self_recovery"]["include"]["all"]["all"]
             for r in regs]
        return sum(x["self_selected"] for x in a), sum(x["self_in_top20"] for x in a)

    def v4(tree):
        return D["capd"][tree]["regions"]["V4"]["include"]["macro"]["precision"]["value"]

    def gapv(key):
        return c[key]["population"]["f1"]["value"] - c["picrust2"]["population"]["f1"]["value"]

    def gap(key):
        return sg(gapv(key))

    for rule, key in (("union", "prfba_exclude"), ("legacy", "prfba_exclude_legacy")):
        if abs(D["gapci"][rule][0] - gapv(key)) > 5e-4:      # summary values carry 4 dp
            raise SystemExit(f"s14b_rule: bootstrap gap {D['gapci'][rule][0]:.4f} from "
                             f"comparison_cells.csv.gz disagrees with comparison_summary.json "
                             f"{gapv(key):.4f} ({rule})")

    def sig(rule):
        """significant / significant, narrowly (the CI bound nearer zero within 0.001 of it)
        / n.s."""
        _, lo, hi = D["gapci"][rule]
        if not (hi < 0 or lo > 0):
            return "n.s."
        return "significant, narrowly" if min(abs(lo), abs(hi)) < 0.001 else "significant"

    folds = [f for blk in (D["kg"], D["kf"]) for k, f in sorted(blk["nested_cv"].items())
             if k.startswith("fold_")]
    wins = sum(f["inner_winner"] == "legacy" for f in folds)
    marg = [f["inner_f1"]["legacy"] - f["inner_f1"]["exact_tie"] for f in folds]
    ku, kl = kept("U100"), kept("L100")
    tbl = table(s, M, BODY_TOP + 0.05, W - 2 * M, [
        ["Original panel, depth 100", "Exact-tie union", "Legacy reducer"],
        ["Source kept when in the record", f"{rd(100 * ku[0] / ku[1], 1)}%",
         f"{rd(100 * kl[0] / kl[1], 1)}%"],
        ["Population gap to PICRUSt2", f"{gap('prfba_exclude')} ({sig('union')})",
         f"{gap('prfba_exclude_legacy')} ({sig('legacy')})"],
        ["Controlled benchmark, folds won", f"{len(folds) - wins} of {len(folds)}",
         f"{wins} of {len(folds)} (by {rd(min(marg))}–{rd(max(marg))})"],
    ], col_w=[5.0, 3.5, 3.63], size=19, row_h=0.9, dark=True, header_fill=TEAL)
    # under each population gap, its 95% genome-clustered bootstrap CI (gap_ci_d100.json)
    for j, rule in ((1, "union"), (2, "legacy")):
        _, lo, hi = D["gapci"][rule]
        para(tbl.cell(2, j).text_frame, f"CI {sg(lo, 4)} to {sg(hi, 4)}", size=14,
             color=WHITE, space_after=0, align=PP_ALIGN.CENTER)
    # on the dark slide, draw the cell edges in the background color (as the light
    # slides' white edges do) rather than the table style's white grid
    from lxml import etree
    from pptx.oxml.ns import qn
    for row in tbl.rows:
        for cell in row.cells:
            tcPr = cell._tc.get_or_add_tcPr()
            for i, tag in enumerate(("a:lnL", "a:lnR", "a:lnT", "a:lnB")):
                for old in tcPr.findall(qn(tag)):
                    tcPr.remove(old)
                ln = etree.Element(qn(tag), w=str(Pt(1.5)), cap="flat", cmpd="sng",
                                   algn="ctr")
                fill = etree.SubElement(ln, qn("a:solidFill"))
                etree.SubElement(fill, qn("a:srgbClr"), val=str(DEEP))
                tcPr.insert(i, ln)
    tf = takeaway(s, "Broader and less precise, but what users run", M, BODY_TOP + 4.25,
                  W - 2 * M, dark=True, h=0.5)
    r = tf.paragraphs[0].add_run()             # the lean, on the same line, in amber
    r.text = "  ·  legacy stays an option"
    r.font.size, r.font.bold, r.font.name = Pt(18), True, HEAD
    r.font.color.rgb = AMBER
    footer(s, "Fold choice: leave-one-fold-out population EC F1 on the shared-reference "
              "benchmark, 5 folds × genus and family holdout", dark=True)
    sel = D["incl_nsel"]
    ci = {r: f"{sg(lo, 4)} to {sg(hi, 4)}" for r, (_, lo, hi) in D["gapci"].items()}
    word = {"significant": "significant", "significant, narrowly": "significant, narrowly",
            "n.s.": "not significant"}
    pu = c["prfba_exclude"]["population"]["f1"]["value"]
    pl = c["prfba_exclude_legacy"]["population"]["f1"]["value"]
    # since the 2026-11 re-score the legacy reducer leads PICRUSt2 on this axis while the
    # union trails it: say so (computed, so the sentence follows the data)
    pop_cost = (f" On the re-scored data the union also costs population EC F1 on the as-shipped "
                f"axis: {rd(pu)} against legacy's {rd(pl)} ({sg(pu - pl)}), legacy being the "
                f"rule that {'leads' if gapv('prfba_exclude_legacy') > 0 else 'trails'} "
                f"PICRUSt2 there." if pl > pu else "")
    notes(s,
          f"Depth 100 makes the choice of selection rule matter. The shipped exact-tie union "
          f"keeps every reference tied at the best identity, so among the self-inclusion "
          f"amplicons whose source genome is in the 100-hit record it keeps the source in "
          f"{rd(100 * ku[0] / ku[1], 1)}% ({ku[0]:,} of {ku[1]:,}); the earlier ordered "
          f"(legacy) reducer keeps it in {rd(100 * kl[0] / kl[1], 1)}% and discards it in "
          f"{kl[1] - kl[0]:,}. The price shows when the source is present: the union grows to "
          f"{sel['union']:.2f} genomes per answer against {sel['legacy']:.2f}, and V4 "
          f"gene-capture precision falls to {rd(v4('U100'))} against {rd(v4('L100'))}. On the "
          f"as-shipped PICRUSt2 axis the population EC F1 gap is {gap('prfba_exclude')} under "
          f"the union (95% genome-clustered bootstrap CI {ci['union']}, "
          f"{word[sig('union')]}) and {gap('prfba_exclude_legacy')} under the legacy reducer "
          f"(CI {ci['legacy']}, {word[sig('legacy')]}). In the controlled shared-reference "
          f"benchmark, leave-one-fold-out selection picked legacy over the exact-tie union in "
          f"{wins} of {len(folds)} folds (genus and family holdouts), by {rd(min(marg))} to "
          f"{rd(max(marg))} F1, an order of magnitude below the pre-registered 0.02 smallest "
          f"effect of interest"
          + ("" if D["kg"]["headline"].get("valid", True) else
             "; the genus summary marks itself invalid because the C12 gapfill validity gate "
             "failed, which does not touch these EC fold scores")
          + f". On 2026-10-27 "
          f"the authors chose the union for the whole paper, because it is the rule users run, "
          f"it keeps the source when the source is there, and legacy's edge in the controlled "
          f"benchmark is far below the smallest effect of interest; its cost is the larger "
          f"self-inclusion union and lower short-amplicon precision.{pop_cost} Until 2026-10-27 "
          f"the manuscript "
          f"used each rule where it was like for like (legacy for tab:main, McNemar, MAG "
          f"against 16S and the cross-panel numbers). The legacy reducer stays an option users "
          f"can select, and the controlled benchmark keeps its pre-registered arm, which "
          f"leave-one-fold-out selection set to legacy, beside the exact-tie arm. "
          f"Sources: taxacc_region_summary.json and gene_capture_by_region.json in "
          f"region_validation_d100 and region_validation_d100_legacy; gene_capture_cells.csv "
          f"(n_selected); comparison_summary.json, and comparison_cells.csv.gz for the CIs "
          f"({GAP_CI_REPS:,} replicates resampling source genomes, seed {GAP_CI_SEED}; "
          f"result in presentations/gap_ci_d100.json); "
          f"shared_reference summary_genus.json and summary_family.json (nested_cv).")
    return s


def s17d_template_audit(prs, D):
    """Every v7.0 template direction against the ModelSEED database: curate, do not align."""
    import collections
    import csv
    s = blank(prs)
    ad = os.path.join(SR, "data", "template_direction_audit")
    with open(os.path.join(ad, "tierB_readings.tsv")) as fh:
        reads = collections.Counter(r["reading"] for r in csv.DictReader(fh, delimiter="\t"))
    n_opp = sum(reads.values())
    aligned = collections.defaultdict(set)
    with open(os.path.join(ad, "direction_audit.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["template"] != "Core-V6.json" and r["kind"] in ("template_opposite",
                                                                 "template_reversible"):
                aligned[r["template"]].add(r["reaction"].rsplit("_", 1)[0])
    n_al = sorted(len(v) for v in aligned.values())
    with open(os.path.join(ad, "validation_per_model.csv")) as fh:
        n_gen = len({r["model"].split("__")[0] for r in csv.DictReader(fh)})
    with open(os.path.join(ad, "alignment_growth_probe.json")) as fh:
        arch = {m["model"].split("__")[0] for m in json.load(fh) if "Archaea" in m["template"]}
    title(s, f"Only {reads['template error']} of {n_opp} direction conflicts are template "
             "errors",
          sub=f"{n_opp} reactions allowed only in the direction the database forbids")
    bars = [("Database error", "database error", TEAL),
            ("Near equilibrium", "reversible or near equilibrium", SEAFOAM),
            ("Template error", "template error", AMBER),
            ("Mis-specified", "mis-specified", MUTED),
            ("Unresolved", "not resolved", MUTED)]
    ch = hbar(s, M, BODY_TOP, 5.5, 4.95, [b[0] for b in bars], [reads[b[1]] for b in bars],
              colors=[b[2] for b in bars], fmt="0", gap=45)
    v = D["tdv"]
    cur = [v[k] for k in ("PR1v2+rev", "Bcur2+rev", "PENcur2+rev")]
    full, base = v["BC_full+rev"], v["base+rev"]
    mv = sorted(x["passing_changed_gt10pct"] for x in cur)
    cur_ratio = min(x["passing_growth_median_ratio"] for x in cur)
    lost = full["lost_growth_genomes"]
    who = ("one archaeon" if len(lost) == 1 and lost[0] in arch
           else f"{len(lost)} genome{'' if len(lost) == 1 else 's'}")
    table(s, 6.4, BODY_TOP + 0.45, W - M - 6.4, [
        [f"{full['n']} gapfilled models", "Curated PRs", "Database-aligned"],
        ["Leaking models", f"{base['leaking']} → {max(x['leaking'] for x in cur)}",
         f"{base['leaking']} → {full['leaking']}"],
        ["Cannot grow", f"{max(x['no_growth'] for x in cur)}", f"{full['no_growth']} ({who})"],
        ["Median growth ratio", f"{cur_ratio:.2f}",
         f"{full['passing_growth_median_ratio_still_growing']:.2f}"],
    ], col_w=[2.45, 1.75, 2.13], size=15, row_h=0.7, emph_col=1)
    takeaway(s, "Curated PRs submitted · issue #10 filed", 6.4, BODY_TOP + 3.75,
             W - M - 6.4, h=0.8)
    footer(s, f"{full['n']} gapfilled models of {n_gen} genomes, gapfiller reversals applied · "
              "growth relative to the original templates")
    notes(s,
          f"We compared every reaction direction in the v7.0 ModelSEED templates with the "
          f"ModelSEED database: {n_opp} reactions per genome-scale template are allowed only in "
          f"the direction the database forbids, and {n_al[0]:,}–{n_al[-1]:,} differ from it "
          f"once the reactions the templates leave reversible are counted. Read one by one "
          f"against known physiology, only {reads['template error']} of the {n_opp} are "
          f"template errors; for {reads['database error']} the database direction is the wrong "
          f"one, {reads['reversible or near equilibrium']} are reversible or near equilibrium, "
          f"{reads['mis-specified']} are mis-specified reactions to remove or block, and "
          f"{reads['not resolved']} are unresolved. The curated set is the five-reaction fix "
          f"that closes the C12 leaks ({', '.join(FIVE_RXN_FIX)}), the "
          f"{reads['template error']} template errors, and an optional reverse-penalty sign "
          f"clean-up, {len(FIVE_RXN_FIX) + reads['template error']} direction changes in all "
          f"against {n_al[0]:,}–{n_al[-1]:,} per template for the database-aligned set; on the {full['n']} gapfilled models of the {n_gen} affected genomes it "
          f"removes all {base['leaking']} leaks with no new one, every model grows, the median "
          f"growth ratio is {cur_ratio:.3f}, and {mv[0]}–{mv[-1]} of the "
          f"{full['n_passing_growing']} passing models move by more than 10% because the "
          f"gapfill MILP lands on another near-equal optimum. Applying the database directions "
          f"wholesale also closes every leak, but archaeon {lost[0]} then has no gapfill "
          f"solution, so all {full['no_growth']} of its models stop growing "
          f"({full['gated_now_ok_via_infeasible_gapfill']} of the {base['leaking']} leaking "
          f"models count as fixed only because gapfilling failed); the models that still grow "
          f"keep a median {full['passing_growth_median_ratio_still_growing']:.3f} of their "
          f"growth ({full['passing_growth_median_ratio']:.3f} counting the non-growers as "
          f"zero), and {full['passing_changed_gt10pct']} of {full['n_passing_growing']} move "
          f"by more than 10%. So the database directions must not be applied wholesale; the "
          f"{reads['database error']} database errors and "
          f"{reads['reversible or near equilibrium']} near-equilibrium entries go to "
          f"ModelSEEDDatabase as an issue instead. The branches are pushed to "
          f"freiburgermsu/ModelSEEDTemplates, and the pull requests and the audit issue "
          f"(ModelSEED/ModelSEEDTemplates#10) were filed on 2026-10-27 from the texts in "
          f"region_validation/shared_reference/ (SUBMIT_ModelSEEDTemplates.md). Sources: "
          f"data/template_direction_audit/tierB_readings.tsv, "
          f"direction_audit.tsv, validation_per_model.csv and validation_summary.json (entries "
          f"PR1v2+rev, Bcur2+rev, PENcur2+rev, BC_full+rev, base+rev).")
    return s


def s18b_accession_map(prs, D):
    s = blank(prs)
    am = D["accmap"]
    ov, mt, pcache = am["coverage"]["overall"], am["match_type"], am["chosen_in_pgfam_cache"]
    real = am["coverage"]["mag_selections"]["real_mags_gtdb_r226"]
    title(s, "The GTDB map already feeds the MAG pipeline",
          sub="A GTDB genome has no BV-BRC gene families until its accession is linked to BV-BRC's copy")
    n, hit = ov["n"], ov["resolved"]
    flow(s, M, BODY_TOP + 0.15, W - 2 * M, 1.4, [
        ("GTDB hit", "an assembly accession"),
        ("BV-BRC genome", f"by the map: {100 * hit / n:.1f}% linked"),
        ("Gene families", f"{pcache['nonempty']:,} cached; fetch rest"),
        ("Model", "from the gene content")], size=18)
    other = mt["wildcard_core"] + mt["metadata_gca"] + mt["taxid_length"]
    rows = [["Linked by", "Representatives", "Share"]]
    for lab, k in (("Exact accession", mt["exact"]), ("GCF ↔ GCA swap", mt["prefix_swap"]),
                   ("BioSample, other", mt["biosample"] + other), ("Unmapped", n - hit)):
        rows.append([lab, f"{k:,}", f"{100 * k / n:.1f}%"])
    fb = (W - 2 * M - 3 * 0.42) / 4               # the flow's box width: align to its grid
    table(s, M, BODY_TOP + 2.0, 2 * fb + 0.42, rows, col_w=[2.5, 1.9, 2 * fb + 0.42 - 4.4],
          size=14, row_h=0.5, emph_col=1)
    x2 = M + 2 * (fb + 0.42)
    w2 = W - M - x2
    stat(s, x2, BODY_TOP + 2.0, w2, f"{real['mags_anchor_mapped']} / {real['n_with_selection']}",
         "GTDB picks of the collaborators' real MAGs are linked", h=1.4)
    mg = D["upd"]["rebin"]["clearinghouse"]["mags"]
    takeaway(s, f"Representatives only: {mg['annotated']} of {mg['abstained']} salterns MAGs "
                "without a reference have one it misses", x2,
             BODY_TOP + 3.62, w2, color=AMBER_TXT, h=0.9)
    footer(s, f"GTDB r226: {n:,} species representatives  ·  map built "
              f"{am['built_at'][:10]} (reference_maps/gtdb_r226_acc_to_bvbrc.tsv.gz)")
    lo, hi = ov["wilson95"]
    notes(s, (
        f"The MAG arm's skani search runs against the GTDB r226 sketch of {n:,} species "
        "representatives as readily as against BV-BRC genomes, but a GTDB hit carries a "
        "GCA/GCF assembly accession, whereas PGFam "
        "gene content — and with it the probabilistic genome and the model — needs a "
        "BV-BRC genome ID. The MAG pipeline translates every GTDB hit through this map in its "
        "first step (mag_pipeline/refs.py, translate_hits), and all 903 MAGs it built in the first "
        "pass got their genome that way. The map covers only the species representatives of GTDB "
        "r226, and a lookup by accession misses many other genomes, because BV-BRC files many "
        "assemblies without an accession. Matched also by BioSample and genome length, "
        f"{mg['annotated']} of the {mg['abstained']} salterns MAGs on which the selector abstains have an "
        "independent qualifying relative that BV-BRC has annotated "
        f"({mg['annotated_kept']} of them pass quality control, {mg['annotated_hq']} are high quality; "
        "corrected 2026-12-23). The map has not been extended. The validation benchmark does not use the map yet: there, "
        "a MAG searched against GTDB is classified and "
        "assessed for novelty but not given a predicted metabolism. "
        f"The map built on {am['built_at'][:10]} links {hit:,} of the {n:,} representatives "
        f"({100 * hit / n:.2f}%, Wilson 95% interval {lo:.2f}–{hi:.2f}%) to a BV-BRC "
        f"genome: {mt['exact']:,} by exact accession, {mt['prefix_swap']:,} by swapping the "
        f"GCF/GCA prefix of the same assembly, {mt['biosample']:,} through the BioSample and "
        f"{other:,} through looser routes; the {n - hit} left unmapped are "
        f"{ov['length_rejected']} rejected on genome length, {ov['biosample_rejected']} on "
        f"BioSample and {ov['deprecated_only']} with only deprecated records. "
        f"Of the {real['n_mags']} real MAGs, all {real['n_with_selection']} that have a GTDB "
        "selection already have their anchor reference mapped. "
        f"Adding it to the benchmark still needs a PGFam fetch: only {pcache['nonempty']:,} of the mapped "
        f"genomes have non-empty cached PGFams ({pcache['empty']} are cached empty and "
        f"{pcache['absent']:,} are not cached). "
        "It would also change the benchmark's reported GTDB selections (numeric BV-BRC IDs "
        "escape the selector's MAG check, and an unmapped anchor changes the taxonomic call), "
        "so that step, and any revision of the manuscript's GTDB results, is the "
        "authors' decision rather than a silent fix; it is deferred."))
    return s


# ------------------------------------------------ new since the deck of 2026-11-01
def arrow_value(card):
    """A stat value 'a → b' with the arrow in the body font, which every renderer carries
    (as s20_mag_build does); give such a card an explicit vsize, since main() resizes only
    the first run of an auto-sized value."""
    p = card.text_frame.paragraphs[0]
    r0 = p.runs[0]
    a, b = r0.text.split(" → ")
    r0.text = a
    for t, fn in (("  →  ", BODY), (b, HEAD)):
        r = p.add_run()
        r.text = t
        r.font.size, r.font.bold, r.font.name = r0.font.size, True, fn
        r.font.color.rgb = r0.font.color.rgb


def s09b_tau995(prs, D):
    """Self-exclusion at 0.995 beside 0.987: genus by region, abstention, gene capture."""
    T = D["taxd"]["U100"]["regions"]
    regs = list(REG_LABEL)
    m7, m5 = "exclude_0.987", "exclude_0.995"
    if any(m5 not in T[r]["anchor"] for r in regs):
        raise SystemExit("s09b_tau995: taxacc_region_summary.json has no exclude_0.995 mode")

    def rank(m, rk, key="correct"):
        return [T[r]["anchor"][m]["all"]["all"]["per_rank"][rk][key] for r in regs]

    g7, g5, f7, f5 = rank(m7, "Genus"), rank(m5, "Genus"), rank(m7, "Family"), rank(m5, "Family")
    gp7, gp5 = rank(m7, "Genus", "correct_population"), rank(m5, "Genus", "correct_population")
    ab = {m: [sum(T[r]["abstention"][m]["all"]["all"][k] for r in regs)
              for k in ("n_abstained", "n")] for m in (m7, m5)}
    GC = D["gctau"]["_meta"]
    pop = {m: GC["headline_macro_recall_pct_population"][m] for m in (m7, m5)}
    res = {m: GC["headline_macro_recall_pct_resolved"][m] for m in (m7, m5)}
    dpop = [pop[m5][r] - pop[m7][r] for r in regs]
    dres = [res[m5][r] - res[m7][r] for r in regs]
    dg = [100 * (b - a) for a, b in zip(g7, g5)]
    dgp = [100 * (b - a) for a, b in zip(gp7, gp5)]
    df = [b - a for a, b in zip(f7, f5)]
    v1 = [i for i, r in enumerate(regs) if r == "FullLength16S" or r.startswith("V1")]
    v3 = [i for i in range(len(regs)) if i not in v1]
    oc = GC["outcome_counts_total"]
    for ok, claim in (
            (ab[m5][0] < ab[m7][0] and ab[m5][1] == ab[m7][1], "abstention falls"),
            (all(x > 0 for x in dg), "conditional genus accuracy rises in every region"),
            (all(x > 0 for x in dpop), "population gene capture rises in every region"),
            (min(dg[i] for i in v3) > max(dg[i] for i in v1), "regions from V3 on gain most"),
            (max(abs(x) for x in df) < 0.03, "conditional family accuracy moves < 0.03")):
        if not ok:
            raise SystemExit("s09b_tau995: no longer true: " + claim)
    pc = {m: 100 * ab[m][0] / ab[m][1] for m in (m7, m5)}
    a100 = D["absd"]["d100"][1]       # the gene-content selection's abstentions at 0.987
    s = blank(prs)
    title(s, "At 0.995, fewer abstain and more genera are right",
          sub="Self-exclusion removing hits ≥ 0.995 instead of ≥ 0.987")
    ch = vbar(s, M, BODY_TOP + 0.05, 7.85, 5.0, [REG_LABEL[r] for r in regs],
              [("Remove hits ≥ 0.987", g7), ("Remove hits ≥ 0.995", g5)],
              colors=[MUTED, TEAL], fmt="0.00", vmin=0, vmax=1.0, gap=55, label_size=11,
              cat_size=11)
    chart_title(ch, "Genus accuracy when answered, source removed")
    x0, w0 = 8.85, W - M - 8.85
    c = stat(s, x0, BODY_TOP + 0.35, w0, f"{rd(pc[m7], 1)}% → {rd(pc[m5], 1)}%",
             "of all amplicons get no call", vsize=28, h=1.5)
    arrow_value(c)
    stat(s, x0, BODY_TOP + 2.2, w0, f"+{rd(min(dpop), 1)}–{rd(max(dpop), 1)}",
         "points of population gene capture, every region", vsize=28, h=1.5)
    takeaway(s, f"From V3 on, genus gains {rd(min(dg[i] for i in v3), 0)}–"
                f"{rd(max(dg[i] for i in v3), 0)} pts; family ≤ {rd(100 * max(abs(x) for x in df), 1)}",
             x0, BODY_TOP + 4.05, w0, h=0.9)
    footer(s, f"Original panel · exact-tie union · {D['sr_k2']}-hit records · source, its taxon "
              "and every hit ≥ τ removed, then re-selected")
    rng = lambda v, d=2: f"{rd(min(v), d)}–{rd(max(v), d)}"                            # noqa: E731
    iv4 = regs.index("V4")
    ifl = regs.index("FullLength16S")
    notes(s, (
        "Self-exclusion simulates a novel organism by removing the source genome, its taxon and "
        "every hit at or above an identity threshold before re-selecting. The deck's headline "
        "uses 0.987, the full-length species boundary (Yarza 2014), so the excluded organism "
        "keeps no species-level relative; on a short amplicon that removes more, because at "
        "0.987 the 292-bp V4 amplicon allows at most three differences, and the identity that "
        "best matches species is about 99% for full-length 16S and about 100% for V4 (Edgar "
        "2018). Re-run at 0.995, which keeps relatives in the 0.987–0.995 band, abstention "
        f"falls from {ab[m7][0]:,} to {ab[m5][0]:,} of {ab[m7][1]:,} amplicons "
        f"({rd(pc[m7], 1)}% to {rd(pc[m5], 1)}%, taxonomic scoring, over every amplicon; the "
        "abstention share on the deck's genus-call slides counts only the amplicons whose "
        "source has a named genus, a smaller denominator). Conditional genus "
        f"accuracy rises by {rd(min(dg), 0)}–{rd(max(dg), 0)} points (to {rng(g5)}; V4 from "
        f"{rd(g7[iv4])} to {rd(g5[iv4])}), most in the regions that start at V3 or later "
        f"({rd(min(dg[i] for i in v3), 1)}–{rd(max(dg[i] for i in v3), 1)} points, against "
        f"{rd(min(dg[i] for i in v1), 1)}–{rd(max(dg[i] for i in v1), 1)} for full-length and "
        f"the V1-anchored regions); whole-population genus accuracy rises by "
        f"{rd(min(dgp), 0)}–{rd(max(dgp), 0)} points (to {rng(gp5)}), while conditional "
        f"family accuracy moves by at most {rd(max(abs(x) for x in df))} ({rng(f5)}). Gene "
        f"capture moves the same way: the gene-capture pass keeps no genome for "
        f"{oc[m7]['abstained']:,} scoreable amplicons at 0.987 and {oc[m5]['abstained']:,} at "
        "0.995. These are three counts of one exclusion at 0.987: the taxonomic scoring "
        f"leaves {ab[m7][0]:,} of {ab[m7][1]:,} amplicons without a call; the gene-content "
        f"selection that the depth and gene-capture analyses use abstains on {a100:,}, a "
        f"{ab[m7][0] - a100}-amplicon "
        "difference between the two selection passes that is not yet explained, as the "
        "manuscript says; and the gene-capture comparison here counts "
        f"{oc[m7]['abstained']:,} because it leaves out the {oc[m7]['truth_empty']:,} amplicons "
        "whose truth genome has no gene families. So whole-population capture (macro recall, abstentions scored zero) "
        f"rises by {rd(min(dpop), 1)}–{rd(max(dpop), 1)} points in every region (full-length "
        f"{rd(pop[m7]['FullLength16S'], 1)}% to {rd(pop[m5]['FullLength16S'], 1)}%, V4 "
        f"{rd(pop[m7]['V4'], 1)}% to {rd(pop[m5]['V4'], 1)}%) and capture over resolved "
        f"amplicons by {rd(min(dres), 1)}–{rd(max(dres), 1)} points. The 0.987 numbers on the "
        "other slides stay the headline: the two thresholds bracket two real-world cases rather "
        "than one being correct (next slide). Full-length conditional genus at 0.995 is "
        f"{rd(g5[ifl])}. Sources: region_validation_d100/data/taxacc_region_summary.json (modes "
        "exclude_0.987 and exclude_0.995) and gene_capture_tau_compare.json; prFBA_paper "
        "tab:tau."))
    return s


def s09c_bracket(prs, D):
    """Where real ASVs' best hits fall against the two exclusion thresholds."""
    br = D["bracket"]
    order = (("emilykin", "EmilyKin"), ("codif", "Codiffusion bioreactor"))
    shares = {}
    for k, _ in order:
        n, lo, mid, hi = br[k][:4]
        if lo + mid + hi != n:
            raise SystemExit(f"s09c_bracket: {k} bins do not sum to its ASVs")
        shares[k] = [lo / n, mid / n, hi / n]
    s = blank(prs)
    title(s, "The two thresholds bracket real ASVs",
          sub="Top-hit identity of every real ASV in two depth-100 deployments")
    cd = CategoryChartData()
    cd.categories = [f"{lab} · {br[k][0]:,} ASVs" for k, lab in order][::-1]
    names = ("Top hit < 0.987: the 0.987 case", "Top hit 0.987–0.995: the 0.995 case",
             "Top hit ≥ 0.995: near self-inclusion")
    for i, name in enumerate(names):
        cd.add_series(name, [shares[k][i] for k, _ in order][::-1], number_format="0%")
    gf = s.shapes.add_chart(XL_CHART_TYPE.BAR_STACKED_100, Inches(M), Inches(BODY_TOP + 0.15),
                            Inches(W - 2 * M), Inches(3.75), cd)
    ch = gf.chart
    style_chart(ch, legend=True, size=14)
    ch.legend.font.size = Pt(14)
    ch.plots[0].gap_width = 45
    ch.plots[0].overlap = 100
    va, ca = ch.value_axis, ch.category_axis
    va.visible = False
    va.has_major_gridlines = False
    ca.tick_labels.font.size = Pt(15)
    ca.tick_labels.font.color.rgb = INK
    ca.format.line.fill.background()
    for sr, fill, txt in zip(ch.series, (AMBER, SEAFOAM, TEAL), (INK, INK, WHITE)):
        series_color(sr, fill)
        sr.has_data_labels = True
        dl = sr.data_labels
        dl.show_value = True
        dl.number_format, dl.number_format_is_linked = "0%", False
        dl.position = XL_LABEL_POSITION.CENTER
        dl.font.size, dl.font.bold, dl.font.name = Pt(20), True, BODY
        dl.font.color.rgb = txt
    tf = takeaway(s, "Neither threshold is the right one; each matches part of real data", M,
                  BODY_TOP + 4.2, W - 2 * M, h=0.5)
    tf.paragraphs[0].alignment = PP_ALIGN.CENTER
    footer(s, "Species ≈ 99% identity for full-length 16S, ≈ 100% for V4 (Edgar 2018) · "
              "top hit: the highest-scoring of each ASV's 100 hits")
    pct = {k: [rd(100 * x, 0) for x in shares[k]] for k, _ in order}
    anyp = {k: [rd(100 * x / BRACKET_ANYHIT[k][0], 0) for x in BRACKET_ANYHIT[k][1:]]
            for k, _ in order}
    if any(BRACKET_ANYHIT[k][0] != br[k][0] for k, _ in order):
        raise SystemExit("s09c_bracket: BRACKET_ANYHIT counts a different set of ASVs")
    srcs = "; ".join(f"{k}: " + (br[k][4] if not os.path.isabs(br[k][4]) else
                                 os.path.relpath(br[k][4], os.path.dirname(REPO)))
                     for k, _ in order)
    notes(s, (
        "Where do real amplicons sit relative to the two exclusion thresholds? For each real ASV "
        "of the two depth-100 deployment runs, the identity of its top hit, the hit ranked "
        "first by alignment score in its 100-hit record against the full BV-BRC reference. In "
        f"the {br['emilykin'][0]:,}-ASV EmilyKin run (the deployment run of the manuscript's "
        f"sec:recon; the weighting census in this deck), the top hit of {pct['emilykin'][0]}% "
        "of the ASVs lies below 0.987, the case the 0.987 exclusion simulates; for a further "
        f"{pct['emilykin'][1]}% it lies in the 0.987–0.995 band, nearer the 0.995 case; and for "
        f"{pct['emilykin'][2]}% it is at 0.995 or above, nearest self-inclusion. The "
        f"{br['codif'][0]:,} V4–V5 ASVs of the codiffusion bioreactor give "
        f"{pct['codif'][0]}%, {pct['codif'][1]}% and {pct['codif'][2]}%. Self-exclusion "
        "removes every hit at or above the threshold, not only the top one; binned instead by "
        "the highest identity of any hit in the record, EmilyKin gives "
        f"{'/'.join(anyp['emilykin'])}% and codiffusion {'/'.join(anyp['codif'])}% "
        "(BRACKET_ANYHIT in make_deck.py, recounted from each run's "
        "asv_top20_alignment_hits.json), and the manuscript uses the top-hit convention shown. "
        "So the two "
        "thresholds bracket two real-world cases rather than one being correct, and the "
        "self-inclusion score is the realistic case for about a third of real ASVs. Why 0.995 "
        "at all: 0.987 is the full-length species boundary (Yarza 2014), but the identity that "
        "best matches species is about 99% for full-length 16S and about 100% for V4 (Edgar "
        "2018), so on short amplicons 0.987 removes relatives that are not the same species. "
        "Caveat: top-hit identity is a property of the query and the database, not proof of "
        "novelty; a hit at 0.995 can still be another species. Sources: column best_identity of "
        f"asv_alignment_summary.csv in each deployment's bvbrc_alignment_hits_d100, beside this "
        f"repository ({srcs}); "
        "prFBA_paper sec:validation, 'A less strict exclusion'."))
    return s


def s06f_estimators(prs, D):
    """Stage E: estimators of p(function) that beat k/n, one table."""
    P = D["pfe"]
    A, N1, MU, dec = P["all"], P["n1"], P["multi"], P["decision"]
    fams = ("E0", "E1", "E2", "E3")

    def est(blk, e, k):
        v = blk[e][k]
        return v["est"] if isinstance(v, dict) else v

    col = lambda k: [est(A, e, k) for e in fams]                                       # noqa: E731
    ub, nb, au, sl = (col("universe_brier"), col("union_brier"), col("union_auroc"),
                      col("union_slope_wls"))
    n_univ = int(round(est(A, "E4(E3)", "support_mean")))
    # E1's nested composite mixes configurations across the outer folds; E3's does not
    from collections import Counter
    fold_cfg = lambda e: Counter("K = {}, τ = {}".format(*[x.split("=")[1] for x in   # noqa: E731
                                                          v["variant"].split("|")[1:3]])
                                 for v in P["selected"][e]["per_fold"].values())
    e1c, e3c = fold_cfg("E1"), fold_cfg("E3")
    if sorted(e1c.values()) != [2, 3] or list(e3c) != ["K = 100, τ = 0.02"]:
        raise SystemExit(f"s06f_estimators: fold configurations changed: {e1c} {e3c}")
    e1k = [k for k, _ in e1c.most_common()]
    for ok, claim in (
            (all(dec[e]["beats_k_over_n"] for e in fams[1:]), "every estimator beats k/n"),
            (dec["E3"]["d_union_brier"]["hi"] < 0 and dec["E3"]["d_universe_brier"]["hi"] < 0,
             "E3's Brier contrasts against k/n lie below 0"),
            (min(ub) == ub[3] and min(nb) == nb[3] and max(au) == au[3] and max(sl) == sl[3],
             "E3 is best on all four rows"),
            (abs(est(N1, "E0", "union_auroc") - 0.5) < 1e-6, "k/n's AUROC is 0.5 at n = 1")):
        if not ok:
            raise SystemExit("s06f_estimators: no longer true: " + claim)
    s = blank(prs)
    title(s, "A better p: more hits plus a family prior",
          sub="Four estimates of p(function), scored against the truth genome")
    table(s, M, BODY_TOP + 0.1, W - 2 * M, [
        [f"{A['n_cells']:,} benchmark cells", "k / n (pre-E3)", "More hits (E1)",
         "Family prior (E2)", "Hits + prior (E3)"],
        [f"Brier, all {n_univ:,} ECs (lower better)"] + [rd(x, 4) for x in ub],
        ["Brier, the union's ECs"] + [rd(x, 3) for x in nb],
        ["AUROC, the union's ECs"] + [rd(x, 3) for x in au],
        ["Calibration slope, all cells (1 = ideal)"] + [rd(x, 2) for x in sl],
    ], col_w=[4.45, 1.92, 1.92, 1.92, 1.92], size=17, row_h=0.72, emph_col=4)
    tf = takeaway(s, f"One genome selected: k/n gives every EC p = 1; E3 ranks them "
                     f"(AUROC {rd(est(N1, 'E3', 'union_auroc'), 3)})", M, BODY_TOP + 4.0,
                  W - 2 * M, h=0.5)
    tf.paragraphs[0].alignment = PP_ALIGN.CENTER
    footer(s, "Controlled genus-blocked benchmark · nested five-fold CV · declared post hoc · "
              "E3: 100 hits, τ = 0.02, family prior α = 2")
    e40 = est(A, "E4(E0)", "union_brier")
    wu, w2 = PFE_WITHIN_UNION_F1["all"], PFE_WITHIN_UNION_F1["n2+"]
    d3 = A["E3"]["d_macro_F1_vs_union"]          # E3 thresholded at q >= 0.5, against the union
    notes(s, (
        "Stage E asked whether p can be better than k/n, the share of the selected genomes that "
        "carry a function. E1 is identity-weighted prevalence over the first K survivors of the "
        "100-hit list (more of the hit list than the exact-tie set); E2 is k/n shrunk toward the "
        "anchor's family prior; E3 is the hit list shrunk toward the family prior (K = 100, "
        "τ = 0.02, α = 2, chosen in all five outer folds). Scored by nested cross-validation on "
        f"the controlled genus-blocked benchmark ({A['n_cells']:,} cells, "
        f"{A['clusters']['src']:,} source genomes, {A['clusters']['group']:,} holdout groups; "
        "intervals are cluster bootstraps over holdout groups). Every alternative beats k/n: "
        f"universe Brier {rd(ub[0], 4)} for k/n against {rd(ub[1], 4)}, {rd(ub[2], 4)} and "
        f"{rd(ub[3], 4)}; union-support Brier {rd(nb[0], 3)} against {rd(nb[1], 3)}, "
        f"{rd(nb[2], 3)} and {rd(nb[3], 3)}; union AUROC {rd(au[0], 3)} against {rd(au[1], 3)}, "
        f"{rd(au[2], 3)} and {rd(au[3], 3)}; calibration slope {rd(sl[0], 2)} against "
        f"{rd(sl[1], 2)}, {rd(sl[2], 2)} and {rd(sl[3], 2)}, over all cells, one-genome cells "
        "included; the calibration slide's "
        f"{rd(est(MU, 'E0', 'union_slope_wls'), 2)} for k/n is the n ≥ 2 cells only "
        f"({MU['n_cells']:,}), where E3 reaches {rd(est(MU, 'E3', 'union_slope_wls'), 2)}. "
        f"E1's nested composite used {e1k[0]} in three outer folds and {e1k[1]} in the other "
        "two (the carried-forward configuration is the first); E3 used K = 100, τ = 0.02 in all "
        "five. Caveats. About half of the union "
        "gain is recalibration that k/n can have without new information: the out-of-fold "
        f"isotonic map of k/n alone reaches union Brier {rd(e40, 4)}. Where PrGR usually lands, "
        f"one selected genome ({N1['n_cells']:,} of {A['n_cells']:,} cells), k/n gives every EC "
        f"p = 1 and cannot rank (AUROC {rd(est(N1, 'E0', 'union_auroc'), 1)}); E3 ranks them at "
        f"{rd(est(N1, 'E3', 'union_auroc'), 3)}. Thresholding E3 at q ≥ 0.5 raises macro F1 "
        f"against the union by {sg(d3['est'], 3)}, but about three quarters of that is support "
        f"expansion to ECs outside the union; within the union's ECs the gain is "
        f"{sg(wu[0], 4)} [{rd(wu[1], 4)}, {rd(wu[2], 4)}], below the 0.02 SESOI, and "
        f"{sg(w2[0], 4)} [{rd(w2[1], 4)}, {rd(w2[2], 4)}] at n ≥ 2. The study is post hoc, "
        "declared after the calibration study's top-k analysis had been seen. Transfer is the "
        "main open question: the benchmark reference is about 7,000 species-dereplicated "
        "genomes per fold, production searches about 315,000, where the first 100 hits of a "
        "well-sequenced species can all be that species. E3 is the released probability "
        "for selections of two or more genomes (from 2026-12-17 to 12-30 for single genomes too). Sources: region_validation/"
        "shared_reference/PFUNC_ESTIMATORS_RESULTS.md and data/pfunc_estimators/scores.json "
        "(composites d100, decision_d100_all), independently re-derived in "
        "verification/VERIFICATION.md."))
    return s


def n1_sentence(D):
    """The dedicated n = 1 flux test, for the notes of slides that quote Stage O's stratum."""
    e = D["upd"]["votemag"]["e3n1"]
    a, b = (e[f"vote|{k}|internal"] for k in ("s16_fl_excl", "s16_v4_excl"))
    f = lambda v: (f"{sg(v['mean_diff'])} [{sg(v['mean_ci95'][0])}, {sg(v['mean_ci95'][1])}], "  # noqa: E731
                   f"n = {v['n']}")
    return ("A dedicated test on the GEM harness (2026-12-17, after the decision to ship E3 at "
            f"every n) found slightly lower flux agreement with the truth at n = 1: full-length "
            f"16S {f(a)}, significant; V4 {f(b)}, inconclusive. Single genomes are "
            "back at p = 1 by default since 2026-12-30. See the slide on the vote for "
            "MAGs and E3 at n = 1. ")


def s06g_objective(prs, D):
    """Stage O: the tuned objective's flux effect on held-out amplicons, decomposed."""
    O = D["otune"]
    C, dec, ex = O["confirm"], D["otune_dec"], D["otune_extra"]
    ss = C["contrasts"]["selected-shipped"]["metrics"]["taf_face_mid"]
    A, n1 = ss["pooled"]["A"], ss["per_stratum"]["n1"]
    e3, x1 = dec["est@X100-shipped"]["taf_face_mid"]["A"], dec["kn X1-X100"]["taf_face_mid"]["A"]
    xe = dec["est X1-X100"]["taf_face_mid"]["A"]          # exchange weight 1 given E3's p
    sesoi = O["meta"]["sesoi"]
    # the weighted-objective test's share of the oracle's headroom (s06d), over all its
    # multi-genome amplicons, which the confirm half's shipped share is a subset of
    wc = D["wobj"]["contrasts"]
    wo_head = (wc["real-two_tier"]["taf_face_mid"]["multi"]["mean_delta_weighted"]
               / wc["oracle-two_tier"]["taf_face_mid"]["multi"]["mean_delta_weighted"])
    wo_n = wc["real-two_tier"]["taf_face_mid"]["multi"]["n"]
    deg = C["degeneracy"]["selected-shipped"]["faces.opt.n_var_1e-3"]["pooled"]["A"]
    shf = C["degeneracy"]["selected-shuffled"]["faces.opt.n_var_1e-3"]["pooled"]["A"]
    hd = C["headroom_confirm"]["A"]
    for ok, claim in (
            (C["selected"] == "est/lin/G0/X1", "the selected objective is est/lin/G0/X1"),
            (C["labels"]["selected-shipped|A"].startswith("lowers truth-absent flux by >= SESOI"),
             "selected - shipped meets the SESOI at n >= 2"),
            (abs(ex["selected-shipped"] - A["mean"]) < 1e-9, "per-amplicon rows reproduce it"),
            (abs(e3["mean"] + xe["mean"] - A["mean"]) < 0.0005, "E3 alone + X1 given E3 = both"),
            (n1["ci"][0] < 0 < n1["ci"][1], "the n = 1 interval spans 0"),
            (ex["log-lin"] > 0, "the log cost is worse than linear"),
            (max(abs(ex["Gmeas-G0"]), abs(ex["G0.2-G0"])) < 1e-3, "the gapfill price is inert"),
            (shf["comparator_mean"] < deg["arm_mean"], "shuffled p leaves fewer free reactions")):
        if not ok:
            raise SystemExit("s06g_objective: no longer true: " + claim)
    s = blank(prs)
    title(s, "A tuned objective cuts flux the organism lacks",
          sub="E3's p, exchange weight 1: tuned on half the amplicons, tested on the rest")
    cw = 7.6
    objective_bars(s, M, BODY_TOP + 0.05, cw, 4.1, e3, xe, A, n1, sesoi)
    rx = M + cw + 0.4
    rw = W - M - rx
    stat(s, rx, BODY_TOP + 0.35, rw, f"{rd(100 * hd['selected_own_cell'], 0)}%",
         "of an oracle weighting's headroom", h=1.5)
    stat(s, rx, BODY_TOP + 2.15, rw, f"{sg(100 * deg['mean'] / deg['comparator_mean'], 0)}%",
         "free reactions; shuffled p cuts more, so not p's information", color=AMBER_TXT,
         h=1.5)
    tf = takeaway(s, "It counts with two or more genomes, not with one; E3 now prices both", M,
                  5.75, W - 2 * M)
    tf.paragraphs[0].alignment = PP_ALIGN.CENTER
    footer(s, f"Declared post hoc · confirm half, {C['n_rows']} amplicons held out from selection "
              "· middle of the range of optimal solutions · two or more genomes unless marked")
    pts = lambda v: sg(100 * v, 2)                                                       # noqa: E731
    ci = lambda d: f"[{pts(d['ci'][0])}, {pts(d['ci'][1])}]"                            # noqa: E731
    tun = O["tune"]["contrast_vs_shipped_tune"]["taf_face_mid"]["A"]
    notes(s, (
        "Stage O tuned the prFBA objective on the weighted-objective test's 360 amplicons, split "
        f"by holdout group into a tune half ({O['tune']['n_rows']}) and a confirm half "
        f"({C['n_rows']}). Thirty-six configurations crossed the probability source (k/n, shipped then, "
        "or Stage E's E3), the cost shape (linear or normalized log), the p given to gapfilled "
        "reactions (0, the measured 0.084, or 0.2) and the exchange weight (100, 10 or 1). The "
        "tune half selected E3's p, the shipped linear cost, gapfilled reactions at p = 0 and "
        "exchange weight 1. On the held-out confirm half, pooling the n ≥ 2 strata, it lowers "
        "the truth-absent flux at the face midpoint by "
        f"{pts(A['mean'])} points of the two-tier gene-backed flux {ci(A)} against the then-shipped "
        f"objective, past the declared SESOI of {100 * sesoi:.0f} point (tune half "
        f"{pts(tun['mean'])}). Exploratory decomposition (chart): E3's p alone, at the shipped "
        f"exchange weight, gives {pts(e3['mean'])} {ci(e3)}; lowering the exchange weight to 1, "
        f"given E3's p, adds {pts(xe['mean'])} {ci(xe)}, so the two parts add up to the whole, "
        "as in the manuscript; on k/n, exchange weight 1 alone gives "
        f"{pts(x1['mean'])} {ci(x1)}. A normalized log cost is slightly worse "
        f"({pts(ex['log-lin'])} points [{sg(100 * OTUNE_LOG_CI[0], 2)}, "
        f"{sg(100 * OTUNE_LOG_CI[1], 2)}]); pricing gapfilled reactions at 0.084 or 0.2 changes "
        f"nothing ({pts(ex['Gmeas-G0'])}), because the model needs them to grow, so their price "
        f"cannot steer. The tuned objective captures {rd(100 * hd['selected_own_cell'], 0)}% of "
        f"the oracle weighting's headroom on the confirm half, the shipped one "
        f"{rd(100 * hd['shipped'], 0)}% there ({rd(100 * wo_head, 0)}% over all {wo_n} "
        "multi-genome amplicons of the weighted-objective test, the earlier slide). It "
        f"leaves {rd(deg['arm_mean'], 1)} gene-backed reactions free on the optimal face against "
        f"{rd(deg['comparator_mean'], 1)} shipped "
        f"({sg(100 * deg['mean'] / deg['comparator_mean'], 0)}%), but shuffled costs leave "
        f"{rd(shf['comparator_mean'], 1)}: any gradation breaks ties, so the degeneracy drop is "
        "not evidence of the probabilities' information. Not established for single-genome "
        f"selections, where PrGR usually lands: {pts(n1['mean'])} {ci(n1)} on the confirm "
        f"half's {n1['n']} rows. "
        + n1_sentence(D) + "Caveats: the confirm half was held out from selection, not "
        "from the design (its amplicons were in the weighted-objective test, whose "
        "exchange-weight-1 arm had been seen); one holdout group holds about half of the "
        "confirm rows; uptake composition under exchange weight 1 was not recorded, and the "
        "lower exchange weight has not been tested on measured exchange data (it ships as the "
        "recommended call; ModelSEEDpy's own default stays at 100); "
        "truth is an annotation-level proxy; the benchmark reference is about 7,000 genomes "
        "against about 315,000 in production. Sources: region_validation/shared_reference/"
        "OBJECTIVE_TUNING_RESULTS.md; data/objective_tuning/summary.json, verification/out_c8.json "
        "(decomposition) and per_amplicon.jsonl.gz (log cost, gapfill price); independently "
        "re-derived in verification/VERIFICATION.md. The tuned objective runs through "
        "MSProbability.prFBA, whose released single-model path failed on every call at c2e31a0; "
        f"the fix is merged in the fork (pull request #{MSPROB_PR}, 2026-11-17), and upstream "
        "cshenry pull request #48, which would have carried the earlier version, was closed "
        "unmerged."))
    return s


def s06e_msprob(prs, D):
    """The released MSProbability.prFBA's failure points and the fix branch."""
    pr = open(os.path.join(SR, "PR_ModelSEEDpy_prfba_single_model.md")).read()
    wr = open(os.path.join(SR, "WEIGHTED_OBJECTIVE_RESULTS.md")).read()
    rc = D["wobj"]["checks"]["released_check"]
    for ok, claim in (
            (f"**{MSPROB_TESTS['released_failed']} failed**" in pr
             and f"**{MSPROB_TESTS['branch_passed']} passed**" in pr, "the PR's test counts"),
            ("fix-prfba-single-model" in pr and "09856f5" in pr, "the branch and its commits"),
            ("Community path, kinetics" in pr and "not fixed here" in pr,
             "community kinetics still not applied"),
            ("## 11. The released single-model path of `MSProbability.prFBA` is broken" in wr,
             "WEIGHTED_OBJECTIVE_RESULTS.md section 11"),
            (rc["pass"] == rc["n"], "the test's copy matches the released source")):
        if not ok:
            raise SystemExit("s06e_msprob: no longer true: " + claim)
    s = blank(prs)
    title(s, "MSProbability.prFBA at c2e31a0 fails on every call",
          sub="The ModelSEEDpy fork's pinned base · fixed on branch fix-prfba-single-model")
    rows = [["Failure point on c2e31a0", "On the branch"]] + [[a, b] for a, b, _ in
                                                                  MSPROB_FAILURES]
    tbl = table(s, M, BODY_TOP + 0.1, W - 2 * M, rows, col_w=[8.4, W - 2 * M - 8.4], size=17,
                row_h=0.6, emph_col=1)
    for i, (_, _, still_open) in enumerate(MSPROB_FAILURES, 1):
        if still_open:
            for r in tbl.cell(i, 1).text_frame.paragraphs[0].runs:
                r.font.color.rgb = AMBER_TXT
    takeaway(s, f"Pull request #{MSPROB_PR} merged (2026-11-17)", M, BODY_TOP + 0.1 + 0.6 * len(rows)
             + 0.35, W - 2 * M, h=0.5)
    footer(s, f"New tests: all {MSPROB_TESTS['released_failed']} then written fail on c2e31a0; "
              f"{MSPROB_TESTS['branch_passed']} of {MSPROB_TESTS['branch_passed']} pass on the "
              "branch (b6857a0, 09856f5)")
    notes(s, (
        "The weighted-objective test could not call MSProbability.prFBA as released in "
        "ModelSEEDpy c2e31a0 (msprobability.py l.155-201), the pinned base of the "
        "freiburgermsu fork's atp-safe-and-drain-fixes branch, not a ModelSEEDpy release; "
        "upstream cshenry/main lacks two of the failures below (the add_medium call with "
        "environment=None and the doubled package); cshenry PR #48, which would have carried "
        "them in, was closed unmerged. On c2e31a0, on a gapfilled single-genome model it raises on "
        "a bare model (TypeError: no len()), on a one-element list (AttributeError: the list has "
        "no id), and with environment=None, the default (add_medium(None) raises); with the model "
        "unwrapped it builds ElementUptakePkg twice and raises PackageError on every call, which "
        "also breaks the community path; it prints the whole constraint list on every call; "
        "gapfilled reactions carry no notes['probability'], so the coefficient loop raises "
        "KeyError; and a gapfilled model as built carries ATP maintenance as its objective, so "
        "the 95% floor lands on ATPM (bio1 0, ATPM 314.69 on the probe model). When the medium "
        "admits no growth it also returns an all-zero flux vector with status optimal, "
        "silently. The test therefore ran a documented faithful copy, checked against the "
        f"released source on every amplicon ({rc['pass']} of {rc['n']} identical). The fix is "
        "branch fix-prfba-single-model of freiburgermsu/ModelSEEDpy (b6857a0 and 09856f5 on "
        f"c2e31a0), merged into main as pull request #{MSPROB_PR} on 2026-11-17 (4db2435): a single model runs (bare or in a "
        "list), add_medium is skipped when environment is None, the package is built once, the "
        "print moves under printLP, a no-growth or infeasible model raises (new keyword "
        "min_growth), and the two policy questions become opt-in keywords whose defaults keep "
        "the released behavior (missing_probability, biomass_id). Twelve new tests on "
        f"e_coli_core: the first {MSPROB_TESTS['released_failed']}, all that existed when "
        f"c2e31a0 was tested, fail there (tests 10-12 were written later and not run on it); "
        f"all {MSPROB_TESTS['branch_passed']} pass on the branch; on three rebuilt amplicons the "
        "fixed function reproduces the harness copy's objective exactly. Still open: with "
        "several models the call runs, but MSCommunity installs its kinetic rows on its own "
        "copy of the model, not on the model prFBA solves, so kinetics_coef and commkinetics "
        "have no effect. Sources: region_validation/shared_reference/"
        "PR_ModelSEEDpy_prfba_single_model.md and WEIGHTED_OBJECTIVE_RESULTS.md section 11."))
    return s


def s17e_draft_loops(prs, D):
    """The seven-reaction direction fix, validated through ATP correction and gapfilling."""
    import math
    t7 = D["tmpl7"]
    arms = (("truth", "Truth"), ("prfba_exact_tie", "PrGR"), ("picrust2", "PICRUSt2"),
            ("base_nn1", "Nearest neighbor"), ("base_family_donor", "Family donor"),
            ("base_constant", "Constant"))
    method = {"prfba_exact_tie", "picrust2", "base_nn1", "base_family_donor"}
    frac = lambda v: (lambda a, b: int(a) / int(b))(*v.split("/"))                      # noqa: E731
    if t7:
        sc = t7["scan"]["by_templates"]
        b, a = sc["21a8084"], sc["tmpl7"]
        cnt = t7["counts"]
        burden = {sc_: max(abs(v["delta"]) for k, v in t7["medians"].items()
                           if k.split("|")[0] == sc_ and k.split("|")[1] in method
                           and k.split("|")[2] == "gapfill_burden")
                  for sc_ in ("controlled", "as_shipped")}
        f = {"drafts": b["drafts"], "leak_before": b["leaking"], "leak_after": a["leaking"],
             "rows": cnt["rows"], "gated": cnt["gated_after"],
             "gapfilled": cnt["rows_gapfilled"], "growing": cnt["growing_after"],
             "max_median_move": max(abs(v["delta"]) for k, v in t7["medians"].items()
                                    if k.split("|")[1] in method
                                    and k.split("|")[2] != "gapfill_burden")}
        cats = [lab for _, lab in arms]
        series = [("Five-reaction fix (21a8084)", [frac(b["leaking_by_arm"][k]) for k, _ in arms]),
                  ("+ seven reactions (7fd1ab1)", [frac(a["leaking_by_arm"][k]) for k, _ in arms])]
        trans = t7["scan"]["transitions_21a8084_to_tmpl7"]
        src = t7["src"]
    else:
        f = TMPL7_FALLBACK
        burden = TMPL7_FALLBACK["burden"]
        cats = ["All drafts"]
        series = [("Five-reaction fix (21a8084)", [f["leak_before"] / f["drafts"]]),
                  ("+ seven reactions (7fd1ab1)", [f["leak_after"] / f["drafts"]])]
        trans, src = None, "TMPL7_FALLBACK in make_deck.py"
    for ok, claim in ((f["gated"] == 0, "no row fails the C12 gate"),
                      (f["growing"] == f["gapfilled"], "every gapfilled model grows"),
                      (f["leak_after"] < f["leak_before"], "fewer drafts leak"),
                      (trans is None or not trans["starts_leaking"], "no draft starts leaking")):
        if not ok:
            raise SystemExit("s17e_draft_loops: no longer true: " + claim)
    move = math.ceil(f["max_median_move"] * 1000) / 1000
    s = blank(prs)
    title(s, "Seven more fixes stop most draft ATP leaks",
          sub="ModelSEEDTemplates fix-draft-atp-loops, run through ATP correction and gapfilling")
    ch = vbar(s, M, BODY_TOP + 0.05, 7.6, 4.2, cats, series, colors=[MUTED, TEAL], fmt="0%",
              vmin=0, vmax=1.15, gap=60, label_size=12, cat_size=12)
    chart_title(ch, f"Raw drafts making ATP from nothing: {f['leak_before']:,} → "
                    f"{f['leak_after']:,} of {f['drafts']:,}")
    rx = M + 7.6 + 0.4
    rw = W - M - rx
    for i, (v, lab, col) in enumerate([
            (f"{f['gated']} of {f['rows']:,}", "gapfilled rows make ATP from nothing, complete medium", TEAL),
            (f"{f['growing']:,} / {f['gapfilled']:,}", "gapfilled models still grow (pre-repair "
             "sample)", TEAL),
            (f"≤ {move:.3f}", "largest median move, essentiality or growth", TEAL)]):
        stat(s, rx, BODY_TOP + 0.05 + i * 1.45, rw, v, lab, color=col, h=1.15)
    tf = takeaway(s, f"PR #{DRAFT_LOOPS_PR} open · not enough while the gapfill screen is off", M, 5.85,
                  W - 2 * M)
    tf.paragraphs[0].alignment = PP_ALIGN.CENTER
    footer(s, "200 genomes of the 2026-10-29 sample (before the cache repair), against the amended run · "
              f"{f['leak_after']} drafts still leak, through a long-tail loop family")
    notes(s, (
        "Amendment A-C12's five-reaction fix (21a8084) closes the leaks in the gapfilled models, "
        "but most raw drafts still make ATP from nothing with every uptake closed "
        f"({f['leak_before']:,} of {f['drafts']:,} on 21a8084). Seven more reactions, each "
        "reversible in GramNeg v7, GramPos v7 and Archaea v6, are now forward-only: GAPN "
        "(rxn23850, the smallest loop in most leaking truth drafts), five maltodextrin "
        "glucosidases (rxn05746, rxn08933 to rxn08936; hydrolysis of a glycosidic bond is "
        "irreversible) and cytochrome c peroxidase (rxn00014, uphill by about 212 kJ/mol in "
        "reverse, and the one loop 21a8084 opens in drafts). On ModelSEEDTemplates branch "
        "fix-draft-atp-loops (7fd1ab1, validation 1f84188, results 627ffaa), pushed to the "
        f"fork, the leaking drafts fall from {f['leak_before']:,} to {f['leak_after']:,}"
        + (f" ({trans['stops_leaking']} stop leaking, none starts)" if trans else "")
        + ". Run through this project's own pipeline (ATP correction, then gapfilling on complete "
        "medium) on all 200 genomes of the gapfilled pass, against amendment A-C13: "
        f"{f['gated']} of {f['rows']:,} rows fail the C12 gate, all {f['gapfilled']:,} gapfilled "
        "models still grow, the ATP vectors are identical in every row, the C11 identity control "
        "passes, the gapfill burden changes by a mean of +0.013 reactions, and no method arm's "
        f"median moves by more than {move:.3f} on essentiality or growth (largest "
        f"{rd(f['max_median_move'], 4)}), and on gapfill burden by at most "
        f"{burden['controlled']:g} reaction controlled ({burden['as_shipped']:g} as shipped). "
        "Growth "
        "changes sit at the gapfiller's normal churn (A-C13 against A-C12 changed as many "
        "solutions), except two models that lose a large growth excess. Not covered: the "
        "1,000-genome ATP pass was not rerun (its readouts come from Core-V6, which the edits "
        "leave alone), pipelines that skip ATP correction or gapfill on minimal media, and the "
        f"{f['leak_after']} drafts that still leak through a different, long-tail loop family. "
        "Later test (2026-12-21, glucose): 24 direction edits, ten of them already in open pull "
        "requests #14 and #15, were rebuilt into 100 leaky and 60 healthy panel models with the "
        "gapfiller as it was: 5 of the 100 still leaked and 2 of the 60 began to, because "
        "gapfilling finds other loops. With the gapfiller's screen repaired, the edits added no "
        "measurable gain. So template edits alone do not stop gapfilled leaks. "
        "This side study ran on the phenotype sample of 2026-10-29, before the BV-BRC cache "
        "repair, and was not re-run in the 2026-11 re-score: its counts describe that sample "
        "(the re-run A-C13 gapfilled pass, on the re-drawn sample, has "
        f"{D['phgf']['meta']['n_models']:,} rows). "
        "Sources: ModelSEEDTemplates-draftloops validation/REPORT.md, scan/scan_summary.json, "
        f"gf_pass/compare_vs_c13.json and gf_pass/report_rows.json (read from "
        f"{os.path.relpath(src, os.path.dirname(REPO)) if os.path.isabs(src) else src}); prFBA "
        "region_validation/shared_reference/C12_SCOPE.md section 2b."))
    return s


def s19b_picrust2_mags(prs, D):
    """PICRUSt2 takes a MAG only through its 16S: coverage by completeness."""
    ret = {r["completeness"]: r for r in D["ret"]["clean"]}
    tab = {(r["method"], r["completeness"]): r for r in D["magscore"]["part_b_panel"]["table"]
           if r["stratum"] == "all"}
    levels = (1.0, 0.5, 0.3, 0.1, 0.01)
    # all three series over the same scoreable genomes (mag_score_summary part_b_panel):
    # PICRUSt2 answers through the 16S locus the MAG keeps, PrGR selects a reference
    p2 = [tab[("picrust2_mag", c)]["coverage"] for c in levels]
    p2all = [ret[c]["usable"] for c in levels]          # usable 16S, all panel genomes
    inc = [tab[("prfba_include", c)]["coverage"] for c in levels]
    exc = [tab[("prfba_exclude", c)]["coverage"] for c in levels]
    ssu = D["ssu"]
    mag = ssu["by_kind"]["MAG"]
    hi = ssu["by_kind_completeness"]["MAG"]["95-100"]
    over = (ret[1.0]["usable"] / hi["has_ssu"], ret[1.0]["full"] / hi["has_ssu_ge1200"])
    fd = D["feed"]
    sc = D["magscore"]["part_a_sample"]["clean"]["f1_extracted_vs_fl16s"]
    # where PICRUSt2's coverage first drops below PrGR's source-removed coverage
    both = sorted((c for (m, c) in tab if m == "picrust2_mag" and ("prfba_exclude", c) in tab),
                  reverse=True)
    cross = next(i for i, c in enumerate(both)
                 if tab[("picrust2_mag", c)]["coverage"] < tab[("prfba_exclude", c)]["coverage"])
    nlo = min(tab[("picrust2_mag", c)]["n"] for c in levels)
    nhi = max(tab[("picrust2_mag", c)]["n"] for c in levels)
    for ok, claim in ((all(a > b for a, b in zip(p2, p2[1:])), "PICRUSt2 coverage falls"),
                      (min(inc) > 0.99, "PrGR (source present) answers ~all"),
                      (p2[-1] < exc[-1], "PICRUSt2 falls below PrGR (source removed)"),
                      (mag["has_ssu"] < 0.3, "under 30% of real MAGs carry any 16S")):
        if not ok:
            raise SystemExit("s19b_picrust2_mags: no longer true: " + claim)
    s = blank(prs)
    title(s, "PICRUSt2 takes a MAG only through its 16S",
          sub="Coverage by completeness, on the same scoreable synthetic MAGs")
    ch = vbar(s, M, BODY_TOP + 0.05, 7.85, 5.0, [f"{c:.0%}" for c in levels],
              [("PICRUSt2, via the MAG's 16S", p2), ("PrGR, source in reference", inc),
               ("PrGR, source removed", exc)],
              colors=[AMBER, TEAL, SEAFOAM], fmt="0%", vmin=0, vmax=1.15, gap=55,
              label_size=11, cat_size=13)
    chart_title(ch, "Share of synthetic MAGs each method can answer")
    ch.category_axis.has_title = True
    ch.category_axis.axis_title.text_frame.text = "MAG completeness"
    atf = ch.category_axis.axis_title.text_frame.paragraphs[0].runs[0].font
    atf.size, atf.bold, atf.color.rgb = Pt(12), False, MUTED
    x0, w0 = 8.85, W - M - 8.85
    stat(s, x0, BODY_TOP + 0.35, w0, f"{rd(100 * mag['has_ssu'], 0)}%",
         f"of {mag['n']:,} real MAGs carry any 16S (GTDB r232)", color=AMBER_TXT, h=1.5)
    stat(s, x0, BODY_TOP + 2.2, w0, f"{rd(over[0], 0)}–{rd(over[1], 0)}×",
         "synthetic MAGs overstate its coverage", color=AMBER_TXT, h=1.5)
    takeaway(s, "On real MAGs, PICRUSt2 could answer about one in four", x0, BODY_TOP + 4.05,
             w0, h=0.9)
    footer(s, f"Uncontaminated synthetic MAGs · the {nlo:,}–{nhi:,} scoreable genomes per level · "
              "PICRUSt2: a prediction for a kept 16S · PrGR: any reference selected")
    pc = lambda x, d=0: f"{rd(100 * x, d)}%"                                              # noqa: E731
    notes(s, (
        "Can PICRUSt2 be run on the MAG arm's genomes as a comparator? Not natively: its input "
        "is a FASTA of marker sequences, and its only notion of a match is EPA-ng placement of "
        "a 16S into its 16S reference tree. Fed a whole MAG, the default run refuses every "
        f"contig (one {fd['n_contigs']}-contig bacterial MAG), and forced through, it treats "
        "each contig as an organism (previous slide). The route that works is to extract the "
        "MAG's own 16S with nhmmer and run the stock pipeline on it: then PICRUSt2 on a MAG is "
        "PICRUSt2 on that organism's full-length 16S, with EC F1 "
        f"{rd(sc['extracted'], 3)} against {rd(sc['fl16s'], 3)} for the benchmark's full-length "
        f"amplicon ({sc['n']} MAGs). What a MAG changes is coverage. Over the {nlo:,}–{nhi:,} "
        "scoreable synthetic MAGs per completeness level (those with a scoreable truth set; "
        "the chart's denominator for all three bars), PICRUSt2 has a prediction for a 16S "
        "locus the MAG keeps in "
        + ", ".join(f"{pc(v, 1)} at {c:.0%}" for v, c in zip(p2, levels)) +
        f" completeness (replaying the MAGs on 16S coordinates over all {ret[1.0]['n']:,} panel "
        "genomes, a usable 16S of at least 250 bp survives in "
        + ", ".join(pc(v, 1) for v in p2all) + "; in "
        f"{D['magscore']['part_b_panel']['notes']['n_partial_proxy']:,} cells the kept 16S was "
        "cut by a fragment boundary and gets the whole locus's prediction, which slightly "
        "flatters PICRUSt2), while PrGR's MAG arm needs no marker gene: it selects a reference for "
        f"{rd(min(inc), 3)}–{rd(max(inc), 3)} of scoreable MAGs when the source genome is in "
        f"its reference, and about {rd(exc[0], 2)} when it is removed, down to "
        f"{rd(exc[-1], 2)} at 1% (PICRUSt2 drops below that between {both[cross - 1]:.0%} and "
        f"{both[cross]:.0%} completeness). "
        "Real MAGs are far worse than synthetic ones: across GTDB r232, "
        f"{pc(mag['has_ssu'], 1)} of {mag['n']:,} MAGs carry any 16S and {pc(mag['has_ssu_ge1200'], 1)} "
        f"a full-length one; even at 95–100% CheckM2 completeness only "
        f"{pc(hi['has_ssu'], 1)} and {pc(hi['has_ssu_ge1200'], 1)}, against "
        f"{pc(ret[1.0]['usable'], 1)} and {pc(ret[1.0]['full'], 1)} for complete synthetic MAGs, "
        f"so the synthetic panel overstates PICRUSt2's MAG coverage {rd(over[0], 1)}–"
        f"{rd(over[1], 1)}-fold: whole-contig dropping cannot reproduce rRNA operons that fail "
        "to assemble or bin. On real MAGs PICRUSt2 could answer for about one in four, one in "
        "seven with a full-length 16S. Two more failure modes come with the MAG: copy choice "
        "(a quarter of multi-copy MAGs predict differently depending on the copy) and "
        "contamination (a donor's 16S can be the one chosen). Sources: "
        "region_validation/picrust2_comparison/"
        "README.md ('PICRUSt2 and MAGs'), data/mag_retention_summary.json, "
        "mag_score_summary.json (part_b_panel), mag_gtdb_ssu_summary.json and "
        "mag_direct_feed_summary.json."))
    return s


# ------------------------- real salterns MAGs: genomes for the unbinned reads (2026-12-15)
# Interim production results of mag_pipeline steps 7-9 (greedy cover, genus fold, pool QC),
# written by the taxfold worktree's analysis/cpg_pool scripts; the slides are skipped when the
# files are absent.
GREEDY_PROD = os.path.join(os.path.dirname(REPO), "prFBA-taxfold", "mag_pipeline", "analysis",
                           "cpg_pool", "production")


def load_greedy():
    p, q = (os.path.join(GREEDY_PROD, f) for f in ("summary.json", "large_greedy_match.json"))
    fig = os.path.join(GREEDY_PROD, "greedy_qc_distribution.png")
    if not all(os.path.exists(f) for f in (p, q, fig)):
        return None
    with open(p) as fh, open(q) as fq:
        return {"sum": json.load(fh), "match": json.load(fq), "fig": fig}


def s18e_greedy_prod(prs, D):
    """The production greedy stage (steps 8-9): how it works, and against the earlier chain."""
    g = D["upd"]["greedy"]
    o = g["old_new"]
    s = blank(prs)
    title(s, "The greedy stage: same genomes, half the rounds",
          sub="Salterns MAG pipeline, steps 8–9: genomes for the fragments no MAG took")
    flow(s, M, BODY_TOP + 0.1, W - 2 * M, 1.25, [
        ("Leftover fragments", "what no MAG took"),
        ("Map to references", "minimap2, all hits kept"),
        ("Greedy cover", "regroup until < 0.1% move"),
        ("Check and label", "CheckM2, GUNC · fold label")], size=16, gap=0.38)
    table(s, M, BODY_TOP + 1.75, 7.9, [
        [f"{o['n']} samples, both pipelines", "Earlier chain", "Pipeline stage"],
        ["Rounds, summed", f"{o['rounds'][0]}", f"{o['rounds'][1]}"],
        ["Genomes", f"{o['genomes'][0]:,}", f"{o['genomes'][1]:,}"],
        ["Genomes lost", "–", f"{o['lost']}"],
        ["Pass the MAG filters", f"{o['pooled'][0]}", "the same 6"]],
        col_w=[3.7, 2.1, 2.1], size=16, row_h=0.6, emph_col=2)
    x2 = M + 7.9 + 0.4
    w2 = W - M - x2
    stat(s, x2, BODY_TOP + 1.75, w2, f"{o['same_build']} of {o['n']}",
         "samples meet the declared same-build bar", h=1.4)
    stat(s, x2, BODY_TOP + 3.35, w2, f"{o['stopped_on_tolerance']} of 39",
         "samples stop on the 0.1% rule; one at 30 rounds", h=1.4)
    footer(s, "Same build: ≥ 0.99 of hit fragments assigned alike, genome Jaccard ≥ 0.95 · "
              "cpg_pool/old_vs_new/RESULT.md (taxfold worktree)")
    f, lm = g["fates"], (D["greedy"] or {}).get("match")
    notes(s, (
        "The real-data side of the MAG work: the salterns MAG pipeline (mag_pipeline in this "
        "repository). After binning, refinement and read recruitment, steps 8 and 9 take the "
        "read pairs and contigs that no MAG took and hand them to PrGR. Step 8 maps them with "
        "minimap2 to reference genomes and keeps every hit. A greedy cover then groups them: "
        "it takes the reference that explains the most fragments not yet covered, again and "
        "again, merging identical and contained reference sets; then the fragments move to the "
        "genome that fits them best, round after round. "
        "Amendment 11 (decided 2026-12-16) stops the loop once a round moves under 0.1% of the "
        "fragments, or at 30 rounds. A genome whose top reference shares a genus or species with a "
        "MAG of the sample is a fold candidate. If it then fails quality control or cannot be scored, "
        f"it is labeled as folding onto that MAG ({g['fold_labels']['labelled']:,} genomes over the 39 "
        "samples). The label moves nothing: the genome is kept and no read is re-credited. "
        "Why not fold them into the nearest MAG? A test declared on 2026-12-11 used stand-ins from the "
        "200-organism comparison: genomes at the identity greedy genomes have to their references "
        "predict the organism far better than the nearest MAG would, by a median of 0.70 (species tier) "
        "and 0.66 (genus tier) in the overlap of Biolog growth sets and by 0.57 and 0.52 in gene-family "
        "F1; the growth values are provisional, the gene-family ones are not. Each "
        "genome is defined by the set of "
        "references its fragments hit, from which PrGR is to build a probabilistic genome; those "
        "objects are not built yet. "
        "The comparison was pre-declared, with a revised bar: the first one asked for identical "
        "outputs, and this one was set on 2026-12-16, before any new build existed. "
        "The earlier script chain and the pipeline's own stage "
        f"ran on the same {o['n']} samples, same build meaning that at least 0.99 of the fragments "
        "with a reference hit are assigned alike, for read pairs and for contigs, and the genome "
        f"sets have a Jaccard index of at least 0.95. {o['same_build']} of {o['n']} pass. The "
        "exception, R1_A_H2O, agrees on 0.9890 of its contigs, and the declared rule attributes "
        "it to the stop rule (it stops at round 15; the chain ran to 30). The new builds keep "
        f"every old genome and add {o['added']}, the ones the old build removed in rounds the "
        f"stop rule skips; the same 6 genomes pass quality control. With the stop rule off, the "
        f"stage reproduces the chain exactly in all {o['parity']}. Rounds fall from "
        f"{o['rounds'][0]} to {o['rounds'][1]}; wall time fell further, but most of that is a "
        "huge-page memory setting, so rounds are the fair measure. "
        f"All 39 samples have run (finished 2026-12-19); {o['stopped_on_tolerance']} stop on the "
        "tolerance after 3 to 26 rounds (median 4), and SF2_C_H2O reached the 30-round limit "
        "with 0.38% of its fragments still moving; the limit was kept on 2026-12-20. "
        + (f"Who these genomes are, by name only (the chain's {o['n']} samples, "
           f"{lm['large_genomes']:,} genomes above 1,000 read pairs): the closest of the 1,054 "
           "quality-passing MAGs of any sample shares a species for "
           f"{lm['match_any_sample']['species']['pair_share']:.0%} of their read pairs, a genus "
           f"for {lm['match_any_sample']['genus']['pair_share']:.0%}, a family for "
           f"{lm['match_any_sample']['family']['pair_share']:.0%}, not even a family for "
           f"{lm['match_any_sample']['none_labelled']['pair_share']:.0%}, and "
           f"{lm['match_any_sample']['none_no_gtdb_family']['pair_share']:.0%} have no GTDB name "
           "to compare. " if lm else "") +
        "Every step ran on CPU: minimap2, CheckM2, GUNC and skani have no GPU path in our stack. "
        "Sources: cpg_pool/old_vs_new/RESULT.md and PREDECLARE.md in the taxfold worktree."))
    return s


def s18f_greedy_qc(prs, D):
    """Quality of the 39 samples' greedy genomes: they fail on completeness."""
    g = D["upd"]["greedy"]
    o = g["outcomes"]
    pooled = o.get("POOLED_MQ", 0) + o.get("POOLED_HQ", 0)
    word = {9: "nine"}.get(pooled, str(pooled))
    s = blank(prs)
    title(s, f"{g['genomes']:,} leftover genomes, {word} pass MAG QC",
          sub=f"CheckM2 on each genome's own contigs · {g['scored']:,} scored genomes, 39 samples")
    cw = 8.3
    cats = [f"{10 * i}–{10 * (i + 1)}" for i in range(10)]
    ch = _bar_chart(s, XL_CHART_TYPE.COLUMN_CLUSTERED, M, BODY_TOP, cw, 4.75, cats,
                    [("Genomes", g["hist"])], colors=[MUTED] * 5 + [TEAL] * 5, fmt="#,##0",
                    vmin=1, vmax=200000, gap=25, label_size=13, cat_size=13)
    log_axis(ch)
    chart_title(ch, "Genomes by completeness, % (log scale; teal: ≥ 50%, the MAG filter)")
    x2 = M + cw + 0.35
    w2 = W - M - x2
    for i, (v, lab, col) in enumerate((
            (f"{g['completeness_ge_50']}", "reach 50% complete", AMBER_TXT),
            (f"{g['contamination_lt_10'] / g['scored']:.1%}", "below 10% contamination", TEAL),
            (f"{o['NOT_ASSESSABLE']:,}", "more hold only reads: no score", MUTED))):
        stat(s, x2, BODY_TOP + 0.1 + i * 1.6, w2, v, lab, color=col, h=1.4)
    takeaway(s, "Leftover contigs hold little of each organism", M, 6.3, W - 2 * M, h=0.45)
    footer(s, "MAG filters: CheckM2 ≥ 50% complete, < 10% contamination, GUNC pass · 39 "
              "pool/cluster_qc.tsv files of the pipeline runs")
    med = g["median_completeness"]
    notes(s, (
        f"The greedy stage defined {g['genomes']:,} genomes over all 39 samples, holding "
        f"{g['pairs_in_genomes'] / 1e6:.1f} M read pairs. Each genome with member contigs is "
        "scored as one bin of those contigs with CheckM2 and GUNC and held to the same filters "
        "as a MAG: at least 50% complete, under 10% contaminated, GUNC pass. "
        f"{g['scored']:,} have scores; {o['NOT_ASSESSABLE']:,} have only read members and cannot "
        f"be scored, and {o['FAILED_QC'] + pooled - g['scored']} more got no CheckM2 score and "
        f"fail. Completeness is the barrier: the median is {rd(med, 1)}% and only "
        f"{g['completeness_ge_50']} genomes reach 50%, while {g['contamination_lt_10']:,} are "
        f"below 10% contamination. {pooled} pass all three filters, all of medium quality, "
        "against 1,054 MAGs that pass in the same samples. The axis is logarithmic: the first "
        f"bar holds {100 * g['hist'][0] / g['scored']:.0f}% of the scored genomes. "
        "Low completeness says the sample's leftover contigs hold little of the organism, not "
        "that the probabilistic genome PrGR is to build from its references would be "
        f"incomplete. Genome objects are planned only for the {g['large']:,} genomes above "
        f"1,000 read pairs, which hold {g['large_share']:.1%} of these read pairs. "
        "Sources: pool/cluster_qc.tsv of the 39 runs, totaled in "
        f"{os.path.basename(UPD_JSON)}; manuscript, steps 7–9 in production."))
    return s


CLEARINGHOUSE_PY = os.path.join(REPO, "presentations", "overview_clearinghouse.py")


def s18g_clearinghouse(prs, D):
    """The full clearinghouse against its representatives, and GTDB as a source that complements
    the novel representatives: the slide the mag_pipeline session wrote for the overview deck
    (overview_clearinghouse.py, at Andrew's request of 2026-12-16 to update both decks). This
    deck dates its counts and adds the 39-sample table of 2026-12-21."""
    import re
    import sys
    # overview_clearinghouse imports make_deck; run as a script this module is __main__, so alias
    # it, or that import would load a second copy with its own _STATS and CURRENT_SLIDE
    sys.modules.setdefault("make_deck", sys.modules[__name__])
    from overview_clearinghouse import s_clearinghouse
    s = s_clearinghouse(prs, D)
    c = D["upd"]["rebin"]["clearinghouse"]
    m = c["mags"]
    relabel = (
        ("903 / 903", f"{m['annotated']} of {m['abstained']}"),
        ("built MAGs get their genome via GTDB (step 1, by design)",
         "MAGs left without a reference have one that BV-BRC annotated and our lookup missed"),
        ("abstained MAGs change with all 5.8 M genomes vs reps",
         "abstained MAGs (before refinement) change when all 5.8 M genomes are searched"),
        ("of credited no-hit contigs hit GTDB only", "of matched no-hit contigs hit GTDB only"),
        (" clearinghouse genomes (", None))                 # the subtitle: its counts are in the notes
    done = 0
    for sh in s.shapes:
        for r in ([r for p in sh.text_frame.paragraphs for r in p.runs] if sh.has_text_frame else []):
            for old, new in relabel:
                if old in r.text:
                    r.text = (r.text.replace(old, new) if new else
                              "Two sets of species representatives searched together, four samples")
                    done += 1
            if r.text.startswith("of matched no-hit contigs hit GTDB only"):
                r.text = r.text.rstrip(")") + "; 3 samples)"
            if r.text.startswith("mag_pipeline: analysis/novel_mags/RESULT.md"):
                r.text = ("novel_mags/RESULT.md (6 Dec) · clearinghouse hits of 3 samples, sylph of 4 "
                          "(16 Dec) · first card: rebin_multi/RESULT.md (corrected 23 Dec)")
                done += 1
    if done != len(relabel) + 1:
        raise SystemExit("s18g_clearinghouse: the shared slide's wording changed")
    tf = s.notes_slide.notes_text_frame
    shared, n_named = re.subn(r"agrees with \w+'s count of", "agrees with an earlier count of", tf.text)
    if n_named != 1:
        raise SystemExit("s18g_clearinghouse: the shared notes' wording changed")
    tf.text = shared + (
        " Dating of the counts: 903 built and 491 abstained are the first-pass bins; after "
        "refinement the 1,394 MAGs are 909 built and 485 abstained. The contig shares come from "
        "three samples and predate the credit rule of 2026-12-20. "
        "Reads over all 39 samples, after that rule: sylph's abundance sums to 5.56% of the 582.5 "
        "million pairs searched further with GTDB alone and to 8.09% with both sets (1.28 to 18.30% per "
        "sample), at least 2.8 points of it on genomes binned from these same samples. "
        "What the clearinghouse can add, corrected on 2026-12-23 (all 39 samples, contigs counted "
        "before the credit rule). Method: every no-hit contig was called against the clearinghouse "
        "representatives and tallied by whether the genome has BV-BRC annotation and whether it "
        "was built from these same samples, which would be circular evidence. The first count matched "
        "genomes to BV-BRC by accession only, which misses BV-BRC's copies filed without one; matching "
        f"also by BioSample and genome length changes it from {c['bvbrc_first_count'][0]:,} contigs "
        f"({c['bvbrc_first_count'][1]} Mbp) to {c['bvbrc_all'][0]:,} ({c['bvbrc_all'][1]} Mbp) on genomes "
        f"that BV-BRC has annotated, {c['bvbrc_independent'][0]:,} of them "
        f"({c['bvbrc_independent'][1]} Mbp) on genomes not built from these samples. Any annotation, "
        f"same-sample genomes left out: up to {c['other'][0]:,} contigs, {c['other'][1]} Mbp, of which "
        f"{c['other_independent'][0]:,} contigs ({c['other_independent'][1]} Mbp) are surely "
        f"independent. With same-sample genomes: {c['same_samples'][0]:,} contigs, "
        f"{c['same_samples'][1]} Mbp. Of the {m['abstained']} final MAGs on which the selector abstains, "
        f"{m['independent']} have an independent reference in the clearinghouse, and for "
        f"{m['annotated']} of them ({m['annotated_kept']} pass quality control, {m['annotated_hq']} are "
        "high quality) such a reference is already annotated in BV-BRC (first card), although the "
        "pipeline's accession map resolves none of them; "
        f"{m['self']} have only references built from these samples, and {m['none']} have none. The map "
        "has not been extended, and accepting annotation from outside BV-BRC is an open decision "
        "(rebin_multi/RESULT.md, Clearinghouse).")
    return s


# ================================================================ the slides of 2026-12-22
# Numbers: update_constants_2026-12-22.json (update_constants.py names each block's source).
# Each slide opens with how the result was obtained (method_flow), then one chart; the full
# method, the limits and the sources are in its notes.

def s09d_classifiers(prs, D):
    """PrGR's taxonomy against the 16S classifiers, on one shared reference."""
    u = D["upd"]["classifier"]
    X, amp = u["methods"], u["amplicons"]
    show = ("PrGR", "VSEARCH top hit", "RDP 0.5", "QIIME 2 region-trained", "SINTAX 0.5")
    best_known = max(v["known"] for v in X.values())
    if X["PrGR"]["known"] != best_known or X["PrGR"]["novel"] >= X["RDP 0.5"]["novel"]:
        raise SystemExit("s09d_classifiers: the title no longer holds")
    s = blank(prs)
    title(s, "PrGR ties for best on known genera, trails on novel",
          sub="Correct genus, share of all queries · mean of the three 10,000-genome panels")
    method_flow(s, [
        (f"{sum(amp.values()):,} amplicons", "three panels, 8 regions"),
        ("8 classifiers + PrGR", "one reference: 459,301 BV-BRC 16S"),
        ("Known, then novel", "relatives masked per query")])
    lab = {"RDP 0.5": "RDP\n(conf. 0.5)", "QIIME 2 region-trained": "QIIME 2 Bayes\n(region-trained)",
           "SINTAX 0.5": "SINTAX\n(0.5)", "VSEARCH top hit": "VSEARCH\ntop hit"}
    ch = vbar(s, M, BODY_TOP + 0.95, 8.75, 4.35, [lab.get(k, k) for k in show],
              [("Known organism", [X[k]["known"] for k in show]),
               ("Novel, all queries", [X[k]["novel"] for k in show]),
               ("Novel, PrGR keeps a hit", [X[k]["novel_common"] for k in show])],
              fmt="0%", vmin=0, vmax=1.02, gap=55, label_size=11.5,
              colors=[TEAL, AMBER, SEAFOAM])
    x2 = 9.65
    w2 = W - M - x2
    em = u["emptied"]
    stat(s, x2, BODY_TOP + 1.1, w2, f"{100 * min(em):.0f}–{100 * max(em):.0f}%",
         "of novel queries, by panel, leave PrGR no hit: it abstains", color=AMBER_TXT, h=1.5)
    stat(s, x2, BODY_TOP + 2.85, w2,
         f"{100 * X['PrGR']['species_overcall']:.0f}% vs {100 * X['RDP 0.8']['species_overcall']:.0f}%",
         f"novel queries given a species: PrGR vs RDP at its strict 0.8 "
         f"({100 * X['RDP 0.5']['species_overcall']:.0f}% at the chart's 0.5)", color=AMBER_TXT,
         h=1.5)
    footer(s, "Novel: the reference masked per query at ≥ 0.987 identity, same genome, same taxon · "
              "PrGR = the exact-tie selector's call")
    pc = lambda k, m: f"{100 * X[k][m]:.1f}%"                                          # noqa: E731
    notes(s, (
        "Does PrGR name an organism as well as the tools built for that? Method. All three "
        f"depth-100 validation panels ({amp['original']:,} stratified, {amp['kmeans']:,} k-means "
        f"and {amp['random']:,} random amplicons, 8 regions) went through the leading 16S "
        "classifiers on one shared reference: the 459,301 BV-BRC 16S sequences of at least 200 bp "
        "that PrGR itself searches, each labeled with its representative genome's lineage. "
        "Tools: RDP naive Bayes 2.14 (confidence 0.8 and 0.5); QIIME 2 2026.10 classify-sklearn, "
        "with its default full-length training and trained on the amplified region, and "
        "classify-consensus-vsearch; SINTAX and the VSEARCH top hit (vsearch 2.33.0); IDTAXA "
        "(DECIPHER 3.6.0); Kraken 2 2.17.2; and Emu 3.6.2 on full-length reads. Two tests. "
        "Known organism: the query's own genome is in the reference. Novel organism: for each "
        "query, every reference at least 0.987 identical to it, of the same genome or of the "
        "same taxon is masked. Score: correct genus over all queries whose genome has a defined "
        "genus, mean over the three panels; paired differences carry a 95% CI from 2,000 "
        "bootstrap replicates over source genomes. PrGR is the plurality name of its exact-tie "
        "reference set (the report calls this the prFBA consensus; it is not the gene-content "
        "vote), which still makes the taxonomic call today. "
        f"Results. Known: PrGR {pc('PrGR', 'known')}, VSEARCH top hit "
        f"{pc('VSEARCH top hit', 'known')} (behind PrGR on one panel, ahead on two: −2.9, +1.1 "
        f"and +1.7 points), RDP at 0.5 {pc('RDP 0.5', 'known')}, region-trained QIIME 2 "
        f"{pc('QIIME 2 region-trained', 'known')}, SINTAX at 0.5 {pc('SINTAX 0.5', 'known')}; "
        f"default QIIME 2 {pc('QIIME 2 default', 'known')}. PrGR's lead is widest on V4. Novel, "
        f"all queries: PrGR {pc('PrGR', 'novel')} against {pc('RDP 0.5', 'novel')} (RDP 0.5), "
        f"{pc('QIIME 2 region-trained', 'novel')} (region-trained QIIME 2) and "
        f"{pc('VSEARCH top hit', 'novel')} (VSEARCH). Much of that is how PrGR is tested: it "
        "filters a fixed 100-hit record after the search, which leaves "
        f"{100 * em[0]:.1f}%, {100 * em[1]:.1f}% and {100 * em[2]:.1f}% of the queries with "
        "nothing (stratified, k-means, random), while the classifiers search the whole masked "
        "reference. On the queries where its record keeps a hit (third series), PrGR scores "
        f"{pc('PrGR', 'novel_common')}, level with region-trained QIIME 2 "
        f"({pc('QIIME 2 region-trained', 'novel_common')}) and behind RDP at 0.5 "
        f"({pc('RDP 0.5', 'novel_common')}). At family rank RDP at 0.5 (7 to 9 points) and "
        "region-trained QIIME 2 (5 to 6 points) lead even there. When PrGR does name a genus for "
        f"a novel organism it is right {pc('PrGR', 'novel_called')} of the time, less often than "
        f"RDP at 0.8 ({pc('RDP 0.8', 'novel_called')}). It over-calls species: for novel "
        f"organisms it names one although the true species is absent in "
        f"{pc('PrGR', 'species_overcall')} of queries, against "
        f"{pc('RDP 0.8', 'species_overcall')} for RDP at its strict confidence of 0.8, "
        f"{pc('RDP 0.5', 'species_overcall')} for RDP at the 0.5 the chart uses, and "
        f"{pc('SINTAX 0.8', 'species_overcall')} for SINTAX at 0.8. "
        "Limits: masked VSEARCH is an emulation that reads 2 to 3 points high; IDTAXA, Kraken 2 "
        "and Emu ran only the known test. RDP, the QIIME 2 Bayes classifier and SINTAX ran as GPU "
        "ports checked against the official tools (96.6 to 100% the same genus calls); VSEARCH, "
        "IDTAXA, Kraken 2 and Emu ran on CPU. Run 2026-12-17 to 12-18. "
        f"Source: {u['source']}."))
    return s


def s16j_venues(prs, D):
    """Annotation made outside BV-BRC, gene by gene against BV-BRC's own: SEED's full pipeline and
    its fast route, both from contigs, and what the first setup lacked."""
    u, f = D["upd"]["venues"], D["upd"]["seed_route"]
    R, G = u["routes"], f["genes"]
    n = G["named"]
    share = lambda r: (G[r]["not_called"] / n, (G[r]["blank"] + G[r]["other"]) / n)       # noqa: E731
    named = lambda k: 1 - R[k]["exact"]                                                  # noqa: E731
    rowsx = [("SEED full pipeline, contigs", *share("full")),
             ("SEED fast route, contigs *", *share("fast")),
             ("BV-BRC against itself", 0, 1 - u["self"]),
             ("Local RASTtk, proteins *", 0, named("Local, proteins")),
             ("SEED proteins, first setup", 0, named("SEED proteins, as piloted"))]
    tot = [a + b for _, a, b in rowsx]
    if tot != sorted(tot) or abs(1 - tot[1] - G["fast"]["same"] / n) > 1e-9:
        raise SystemExit("s16j_venues: the order of the routes changed")
    s = blank(prs)
    title(s, "SEED's fast route comes close to its full pipeline",
          sub="SEED, a public annotation server: could it stand in where BV-BRC has no annotation?")
    status_chip(s, "PILOT · PASS BAR NOT SET")
    method_flow(s, [
        ("40 BV-BRC genomes", "annotated again"),
        ("Fast: call genes locally", "send proteins + organism name"),
        ("Compare with BV-BRC", "gene by gene, same name")])
    cd = CategoryChartData()
    cd.categories = [f"{r[0]}: {rd(round(100 * (r[1] + r[2]), 6), 1)}%" for r in rowsx][::-1]
    for i, name in enumerate(("Gene not called", "Blank, or another name")):
        cd.add_series(name, [r[i + 1] for r in rowsx][::-1], number_format='0.0%;;""')
    gf = s.shapes.add_chart(XL_CHART_TYPE.BAR_STACKED, Inches(M - 0.1), Inches(BODY_TOP + 0.95),
                            Inches(8.7), Inches(4.35), cd)
    ch = gf.chart
    style_chart(ch, legend=True, size=13)
    ch.plots[0].gap_width, ch.plots[0].overlap = 50, 100
    va, ca = ch.value_axis, ch.category_axis
    va.minimum_scale, va.maximum_scale = 0, 0.05
    va.visible = va.has_major_gridlines = False
    ca.tick_labels.font.size, ca.tick_labels.font.color.rgb = Pt(14), INK
    ca.format.line.fill.background()
    for sr, col in zip(ch.series, (RGBColor(0xA7, 0xB8, 0xBC), TEAL)):
        series_color(sr, col)
    chart_title(ch, "BV-BRC's named genes that do not get the same name")
    x2 = 9.35
    w2 = W - M - x2
    sec, dr, db = f["seconds"], f["drafts"], f["genus_db"]
    fast = [sec["full"] / sec["fast_other_run"], sec["full"] / sec["fast"]]
    if not (12 < fast[0] < 13.5 and 28 < fast[1] < 31):
        raise SystemExit("s16j_venues: the speed-up is no longer about 12 to 30 times")
    stat(s, x2, BODY_TOP + 1.0, w2, "12–30×", "faster than the full pipeline", h=1.3)
    stat(s, x2, BODY_TOP + 2.45, w2, f"−{dr['lost']} / +{dr['gained']}",
         f"of {dr['reactions']:,} draft reactions, fast vs full", h=1.3)
    stat(s, x2, BODY_TOP + 3.9, w2, f"{100 * db['gtdb']:.0f}%",
         "of GTDB species have the genus database it uses", color=AMBER_TXT, h=1.35)
    footer(s, "* run after the pilot's results were known · last three bars: matched proteins only, "
              "so none is “not called” · funcvote_rast/SEED_ROUTE_RESULT.md")
    p = lambda v, d=2: f"{rd(round(100 * v, 6), d)}%"                                               # noqa: E731
    row = lambda k: (f"{p(R[k]['exact'])} identical names, {p(R[k]['other_empty'])} blank, "   # noqa: E731
                     f"{p(R[k]['rxn_metabolic'])} the same reactions on metabolic genes")
    full = R["SEED full pipeline"]
    notes(s, (
        "PrGR can only use genomes that carry BV-BRC's annotation: a function name and a gene "
        "family (PGFam) for each gene. 85,121 of the 277,837 species representatives of GTDB r232 "
        "and the KBase genome clearinghouse have none. These tests ask whether annotating genomes "
        "ourselves gives what BV-BRC would have written, and how much of the pipeline that takes. "
        "Method, declared before scoring (2026-12-20): 40 public BV-BRC genomes in four strata "
        "of 10 (high or low share of genes with a family, times added before 2021 or since 2024; "
        "seed 20261220) were annotated again and compared gene by gene with BV-BRC's own names, "
        "EC numbers, template reactions and families. Full route: the genome's contigs through the "
        "public SEED server's complete default pipeline. Fast route (2026-12-22, exploratory): genes "
        "called on our own machine with pyrodigal 3.7.1, and their proteins sent to the same server "
        "with the FIGfam k-mer step and the organism's real name. Both are counted over all "
        f"{n:,} genes that BV-BRC names, so a gene that a route does not call counts against it. "
        f"Results. Same name: full {p(G['full']['same'] / n, 1)}, fast {p(G['fast']['same'] / n, 1)}. "
        f"Not called: {p(G['full']['not_called'] / n, 1)} and {p(G['fast']['not_called'] / n, 1)}; the "
        "fast route loses genes, not names. On proteins that both routes call, "
        f"{p(f['identical_shared'], 1)} of the strings are identical. The draft models of the two "
        f"annotations differ by {dr['lost']} gene-backed reactions lost and {dr['gained']} gained of "
        f"{dr['reactions']:,}; after gapfilling, {f['gapfilled_differ']} of the 40 differ somewhere and "
        f"{f['growth_differ']} grow at a rate more than 1% apart on glucose. Genomes in 100 or more "
        "contigs, the usual MAG, lose more: 0.22% of reactions against 0.07%. None of the models "
        f"makes ATP from nothing. Time for the 40 genomes: {sec['fast']:,} s, or "
        f"{sec['fast_other_run']:,} s in another run, against {sec['full']:,} s; the server is shared, "
        "so this is rough. "
        "The other three bars count only genes a route was given or matched, so they leave out genes not "
        "called and are not strictly comparable with the first two. BV-BRC against itself: identical "
        "proteins in other genomes, annotated at different times, carry the identical name "
        f"{p(u['self'])} of the time ({u['self_n']} proteins). RASTtk run locally in an offline "
        "container on poplar (image kbase/rast_base:1.9.1), from proteins: "
        f"{row('Local, proteins')}; from contigs, on matched genes: {row('Local, contigs')}. The "
        f"fast route as first set up, on BV-BRC's own proteins: {row('SEED proteins, as piloted')}. "
        "Its blanks came from two gaps on our side: the missing k-mer step and a placeholder organism "
        "name. The similarity step opens the protein database of the genus in the organism's name and "
        "searches nothing without one. Sending the real name cut the blanks from "
        f"{f['blanks'][0]:,} to {f['blanks'][1]} of {f['blanks'][2]:,} named genes. "
        "For most new genomes the name will help little: the server has a database for the genus of "
        f"only {100 * db['gtdb']:.0f}% of GTDB r232's species representatives, "
        f"{100 * db['salterns']:.0f}% of 1,324 salterns MAGs and {100 * db['grow']:.0f}% of 2,202 GROW "
        "MAGs, and for no archaeal genus. A change that makes ModelSEEDpy's client send the name and "
        "run the k-mer step was submitted on 2026-12-22 (cshenry/ModelSEEDpy #119, open). "
        f"Gene families: on matched genes the full pipeline gives {p(full['exact'])} identical names "
        f"and BV-BRC's own family for {p(u['pgfam_B1']['same'])}, a different one for "
        f"{100 * u['pgfam_B1']['different']:.3f}% and none for {p(u['pgfam_B1']['none'])}. Families are "
        "placed by a remote BV-BRC server; the local install returns none. A vote on function strings "
        "would not need them. "
        "Limits: the 40 genomes are already in BV-BRC, so agreement shows that the route reproduces "
        "BV-BRC, not that the names are right, and no genome from outside BV-BRC has gone through the "
        "whole path; the routes marked * were run after the pilot's results were known; how closely an "
        "outside source must agree is undecided, so nothing here has entered PrGR. Annotation ran on "
        "the SEED server and on CPUs; no step has a GPU path. "
        f"Sources: {f['source']}; {u['source']}."))
    return s


def s16m_rast_table(prs, D):
    """An existing RAST annotation of GTDB proteins, read by exact sequence, against BV-BRC's."""
    u = D["upd"]["rast_table"]
    A, B = u["pilot"], u["further"]
    nb, R = u["blanks"], u["routes"]
    named = {k: v["exact"] + v["other"] for k, v in R.items()}
    if not (min(A["identical_when_named"], B["identical_when_named"]) > 0.999
            and 0.03 < B["blank"] < A["blank"] < 0.0449 and named["A1"] == 0
            and named["A3"] < named["A3n"]):
        raise SystemExit("s16m_rast_table: the comparison with BV-BRC changed")
    s = blank(prs)
    title(s, "An existing annotation matches, but 3–4% is blank",
          sub="Could we read an existing RAST annotation of GTDB proteins instead of annotating again?")
    status_chip(s, "NOT ADOPTED · PASS BAR NOT SET")
    method_flow(s, [
        (f"{A['genomes']} + {B['genomes']:,} BV-BRC genomes", "pilot genomes + further ones"),
        ("Look up every protein", "exact sequence only"),
        ("Compare with BV-BRC", "same name, blank, or another name")])
    rowsx = [("SEED, first setup:\nthe same as the table", "A1"),
             ("+ a k-mer step *", "A3"), ("+ the organism's name *", "A3n")]
    parts = [(lab, R[k]["exact"] / nb, R[k]["other"] / nb, 1 - named[k] / nb) for lab, k in rowsx]
    cd = CategoryChartData()
    cd.categories = [p[0] for p in parts][::-1]
    for i, name in enumerate(("BV-BRC's exact name", "Another name", "Still blank")):
        cd.add_series(name, [p[i + 1] for p in parts][::-1], number_format='0%;;""')
    gf = s.shapes.add_chart(XL_CHART_TYPE.BAR_STACKED_100, Inches(M - 0.1), Inches(BODY_TOP + 0.95),
                            Inches(8.6), Inches(3.85), cd)
    ch = gf.chart
    style_chart(ch, legend=True, size=13)
    ch.plots[0].gap_width, ch.plots[0].overlap = 50, 100
    ch.value_axis.visible = False
    ch.value_axis.has_major_gridlines = False
    ch.category_axis.tick_labels.font.size = Pt(13)
    ch.category_axis.tick_labels.font.color.rgb = INK
    ch.category_axis.format.line.fill.background()
    for i, (sr, col, txt) in enumerate(zip(ch.series, (TEAL, RGBColor(0x8F, 0xD3, 0xC9), AMBER),
                                           (WHITE, INK, INK)), 1):
        series_color(sr, col)
        for k, p in enumerate(parts[::-1]):
            if p[i] < 0.03:                     # an absent segment has no label
                continue
            dl = sr.points[k].data_label
            dl.has_text_frame = True
            dl.text_frame.text = f"{100 * p[i]:.0f}%"
            fr = dl.text_frame.paragraphs[0].runs[0].font
            fr.size, fr.bold, fr.name, fr.color.rgb = Pt(14), True, BODY, txt
            dl.position = XL_LABEL_POSITION.CENTER
    chart_title(ch, f"What three SEED routes return for the table's {nb:,} blanks (pilot genomes)")
    x2 = 9.35
    w2 = W - M - x2
    p1 = lambda v, d=1: f"{rd(round(100 * v, 6), d)}%"                                             # noqa: E731
    stat(s, x2, BODY_TOP + 1.05, w2, "> 99.9%",
         "identical names, letter for letter, where the table and BV-BRC both name the gene", h=1.5)
    stat(s, x2, BODY_TOP + 2.8, w2, f"{p1(A['blank'])} · {p1(B['blank'])}",
         "of BV-BRC's named genes are blank in the table (pilot · further genomes)", color=AMBER_TXT,
         h=1.5)
    tf = takeaway(s, f"Given the organism's name, SEED fills {100 * named['A3n'] / nb:.0f}% of the "
                     "blanks", M, BODY_TOP + 4.87, W - 2 * M, h=0.45)
    tf.paragraphs[0].alignment = PP_ALIGN.CENTER
    footer(s, "* run after the pilot's results were known · agreement measures reproducibility, not "
              "accuracy · funcvote_rast/VAULT_SAMPLE_RESULT.md")
    same, held = u["same_as_A1"]
    far = lambda k: f"{100 * named[k] / nb:.0f}% ({100 * R[k]['exact'] / nb:.0f}% with BV-BRC's exact name)"   # noqa: E731
    notes(s, (
        "Many GTDB genomes have no BV-BRC annotation. The previous slide annotates genomes again; "
        "this one asks whether an annotation that already exists could be read instead. The source "
        "is an existing RAST annotation of GTDB proteins, not yet published: a table of about 1.48 "
        "billion proteins, one row per protein, found by the protein's sequence. "
        "Method, scope written before any lookup (2026-12-22): every protein of the previous "
        f"slide's {A['genomes']} pilot genomes and of {B['genomes']:,} further BV-BRC genomes "
        "(fetched for the borrowing test on the next slide; none is a pilot genome) was looked up "
        "by exact sequence, without alignment. For each gene that BV-BRC names and the table holds, "
        "the two function names were compared with the pilot's definitions: the identical name, a "
        "blank, another name, and whether both give the same template reactions. No pass bar was "
        "set. "
        f"Coverage: {p1(A['coverage'], 0)} (pilot) and {p1(B['coverage'], 0)} (further genomes) of "
        "the genes BV-BRC names are in the table. "
        f"Agreement, over {A['named']:,} and {B['named']:,} of them: identical name "
        f"{p1(A['exact'])} and {p1(B['exact'])}; blank {p1(A['blank'])} and {p1(B['blank'])}; "
        f"another name {p1((1 - A['identical_when_named']) * (1 - A['blank']), 2)} and "
        f"{p1((1 - B['identical_when_named']) * (1 - B['blank']), 2)}. Where both name the gene, "
        f"the names are identical {p1(A['identical_when_named'], 2)} and "
        f"{p1(B['identical_when_named'], 2)} of the time. Genes that BV-BRC calls hypothetical are "
        "not in these counts; the table names none of them in the pilot and "
        f"{p1(B['hypothetical_named'])} in the further genomes. Metabolic genes give the same reactions "
        f"in {p1(A['rxn_metabolic'])} and {p1(B['rxn_metabolic'])}. By genome, the median is "
        f"{p1(A['genome_exact']['median'])} and {p1(B['genome_exact']['median'])} identical, the "
        f"worst {p1(A['genome_exact']['min'])} and {p1(B['genome_exact']['min'])}; these leave out "
        f"{A['genomes'] - A['genomes_scored']} genomes in each set with fewer than 50 named genes in "
        "the table. "
        "Where the blanks come from: the table is what SEED's protein route returned in our first "
        f"setup, the same answer for {same:,} of the {held:,} pilot proteins it holds. That route "
        "lacks one k-mer step and ran without the organism's name. The chart takes the "
        f"{nb:,} pilot genes that are blank in the table and asks what the other two routes return: "
        f"with the k-mer step, {far('A3')} get a name; with the organism's name as well, "
        f"{far('A3n')}. On the genes the table does name, all three routes agree with it, so "
        "filling the blanks would change nothing else. Eight of the 40 genomes hold "
        f"{100 * u['blank_share_top8']:.0f}% of the blanks. "
        "What it means for PrGR: used as it is, the table would lose about 3 to 4% of the named "
        "genes and about 2% of the metabolic ones. The suggested use is to take its names and send "
        "only the blank proteins through SEED, with the organism's name. "
        "Limits: every genome tested is one BV-BRC holds, so this measures reproducibility, not "
        "accuracy, and genomes found only in GTDB have nothing to compare with. Matching is by exact "
        "sequence, so a protein called one residue longer or shorter counts as missing. Only "
        "function names were read, so it could feed a vote on function strings (decided on 2026-12-23, "
        "the function-string slide of the vote's section), not today's vote on gene families. The routes marked * were run after the pilot's results were "
        "known. "
        "Status: not adopted; how closely a source outside BV-BRC must agree is undecided. CPU only: "
        "one read of the table and string comparisons, which have no GPU path. "
        f"Sources: {u['source']}."))
    return s


def s16k_borrow(prs, D):
    """Borrowing a gene's annotation from a relative: how often it is the same gene."""
    u = D["upd"]["borrow"]
    A = u["arms"]
    order = (("species", "Same species"), ("family", "Same family, other genus"),
             ("genus", "Same genus, other species"))
    if not (A["species"]["lo"] >= 0.99 and A["all"]["lo"] >= 0.99 and A["genus"]["hi"] < 0.99
            and A["family"]["hi"] < 0.99):
        raise SystemExit("s16k_borrow: the 99% verdicts changed")
    s = blank(prs)
    title(s, "Borrow genes within a species, not across a genus",
          sub="Without BV-BRC annotation, a genome could copy it from a relative")
    status_chip(s, "DECIDED 22 DEC · BACKUP ROUTE ONLY")
    method_flow(s, [
        ("Hide the annotation", "60 BV-BRC genomes"),
        ("Match to relatives", "best hit in both directions"),
        ("Copy and compare", "cutoffs from 30, read on the other 30")])
    box = (M - 0.1, BODY_TOP + 0.95, 8.6, 4.35)
    ch = hbar(s, *box, [f"{lab}: {100 * (1 - A[k]['agree']):.1f}%" for k, lab in order],
              [100 * (1 - A[k]["agree"]) for k, _ in order],
              colors=[TEAL, AMBER, AMBER], fmt='0.0"%"', vmin=0, vmax=5.2, gap=70, cat_size=14)
    threshold_line(s, box, pin_plot(ch, 0.36, 0.2, 0.61, 0.76), 0, 5.2, 1, "1%: the bar",
                   color=INK, text_color=INK)
    sr = ch.series[0]
    est = [100 * (1 - A[k]["agree"]) for k, _ in order][::-1]
    lo = [100 * (1 - A[k]["hi"]) for k, _ in order][::-1]
    hi = [100 * (1 - A[k]["lo"]) for k, _ in order][::-1]
    add_error_bars(sr, [h - e for h, e in zip(hi, est)], [e - b for e, b in zip(est, lo)])
    no_labels(sr)
    chart_title(ch, "Borrowed genes whose copied family is wrong or missing")
    x2 = 9.35
    w2 = W - M - x2
    stat(s, x2, BODY_TOP + 1.1, w2, f"{u['draft_jac']:.1%}",
         "of reactions shared with the genome's own model: short of 99%", color=AMBER_TXT, h=1.5)
    stat(s, x2, BODY_TOP + 2.85, w2,
         f"{u['reach']['mag_too_few_relatives']} of {u['reach']['mag_tried']}",
         "metagenome genomes screened had too few usable relatives", color=AMBER_TXT, h=1.5)
    footer(s, f"Gate: identity ≥ {u['gate'][0]}%, coverage ≥ {u['gate'][1]}% · {u['genes']:,} "
              "genes of 30 test genomes · whiskers: 95% CI")
    f = lambda k: (f"{rd(100 * A[k]['agree'], 2)}% (95% CI {100 * A[k]['lo']:.2f} to "         # noqa: E731
                   f"{100 * A[k]['hi']:.2f}; {A[k]['den']:,} of the {A[k]['borrowed']:,} genes "
                   "borrowed)")
    lost, tot = u["lost_rxn"]
    notes(s, (
        "The rule set for borrowing is that it must be the same gene and equally usable. This "
        "test measures both. Method, frozen before any data were fetched (2026-12-21): take 60 "
        "genomes that BV-BRC has annotated (30 from metagenomes, 30 isolates, one per genus), "
        "hide that annotation, call their genes again with pyrodigal 3.7.1, and match each "
        "protein to the BV-BRC proteins of its relatives: up to 3 genomes of the same species, 3 "
        "of the same genus and 2 of the same family, never the genome itself or its assembly. "
        "Matching is Smith-Waterman on the GPU, and a match must be the best hit in both "
        "directions. The matched gene's family (PGFam) and function name are copied and compared "
        "with what BV-BRC wrote. The cutoffs were chosen on 30 genomes and read once on the other "
        f"30: identity at least {u['gate'][0]}% and coverage at least {u['gate'][1]}% of both "
        "proteins. The bar for 'same gene' is 99% agreement on the family; intervals come from "
        "2,000 bootstrap draws over genomes. The percentage is taken over the borrowed genes to "
        "which BV-BRC itself gives a family (the first count below, of all genes borrowed). "
        f"Same gene. Same species: {f('species')}: proven. All relatives together, where 98% of "
        f"the borrowed genes come from the same species: {f('all')}: proven. Same genus, other "
        f"species: {f('genus')}: not "
        f"proven. Same family, other genera: {f('family')}: not proven. The bars show the "
        "complement: a different family (0.2% of the borrowed genes for the same species) or none, "
        "because the relative's gene has none. A stricter count, which also calls it a miss when a "
        "family is copied to a gene that BV-BRC left blank, gives "
        f"{rd(100 * A['species']['strict'], 2)}% for the same species and "
        f"{rd(100 * A['all']['strict'], 2)}% for all relatives, just under the bar; identical "
        "proteins reach 99.91% on that count. Function names agree in 98.5% of same-species cases. "
        "Equally usable: not quite. The borrowed genome shares a median of "
        f"{u['draft_jac']:.1%} of its draft reactions with the genome's own annotation "
        f"({u['models_ge99'][0]} of {u['models_ge99'][1]} genomes reach the 99% proposed for this "
        f"part), and {lost} of {tot:,} reactions are lost ({lost / tot:.1%}). Growth on the "
        "Biolog media is the same in the median genome. What costs is genes that cannot be "
        "borrowed, 15% of them, not genes borrowed wrongly (0.17% of all genes): 71% of the lost "
        "reactions are matches rejected on coverage or identity. "
        f"Reach: of {u['reach']['mag_tried']} metagenome-derived genomes tried, "
        f"{u['reach']['mag_too_few_relatives']} had too few usable relatives and "
        f"{u['reach']['mag_too_few_pgfams']} too few families of their own to test. "
        "Limits: 30 test genomes, all with same-species relatives in BV-BRC, which many genomes "
        "lack. The vote was also re-run with borrowed genomes and barely moved, but that test is "
        "weak, because a swapped genome held a median of 0.9% of the vote. The models use "
        "ModelSEEDpy c2e31a0 on both sides; that version's gapfill screen was off (see the slide on "
        "the gapfill screen), and both sides were built from whole names that list several functions, "
        "so the growth comparison is provisional. "
        "Decision (Andrew, 2026-12-22): borrowing is only a backup to annotation by the SEED server "
        "(two slides back), which needs no relatives and agrees better, and only for close matches "
        "within the same species, at the tested gate of 80% identity and 70% coverage; relatives of "
        "the same genus or family are not used. It is being implemented, so it is not in PrGR yet, "
        "and how closely SEED's own annotation must agree is still open. "
        "Protein matching ran on FM's GPU; gene calling, the vote and 180 metabolic models on "
        f"CPU. Source: {u['source']}."))
    return s


def s16l_string_vote(prs, D):
    """The vote on function strings against the vote on gene families: gene content (the full
    comparison; its models and flux are s16n_string_models)."""
    u = D["upd"]["strings"]
    C = u["content"]
    lo, hi = u["gain_no_additions_ci"]
    bars = [("EC numbers", C["ec_own"]["mean"], C["ec_own"]["ci"], TEAL),
            ("Model reactions", C["reactions"]["mean"], C["reactions"]["ci"], TEAL),
            ("Named functions", C["functions"]["mean"], C["functions"]["ci"], TEAL),
            ("EC, truth read\nfrom families", C["ec_family"]["mean"], C["ec_family"]["ci"], SEAFOAM),
            ("the same, without\nunvoted additions", u["gain_no_additions"], (lo, hi),
             RGBColor(0xA7, 0xB8, 0xBC))]
    if min(b[2][0] for b in bars) <= 0 or not lo < u["gain_no_additions"] < hi:
        raise SystemExit("s16l_string_vote: a gain is no longer clear of zero")
    if [b[0] for b in bars if b[1] >= 0.02] != ["Named functions"]:
        raise SystemExit("s16l_string_vote: which gain reaches 0.02 changed")
    s = blank(prs)
    title(s, "The vote counts function strings, not families",
          sub="A function string: a gene's annotated function, such as “Riboflavin kinase”")
    status_chip(s, "DECIDED 23 DEC · DEFAULT SINCE 30 DEC")
    method_flow(s, [
        (f"{u['cells']:,} unseen cases", "genus held out"),
        ("Same relatives, weights, cut", "count families, or function strings"),
        ("Score both", "truth: the organism's own strings")])
    box = (M, BODY_TOP + 0.95, 8.5, 4.35)
    ch = vbar(s, *box, [f"{b[0]}\n{sg(b[1])}" for b in bars], [("Gain", [b[1] for b in bars])],
              fmt="+0.000", vmin=0, vmax=0.024, gap=70, colors=[b[3] for b in bars], cat_size=13)
    threshold_line(s, box, pin_plot(ch, 0.03, 0.13, 0.94, 0.63), 0, 0.024, 0.02,
                   "0.02: what counts", horizontal=True)
    sr = ch.series[0]
    add_error_bars(sr, [b[2][1] - b[1] for b in bars], [b[1] - b[2][0] for b in bars])
    no_labels(sr)
    chart_title(ch, "Gain in F1 over the vote on gene families (95% CI)")
    x2 = 9.35
    w2 = W - M - x2
    few, many = (u["thirds"][k]["mean"] for k in ("few_families", "many_families"))
    stat(s, x2, BODY_TOP + 1.1, w2, f"{sg(few)} / {sg(many)}",
         "EC gain where few / many genes have a family", color=TEAL, h=1.5)
    stat(s, x2, BODY_TOP + 2.85, w2, "Not tested",
         "genomes BV-BRC never annotated: the main reason to switch", color=AMBER_TXT, h=1.5)
    footer(s, "The family vote also adds, unvoted, functions that have no family; the string vote adds "
              "none · funcvote_rast/FV_FULL_RESULT.md")
    g = lambda k: (f"{rd(C[k]['families'])} to {rd(C[k]['strings'])}, {sg(C[k]['mean'])} "         # noqa: E731
                   f"({rd(C[k]['ci'][0])} to {rd(C[k]['ci'][1])})")
    pl = u["content_pilot"]
    v = u["vs_picrust2"]
    pr = u["precision_recall"]
    notes(s, (
        "What the relatives vote on. Today they vote on gene families (PGFams), which only BV-BRC's own "
        "server assigns. A function string is the annotated function of a gene, which other annotation "
        "sources also give. This is the full comparison of 2026-12-22 that a pilot had prepared; "
        "it has no pass mark. "
        "Method: three votes share the relatives, the identity weights and the 0.5 threshold and "
        "differ in what they count. The function-string vote counts single functions: a string that "
        "names several is cut into its parts, matched on letters and digits alone. A second "
        "difference is disclosed in the footer: the launched family vote also adds, without a vote, "
        "the functions that the selected genomes carry only on genes without a family. The string "
        "vote adds nothing unvoted. "
        f"Scored on all {u['cells'] + u['pilot_cells']:,} answered cases of the controlled benchmark, "
        f"the query's genus held out. The slide shows the {u['cells']:,} cases of {u['groups']:,} "
        "groups that the pilot had not used; the scripts were frozen before those were scored. "
        "Truth: the organism's own function strings, which favor the string vote, and as a check "
        "the benchmark's EC sets read from gene families, which favor the family vote. Intervals: "
        "bootstrap over holdout groups, 2,000 draws. "
        f"Results, families to strings. EC numbers: {g('ec_own')}. Model reactions: {g('reactions')}. "
        f"Named functions: {g('functions')}. EC numbers with the family-based truth: {g('ec_family')}. "
        "Only the gain in named functions reaches 0.02, the smallest change this benchmark counts as "
        "meaningful. The first three gains are larger than those of the extensions two slides back (at "
        "most 0.006), which keep families as the unit and change the weights, or add a vote on reactions. In EC numbers most of the gain is recall "
        f"({rd(pr['pgfam']['recall'])} to {rd(pr['role']['recall'])}); precision stays at "
        f"{rd(pr['role']['precision'], 2)}. "
        "The unvoted additions matter for how to read this. The family-based truth cannot count a "
        "function without a family, so the additions only hurt the family vote there: against the "
        "family vote as benchmarked, without them, the gain is "
        f"{rd(u['gain_no_additions'])} ({lo} to {hi}), the last bar. On the organism's own strings it is the "
        f"other way round: the additions help the family vote by {u['additions_own_key']} (pilot groups), so "
        "the first three bars are against its better form. "
        "The gain holds in all eight 16S regions, for near and distant relatives and with every "
        "group weighted equally, and it is largest where families are sparse (first card: thirds of "
        "the cases). Splitting the strings accounts for "
        f"{u['split_share']:.4f} of the EC gain. The pilot groups give nearly the same: "
        f"{sg(pl['ec_own']['mean'])} EC, {sg(pl['reactions']['mean'])} reactions. "
        f"Against PICRUSt2, on the same cases and the family-based truth, the string vote is level "
        f"({sg(v['mean'], 4)}, {sg(v['ci'][0], 4)} to {sg(v['ci'][1], 4)}), or "
        f"{rd(abs(u['vs_picrust2_groups']))} behind with every group weighted equally; abstention is "
        "unchanged, so PICRUSt2 keeps its lead over all queries. "
        "Decision (Andrew, 2026-12-23): function strings replace gene families in PrGR's vote. The "
        "code's default vote counts single functions since 2026-12-30 (commit d68b133). Both deployments were rebuilt with the function-string "
        "vote on 24 December, with the domain filter of the next slide; the codiffusion build is in "
        "KBase since 25 December, and the EmilyKin build is not uploaded yet, so EmilyKin still "
        "carries the family vote there. "
        "Not tested: every genome of the benchmark is BV-BRC's, so nothing here measures votes from "
        "genomes BV-BRC never annotated, the main argument for the switch. Function-based E3 "
        f"probabilities scored better than family-based ones on the pilot cases (Brier {u['brier'][0]:.3f} "
        f"against {u['brier'][1]:.3f}), but no model has used them. Models and flux are on a later "
        "slide, in the Flux section. CPU only: counting votes has no GPU version here. "
        f"Source: {u['source']}."))
    return s


def s16o_domain_filter(prs, D):
    """The species-count domain filter on the controlled benchmark: it removes nearly every bacterial
    answer holding a genome of the wrong domain, not the archaeal ones, and population gene content
    does not move (pre-declared outcome: harm); the deployments keep it on (decided 2026-12-28) and it is to become
    the package's default (decided 2026-12-30)."""
    f = D["dfv"]
    dom, pop, mt, ps = f["domain"], f["population"], f["matched"], f["posthoc_split"]
    rg = f["posthoc_removed_genome"]
    B, A = dom["Bacteria"], dom["Archaea"]
    fix, abst = ps["Bacteria"]["fixed_answered_right"], ps["Bacteria"]["fixed_by_abstention"]
    pa, pr = pop["all"]["pgfam"], pop["all"]["role"]
    arg, brg, wbs = rg["archaeal_ec"], rg["bacterial_ec"], rg["wrong_both_sources"]
    for ok, claim in (
            (f["outcome"] == f["outcome_d200"] == "harm" and not f["default_changes"],
             "the pre-declared outcome is harm at both depths and the default stays off"),
            (B["wrong"]["with"] < B["wrong"]["without"] and B["harms"] == 0,
             "bacterial wrong-domain answers fall with no rank-1 harm"),
            (A["wrong"]["with"] >= A["wrong"]["without"], "archaeal wrong-domain answers do not fall"),
            (all(c["ci"][0] < 0 < c["ci"][1] for c in (pa, pr)),
             "gene content changes by no measurable amount in either arm"),
            (fix["pgfam"]["with"] > fix["pgfam"]["without"] and abst["pgfam"]["with"] == 0,
             "corrected cells gain where they answer and score 0 where they abstain"),
            (fix["wrong_vote_weight"]["mean"] < 0.5 and abst["wrong_vote_weight"]["mean"] == 1,
             "the wrong domain held under half the vote in cells that still answer, all of it in those that abstain"),
            (arg["pgfam"]["answered_with"] > arg["pgfam"]["answered_without"]
             and brg["pgfam"]["answered_with"] < brg["pgfam"]["answered_without"],
             "removing archaeal gene content gains, removing a mislabeled bacterium does not")):
        if not ok:
            raise SystemExit("s16o_domain_filter: no longer true: " + claim)
    s = blank(prs)
    title(s, "The domain filter fixes taxonomy, not gene content",
          sub="Each 16S keeps only the hits of the domain with more species among them")
    status_chip(s, "DEPLOYMENTS: ON · DEFAULT DECIDED 30 DEC")
    method_flow(s, [
        (f"{f['cells']:,} cases", "genus held out"),
        ("Without vs with the filter", "same 100-hit records"),
        ("Score domain and genes", "rule fixed in advance")])
    box = (M, BODY_TOP + 0.95, 8.5, 4.35)
    ch = vbar(s, *box, ["Bacteria", "Archaea"],
              [("Without filter", [B["wrong"]["without"], A["wrong"]["without"]]),
               ("With filter", [B["wrong"]["with"], A["wrong"]["with"]])],
              fmt="0", vmin=0, vmax=280, gap=80, colors=[MUTED, TEAL], cat_size=14)
    chart_title(ch, "Answers holding a genome of the wrong domain (cells)")
    x2 = 9.35
    w2 = W - M - x2
    stat(s, x2, BODY_TOP + 1.0, w2, sg(pa["mean"], 5),
         "change in EC F1, all cases: none measurable", color=MUTED, h=1.4)
    stat(s, x2, BODY_TOP + 2.55, w2, f"{sg(fix['pgfam']['with'] - fix['pgfam']['without'])} / "
                                     f"{sg(-abst['pgfam']['without'])}",
         f"EC F1 of corrected answers: {fix['cells']} now right / {abst['cells']} now abstain", h=1.4)
    ac = f["archaea_cause"]
    stat(s, x2, BODY_TOP + 4.1, w2, f"{ac['mismatched_archaeal_genomes']} of {ac['archaeal_genomes']:,}",
         "archaeal-labeled genomes with a bacterial-like 16S", color=AMBER_TXT, h=1.2)
    footer(s, "Wrong domain: at least one selected genome of the other domain · middle and last cards "
              f"post hoc · {f['source']}; post-hoc splits: presentations/domain_filter_constants.py")
    g = lambda c: f"{sg(c['mean'], 5)} ({sg(c['ci'][0], 5)} to {sg(c['ci'][1], 5)})"  # noqa: E731
    lo = min(pop["Archaea"][a]["ci"][0] for a in ("pgfam", "role"))
    notes(s, (
        "What the domain filter does. For each 16S query it counts the distinct NCBI species of each "
        "domain among the hits and drops the hits of the domain with fewer species, before selection, "
        "the vote, its pricing and abstention; equal counts drop nothing. A species count, not a "
        "weighted vote, because one contaminated genome with a near-perfect match can outweigh dozens "
        "of true relatives. It is an option on a development branch of the code, not yet in the "
        "release. The function-string builds of both deployments use it (approved 24 December). "
        "Andrew then asked for it to be scored on the benchmark and made the default only if it "
        "outperformed. "
        f"Method: the controlled benchmark, the query's genus held out of one shared reference, all "
        f"{f['cells']:,} cases ({f['queries']:,} sequences, {f['groups']:,} holdout groups), each record "
        "cut to its first 100 hits; both conditions recomputed from the same records, and the run "
        "without the filter reproduces the stored benchmark in every case. Gene content: the family "
        "vote (the package default) and the function-string vote (the deployed form), EC F1 against "
        "the benchmark's family-derived key, an abstention scoring 0; intervals: bootstrap over "
        "holdout groups, 2,000 draws. "
        "The rule, written on 24 December before any F1 was computed: the default changes only if EC F1 "
        "rises with an interval clear of 0 in both votes (R1), the interval's lower bound stays at or "
        "above -0.005 in each domain and vote (R2), and in each domain fewer answers hold a "
        "wrong-domain genome and more queries lose a wrong-domain best hit than a right-domain one (R3). "
        "A failure of R2 or R3 is named harm; a failure of R1 alone, no measurable gain in gene content. "
        f"Taxonomy, the chart: answers holding a genome of the wrong domain fall from "
        f"{f['wrong_all']['without']} to {f['wrong_all']['with']}; in Bacteria from "
        f"{B['wrong']['without']} to {B['wrong']['with']}, with {B['corrections']} wrong-domain best "
        f"hits removed and {B['harms']} right-domain ones; in Archaea they rise from "
        f"{A['wrong']['without']} to {A['wrong']['with']} (most stay wrong, a few leave by abstaining, "
        f"a few enter), with {A['corrections']} wrong-domain best hits removed and {A['harms']} "
        "right-domain ones: that part of R3 holds there, the cell count fails it. "
        f"Genes, the first card: EC F1 changes by {g(pa)} with the family vote and {g(pr)} with the "
        f"function-string vote, so R1 fails; Archaea lose {rd(-pop['Archaea']['pgfam']['mean'], 4)} "
        f"with an interval wholly below 0 but no lower than {sg(lo, 5)}, so R2 holds. Verdict under "
        "the rule: harm, through R3 in Archaea, so the test gave no reason to make the filter the default. Andrew kept it on in both "
        "deployments (28 December) and decided on 30 December to make it the package's default (the chip); that change is not in the main "
        "code yet. "
        "200 hits give the same outcome, but by construction: the selections are identical. The label "
        f"is fragile: all newly wrong archaeal answers belong to {ac['fragile_genomes']} "
        "archaeal-labeled genomes whose own 16S, the query, is bacterial-like, and without either the "
        "outcome would read no measurable gain. "
        "Why taxonomy and genes part, the middle card, computed after the verdict: of the "
        f"{fix['cells'] + abst['cells']} bacterial answers whose wrong-domain genome the filter removes, "
        f"{fix['cells']} now answer with a right-domain genome and their EC F1 rises from "
        f"{rd(fix['pgfam']['without'])} to {rd(fix['pgfam']['with'])}; {abst['cells']} now abstain and "
        f"lose the {rd(abst['pgfam']['without'])} they had. Summed over cases the two nearly cancel. "
        f"The {fix['cells']} kept most of their credit because the vote, not the selected genome "
        f"alone, sets the gene content: wrong-domain relatives held a mean "
        f"{rd(fix['wrong_vote_weight']['mean'], 2)} of their vote weight. The {abst['cells']} had no "
        f"right-domain relative in the vote and still scored {rd(abst['pgfam']['without'])}: "
        f"{brg['abstained']} of them held a likely mislabeled bacterium "
        f"({rd(brg['pgfam']['abstained_without'])}), and the other {arg['abstained']}, holding archaeal "
        f"gene content, scored {rd(arg['pgfam']['abstained_without'])}, as many EC numbers are shared "
        "across the domains. Both are readings of the data, not tested causes. "
        f"The removed genomes are the faulty ones of the last card: in {rg['cells_removing_flagged_16s']} "
        f"of the {rg['cells']} cases the removed genome carries a bacterial-like 16S. Where its EC "
        f"numbers are archaeal ({arg['cells']} cases), the answers that remain rise from "
        f"{rd(arg['pgfam']['answered_without'])} to {rd(arg['pgfam']['answered_with'])}; where they are "
        f"bacterial ({brg['cells']} cases, a mislabeled bacterium), the filter corrects only a label "
        f"and the answers fall from {rd(brg['pgfam']['answered_without'])} to "
        f"{rd(brg['pgfam']['answered_with'])}. Where both conditions answer ({mt['cells']:,} cases) "
        f"the filter gains {sg(mt['pgfam']['mean'], 4)}, far below what counts, and the "
        f"{mt['newly_abstained']} cases that newly abstain take it back. "
        "Archaea, the last card, also post hoc: most wrong-domain answers there are wrong with or "
        f"without the filter. {ac['mismatched_archaeal_genomes']} of the panel's "
        f"{ac['archaeal_genomes']:,} archaeal-labeled genomes carry a bacterial-like 16S (one "
        f"exhaustive search). Of the {wbs['genomes']} genomes whose cases are wrong in both conditions, "
        f"{wbs['flagged_16s']} carry one: {wbs['flagged_archaeal_ec']} have archaeal EC content, so "
        f"their 16S is likely a contaminant, and {wbs['flagged_bacterial_ec']} bacterial, so their "
        f"label is likely wrong; the other {wbs['unflagged']} has an archaeal 16S. The filter follows "
        f"the 16S. {round(100 * ac['abstain_share_of_loss'])}% of the small archaeal loss comes from "
        "five cases that drop a bacterial genome carrying an archaeal-like 16S and then fall below the "
        "family floor, four of them because the genus hold-out removed the closer archaeal relative. "
        "Deployments, real data with no gene-content truth: a check against the projects' own 16S "
        "classification (also a sequence classifier, so agreement is not truth) found every harm route "
        "negligible in both, and in one of them the larger change ran in the correction direction: "
        "ASVs that the classification places in one domain no longer hold a genome of the other. "
        "The rule decided only the default. The test's report recommended keeping the filter in the "
        "deployments (no gene change on the benchmark, bacterial wrong-domain answers "
        f"{B['wrong']['without']} to {B['wrong']['with']}, harm routes negligible), and on 28 December Andrew decided to keep it on in both; one of the two "
        "builds is not yet uploaded. "
        "CPU only: selection and set arithmetic have no GPU path. "
        f"Source: {f['source']} (pre-declared in PREDECLARE.md); post-hoc splits: "
        "presentations/domain_filter_constants.py."))
    return s


def s16n_string_models(prs, D):
    """The vote on function strings against the vote on gene families: models and flux."""
    from pptx.enum.chart import XL_TICK_LABEL_POSITION
    u = D["upd"]["strings"]
    X, F, mv = u["models"], u["flux"], u["organisms_move"]
    if u["models_passed"] != u["models_built"] or u["models_atp"]:
        raise SystemExit("s16n_string_models: a model no longer passes the gates")
    if not F["flux"]["ci"][0] < 0 < F["flux"]["ci"][1]:
        raise SystemExit("s16n_string_models: the flux test is no longer undecided")
    reads = (("flux_glc_internal", "Glucose fluxes"), ("biolog_jaccard", "Growth on Biolog media"),
             ("rxn_jaccard_gene", "Reactions with a gene"))
    inputs = (("fl", "Full", TEAL), ("v4", "V4", SEAFOAM))
    bars = [(k, m, X[f"{k}|{m}"], col) for k, _ in reads for m, _, col in inputs]
    s = blank(prs)
    title(s, "Function strings bring models slightly closer to truth",
          sub="Both faults repaired: does the better gene content reach the simulation?")
    status_chip(s, "DECIDED 23 DEC · DEFAULT SINCE 30 DEC")
    method_flow(s, [
        (f"{X['flux_glc_internal|fl']['n']} organisms", "full-length and V4 16S, source removed"),
        ("One model per vote", "families, or function strings"),
        ("Compare with its own model", "1 = identical; paired")])
    box = (M, BODY_TOP + 0.95, 8.5, 4.35)
    ch = vbar(s, *box, [f"{i}" for i in range(len(bars))], [("Change", [b[2]["mean"] for b in bars])],
              fmt="+0.000", vmin=-0.01, vmax=0.075, gap=60, colors=[b[3] for b in bars], cat_size=13)
    cd = CategoryChartData(number_format="+0.000")
    for k, lab in reads:
        grp = cd.add_category(lab)
        for m, name, _ in inputs:
            grp.add_sub_category(f"{name}: {sg(X[f'{k}|{m}']['mean'])}")
    cd.add_series("Change", [b[2]["mean"] for b in bars], number_format="+0.000")
    ch.replace_data(cd)
    ch.category_axis.tick_label_position = XL_TICK_LABEL_POSITION.LOW
    sr = ch.series[0]
    sr.invert_if_negative = False
    add_error_bars(sr, [b[2]["ci"][1] - b[2]["mean"] for b in bars],
                   [b[2]["mean"] - b[2]["ci"][0] for b in bars])
    no_labels(sr)
    chart_title(ch, "Change in agreement: function strings minus families (95% CI)")
    x2 = 9.35
    w2 = W - M - x2
    arrow_value(stat(s, x2, BODY_TOP + 1.0, w2,
                     f"{100 * F['flux']['families']:.1f}% → {100 * F['flux']['strings']:.1f}%",
                     "of flux on reactions the organism lacks: no measurable change", color=MUTED,
                     h=1.4))
    stat(s, x2, BODY_TOP + 2.55, w2, f"{sg(100 * F['recovered']['diff'], 1)} points",
         "more of its own reactions recovered", h=1.3)
    stat(s, x2, BODY_TOP + 4.0, w2, f"{mv['fl']['up']} vs {mv['fl']['down']}",
         "organisms better vs worse on glucose (Full)", color=AMBER_TXT, h=1.3)
    footer(s, "Full: full-length 16S · both model faults repaired, so not comparable with the earlier "
              "model slides · funcvote_rast/FV_FULL_RESULT.md")
    def x(k, m, d=3):
        v = X[f"{k}|{m}"]
        return (f"{rd(v['families'], d)} to {rd(v['strings'], d)}, {sg(v['mean'], d)} "
                f"({sg(v['ci'][0], d)} to {sg(v['ci'][1], d)})")
    pts = lambda k: (f"{100 * F[k]['families']:.1f}% against {100 * F[k]['strings']:.1f}% "        # noqa: E731
                     f"({sg(100 * F[k]['diff'], 1)} points, {sg(100 * F[k]['ci'][0], 1)} to "
                     f"{sg(100 * F[k]['ci'][1], 1)})")
    am = u["amplicons_move"]
    notes(s, (
        "The second half of the comparison that decided the vote's unit (its gene content is the "
        "function-string slide of the vote's section). "
        "Models, method: for the 200 organisms of the flux comparison, the families' vote and the "
        "function strings' vote are each built into a model from the full-length 16S and the V4 "
        "record, with the source genome, its taxon and every hit at 0.987 identity or more removed, and "
        "compared with the model of the organism's own genome. Truth and predictions use the "
        "repaired gapfiller and split names (the two faults of the previous slides), so these values "
        f"cannot be set beside those of the earlier model slides. All {u['models_built']:,} models (seven per organism, the whole-string vote "
        "included) pass every gate, and none makes ATP from nothing. "
        f"Results, families to strings, full-length 16S: glucose fluxes {x('flux_glc_internal', 'fl')}; "
        f"exchange fluxes {x('flux_glc_exchange', 'fl')}; growth on Biolog media "
        f"{x('biolog_jaccard', 'fl')}; gene-backed reactions {x('rxn_jaccard_gene', 'fl')}. V4: glucose "
        f"fluxes {x('flux_glc_internal', 'v4')}; exchange fluxes {x('flux_glc_exchange', 'v4')}; Biolog "
        f"{x('biolog_jaccard', 'v4')}; gene-backed reactions {x('rxn_jaccard_gene', 'v4')}. "
        f"Biolog is scored on {X['biolog_jaccard|fl']['n']} organisms. "
        "It is an average, not a rule: glucose fluxes improve in "
        f"{mv['fl']['up']} organisms and get worse in {mv['fl']['down']} for full-length 16S, and "
        f"{mv['v4']['up']} against {mv['v4']['down']} for V4; the median change is near zero, and nearly "
        f"all of the gain comes from the {mv['fl']['by_0.05']} and {mv['v4']['by_0.05']} organisms that "
        "move by more than 0.05. "
        "Flux, method: the 360 amplicons of the objective test, the query's genus held out, each vote's "
        "EC set built into a model with the repaired gapfiller. Score: the share of gene-backed flux "
        "that runs through reactions the organism lacks, with every gene-backed function priced alike; "
        "lower is better. Averages are weighted to the real mix of amplicons. "
        f"Result: {pts('flux')}, so no measurable difference. With the tuned prFBA objective: "
        f"{pts('flux_tuned')}. {am['up_gt_0.01']} cases get worse by more than a point and "
        f"{am['down_gt_0.01']} better. The interval is wide, because {100 * u['one_genome_weight']:.0f}% of "
        f"the weight rests on the {u['one_genome']} cases with a single selected genome. The string "
        f"models recover more of the organism's reactions, {pts('recovered')}, at about the same "
        f"precision, {pts('precision')}, and need fewer gapfilled ones, "
        f"{F['gapfilled']['families']:.1f} against {F['gapfilled']['strings']:.1f}. "
        "This truth differs from the one on the vote's flux slide, so 9.2% here and 0.099 there are not "
        "comparable. "
        "Not tested: genomes from outside BV-BRC; real growth data (truth is always the organism's own "
        "annotated genome or model); and function-based E3 probabilities, which no model has used. The "
        "rebuild of the 10,000-genome panel counts whole strings beside their parts, a variant that was "
        "not scored here. "
        "CPU only (Gurobi): the solver steps have no GPU path. "
        f"Source: {u['source']}."))
    return s


def s18h_panel10k(prs, D):
    """Flux agreement over the 10,000-genome panel as relatives are removed (the rebuild, masks by NCBI and GTDB names)."""
    from pptx.enum.dml import MSO_LINE_DASH_STYLE
    Q = D["p10k"]
    P, A, T, AB = Q["summary"], Q["summary"]["arms"], Q["steps"]["pfba"]["steps"], Q["baselines"]["arm_minus_baseline"]
    fam, wu = Q["unnamed"]["by_family"], Q["unnamed"]["weight_unnamed"]
    u = D["upd"]["atp"]
    groups = [("Full-length 16S", "s16_fl"), ("V4 16S", "s16_v4"), ("MAG, complete", "mag_c100")]
    regs = [("Source kept", "incl"), ("Source removed", "excl"), ("Its genus removed", "gmask"),
            ("Its family removed", "fmask")]
    met = lambda g, r: (A[f"{g}_{r}"]["metrics"]["flux_glc_internal"]                    # noqa: E731
                        if f"{g}_{r}" in A else None)
    val = lambda g, r, k: met(g, r)[k] if met(g, r) else None                          # noqa: E731
    for g in ("s16_fl", "s16_v4"):
        m = [val(g, r, "mean") for _, r in regs]
        if m != sorted(m, reverse=True) or any(T[g][k][1] <= 0 for k in ("incl-excl", "excl-gmask", "gmask-fmask")):
            raise SystemExit("s18h_panel10k: agreement no longer falls at each step")
    n_g, n_ok = P["organisms"]["truth_gated"], P["n_scoreable"]
    pr = D["upd"]["panel_rebuild"]
    if pr["usable"][1] != n_ok or pr["not_built"] != n_g:
        raise SystemExit("s18h_panel10k: the truth counts disagree with the rebuild's")
    s = blank(prs)
    title(s, "Agreement falls as close relatives are removed",
          sub="Does the genome PrGR builds make a model that behaves like the real one?")
    status_chip(s, "REBUILT PANEL · SCORED 31 DEC")
    method_flow(s, [
        ("10,000 organisms", "own genome = the truth"),
        ("PrGR genome", "from 16S or MAG, four regimes"),
        ("Same model build for both", "compare glucose fluxes")])
    ch = vbar(s, M, BODY_TOP + 0.9, 8.75, 3.98, [lab for lab, _ in groups],
              [(lab, [val(g, r, "mean") for _, g in groups]) for lab, r in regs],
              fmt="0.00", vmin=0, vmax=1.1, gap=45, label_size=13, cat_size=13,
              colors=[WHITE, RGBColor(0xB5, 0xDD, 0xE1), RGBColor(0x6F, 0xBF, 0xC8),
                      RGBColor(0x2F, 0x9C, 0xA9)])      # light enough for the dark whiskers
    ch.plots[0].overlap = -6
    for sr, (_, r) in zip(ch.series, regs):
        if r == "incl":
            sr.format.line.color.rgb = TEAL
            sr.format.line.width = Pt(1.75)
            sr.format.line.dash_style = MSO_LINE_DASH_STYLE.DASH
        dl = sr.data_labels
        dl.position = XL_LABEL_POSITION.INSIDE_BASE
        dl.font.color.rgb = INK
        add_error_bars(sr, [val(g, r, "sd") for _, g in groups])
    chart_title(ch, "Mean glucose flux agreement, 1 = identical (whiskers: SD across organisms)")
    x2 = 9.65
    w2 = W - M - x2
    fg, vg, ff, vf = (AB[k] for k in ("s16_fl_excl - genus", "s16_v4_excl - genus", "s16_fl_gmask - family",
                                      "s16_v4_gmask - family"))
    lead = {k: v["masks by both"]["organisms"] for k, v in Q["against_ncbi_masks"]["random_relative"].items()}
    ffam, vfam = (fam[f"{g}_gmask - family"]["families"][1:] for g in ("s16_fl", "s16_v4"))
    if not (fg["ci"][0] > 0 > vg["ci"][1] and ff["ci"][0] > 0 and ffam[0] > 0 and vfam[0] < 0 < vfam[1]):
        raise SystemExit("s18h_panel10k: a comparison with a random relative changed sides")
    stat(s, x2, BODY_TOP + 1.1, w2, f"{rd(fg['arm'], 2)} vs {rd(fg['baseline'], 2)}",
         f"source removed: full-length 16S vs a random genome of its true genus (V4: {rd(vg['arm'], 2)} vs "
         f"{rd(vg['baseline'], 2)})", h=1.6)
    stat(s, x2, BODY_TOP + 2.95, w2, f"{rd(ff['arm'], 2)} vs {rd(ff['baseline'], 2)}",
         f"genus removed: full-length 16S vs a random genome of its family (V4: {rd(vf['arm'], 2)} vs "
         f"{rd(vf['baseline'], 2)}, unclear)", color=AMBER_TXT, h=1.6)
    tf = takeaway(s, "Without its genus, a 16S model is worth about one random relative", M,
                  BODY_TOP + 4.92, W - 2 * M, h=0.45)
    tf.paragraphs[0].alignment = PP_ALIGN.CENTER
    footer(s, "Means, vote on function strings (the 200-organism slide: medians, union) · dashed: the ceiling "
              "· MAG: no genus or family runs · PANEL10K_DESIGN.md")
    real_ab = [sum(v for k, v in A[a]["abstain_reasons"].items()
                   if k in ("abstained", "depth_exhausted_5000"))
               for a in ("s16_fl_gmask", "s16_fl_fmask", "s16_v4_gmask", "s16_v4_fmask")]
    ar = lambda k: f"{100 * A[k]['answer_rate']:.0f}%"                                   # noqa: E731
    line = lambda g: ", ".join(f"{lab.lower()} {val(g, r, 'mean'):.3f} ± {val(g, r, 'sd'):.2f} "   # noqa: E731
                               f"(n = {val(g, r, 'n'):,}, answers {ar(f'{g}_{r}')})"
                               for lab, r in regs if met(g, r))
    ci = lambda v: f"{sg(v[0])} ({sg(v[1])} to {sg(v[2])})"                             # noqa: E731
    steps = lambda g: ", ".join(rd(T[g][k][0]) for k in ("incl-excl", "excl-gmask", "gmask-fmask"))   # noqa: E731
    drop = {k: -v["flux_glc_internal"]["change"][0] for k, v in Q["against_ncbi_masks"]["masked_arms"].items()}
    w4 = [wu[f"{g}_{r}"]["mean"] for g in ("s16_fl", "s16_v4") for r in ("gmask", "fmask")]
    bl = {k: v["mean"] for k, v in Q["baselines"]["baselines"].items()}
    named = Q["unnamed"]["all_voters_named"]
    vsb = lambda k: f"{rd(AB[k]['arm'], 2)} against {rd(AB[k]['baseline'], 2)}"           # noqa: E731
    so = u["solver"]
    notes(s, (
        "Method. For each of the 10,000 genomes of the validation panel, one ModelSEED model is "
        "built from the organism's own genome (the truth) and one from the probabilistic genome "
        "PrGR makes from its full-length 16S, its V4 region or a complete synthetic MAG, by one "
        "procedure (draft on the true lineage's template, ATP correction, gapfilling to grow on "
        "glucose), so only gene content differs. Gene content is the relatives' vote on function strings. The two "
        "models' internal glucose fluxes (pFBA) are compared with a signed Ruzicka similarity; 1 "
        "is identical. Four regimes: the source genome kept in the reference (the ceiling); "
        "removed with its taxon and every hit at 0.987 16S identity or 95% ANI; then every hit that NCBI or GTDB places in "
        "its genus, or in its family, removed as well (16S only: a MAG is placed by whole-genome "
        "identity, which has nothing left to match). Records that the removal emptied were "
        "searched again at 500 and 5,000 hits. The solver is reset before each solve, so one "
        "model always gives one answer. Whiskers are one standard deviation over organisms, so they "
        "show how much organisms differ; the means themselves are known to within 0.01 (95% CI). "
        f"This is the rebuilt panel: {PANEL_REBUILD}. The first run (2026-12-21) is superseded; on the organisms both score, "
        "the bars without a mask moved by at most 0.006. "
        f"Results. Full-length 16S: {line('s16_fl')}. V4: {line('s16_v4')}. MAG: "
        f"{line('mag_c100')}. On the organisms every regime scores the steps are {steps('s16_fl')} for full-length 16S "
        f"(n = {T['s16_fl']['n']:,}) and {steps('s16_v4')} for V4 (n = {T['s16_v4']['n']:,}), every 95% interval above zero; "
        "the order is the same for exchange fluxes and for Biolog growth calls. "
        "The cards replace the prediction with the truth model of a random other panel genome, on shared organisms; this baseline was added "
        f"after the scores had been read. A random genome of the same genus scores {rd(bl['genus'], 2)}, one of another genus of the "
        f"family {rd(bl['family'], 2)}, one of another family of the phylum {rd(bl['phylum'], 2)}, one of another phylum "
        f"{rd(bl['other'], 2)}. With the source removed: MAG {vsb('mag_c100_excl - genus')}, full-length 16S "
        f"{vsb('s16_fl_excl - genus')}, V4 {vsb('s16_v4_excl - genus')} for the same genus. With the genus removed, against another genus "
        f"of the family: full-length 16S {ci(lead['s16_fl_gmask'])}, V4 {ci(lead['s16_v4_gmask'])}. V4's lead is not established: "
        f"when whole families are resampled its interval is {sg(vfam[0])} to {sg(vfam[1])} (full-length {sg(ffam[0])} to "
        f"{sg(ffam[1])}), on the sources that GTDB lists its lead is "
        f"{ci(Q['against_ncbi_masks']['random_relative']['s16_v4_gmask']['masks by both, source in GTDB']['organisms'])}, and on the organisms whose voters all have a name neither input leads (full-length "
        f"{ci(named['s16_fl_gmask - family'][1:])}, V4 {ci(named['s16_v4_gmask - family'][1:])}). With the family removed both still beat "
        f"a random genome of the phylum ({vsb('s16_fl_fmask - phylum')} and {vsb('s16_v4_fmask - phylum')}). "
        "The masks. The first ones went by NCBI's names alone and let relatives through whose NCBI id had been merged into another or that "
        f"have no genus or family name there. GTDB's names lowered the genus bars by {rd(drop['s16_fl_gmask'])} (full-length) and "
        f"{rd(drop['s16_v4_gmask'])} (V4) and the family bars by {rd(drop['s16_fl_fmask'])} and {rd(drop['s16_v4_fmask'])}. Relatives that "
        f"neither taxonomy can place still pass and hold {100 * min(w4):.0f} to {100 * max(w4):.0f}% of the vote's weight, which would make these bars too "
        "high; a mask by either taxonomy is also stricter than one alone, and how these errors balance is not known. "
        "Answers. Full-length 16S answers fewer organisms because "
        f"{A['s16_fl_incl']['abstain_reasons']['no_record']:,} of the {n_ok:,} usable organisms have "
        "no full-length record. Organisms whose genus or family has no NCBI name have no defined mask "
        "and are left out of that bar, which is most of the drop in answers there "
        f"({A['s16_fl_gmask']['abstain_reasons']['mask_undefined']:,} and "
        f"{A['s16_fl_fmask']['abstain_reasons']['mask_undefined']:,} for full-length 16S, "
        f"{A['s16_v4_gmask']['abstain_reasons']['mask_undefined']:,} and "
        f"{A['s16_v4_fmask']['abstain_reasons']['mask_undefined']:,} for V4); only {min(real_ab)} to "
        f"{max(real_ab)} organisms per masked bar are real abstentions. With the source removed the MAG arm "
        "answers only a third, because most panel genomes then have no reference above its ANI "
        "floor. The MAG's kept bar is the ceiling by construction: with the source kept, "
        f"{A['mag_c100_incl']['same_model_as_truth']:,} of its "
        f"{A['mag_c100_incl']['status']['ok']:,} models are the truth model itself. "
        f"Truth models: {n_ok:,} usable; {n_g} cannot be gapfilled, and none makes ATP from nothing (next slide). "
        f"Limit on absolute values: {so['n']} truth models of the first run, reloaded with their reactions listed "
        "in another order and solved again, agree with their own stored fluxes at a mean of "
        f"{so['mean']:.3f}, a median of {so['median']:.3f} and a minimum of {so['min']:.2f}; "
        f"{so['below_0.9']} of {so['n']} fall below 0.9. So the pick among equally good solutions "
        "alone can lower a value; every bar is solved the same way, so the comparisons between bars are fair, and a flux vector that "
        "does not depend on that pick (minimum L2) gives the same order. Everything ran on CPU: the LP and MILP steps have "
        "no GPU path. Source: gem_flux_validation/PANEL10K_DESIGN.md and data/panel10k_release/gtdb."))
    return s


def s18i_gapfill_screen(prs, D):
    """Why 18% of the truth models made ATP from nothing, and what each fix does."""
    u = D["upd"]["atp"]
    A, T, L = u["arms"], u["trial"], u["leaks"]
    f12 = u["report"]["fix1_fix2"]
    s = blank(prs)
    title(s, "A blind gapfill screen let ATP loops through",
          sub="First of two model faults: software, not biology, cost the truth models")
    status_chip(s, "FIXED · PANEL REBUILT 25 DEC")
    flow(s, M, BODY_TOP - 0.06, W - 2 * M, 0.95, [
        ("Gapfiller offers reactions", "and the ATP test itself"),
        ("Screen maximizes ATP", "from water and protons only"),
        ("It blocks the ATP test", "and nothing else"),
        ("Every later check reads 0", "loops go in")], size=15, sub_size=13, gap=0.36, pad_top=0.04)
    pr = D["upd"]["panel_rebuild"]
    if pr["usable"][1] + pr["not_built"] != pr["organisms"] or pr["atp"][1]:
        raise SystemExit("s18i_gapfill_screen: the rebuilt truth models do not add up")
    rowsx = [("All, as first built", pr["usable"][0], 0, pr["atp"][0]),
             ("Leaky ones, template edits", A["A2:gated"]["usable"],
              A["A2:gated"]["n"] - A["A2:gated"]["usable"] - A["A2:gated"]["leak"],
              A["A2:gated"]["leak"]),
             ("Leaky ones, fix 1: the screen", A["A1:gated"]["usable"],
              A["A1:gated"]["n"] - A["A1:gated"]["usable"] - A["A1:gated"]["leak"],
              A["A1:gated"]["leak"]),
             ("Leaky ones, fixes 1 + 2", f12[0], f12[1] - f12[0], 0),
             ("All, rebuilt with the fixes", pr["usable"][1], pr["not_built"], 0)]
    cd = CategoryChartData()
    cd.categories = [f"{r[0]}\n(n = {sum(r[1:]):,})" for r in rowsx][::-1]
    for i, name in enumerate(("Grows, no free ATP", "Does not grow or build", "Makes free ATP")):
        cd.add_series(name, [r[i + 1] / sum(r[1:]) for r in rowsx][::-1], number_format='0%;;""')
    gf = s.shapes.add_chart(XL_CHART_TYPE.BAR_STACKED_100, Inches(M - 0.1), Inches(BODY_TOP + 1.05),
                            Inches(8.7), Inches(3.75), cd)
    ch = gf.chart
    style_chart(ch, legend=True, size=12)
    ch.plots[0].gap_width, ch.plots[0].overlap = 40, 100
    ch.value_axis.visible = False
    ch.value_axis.has_major_gridlines = False
    ch.category_axis.tick_labels.font.size = Pt(13)
    ch.category_axis.tick_labels.font.color.rgb = INK
    ch.category_axis.format.line.fill.background()
    for sr, col in zip(ch.series, (TEAL, RGBColor(0xA7, 0xB8, 0xBC), AMBER)):
        series_color(sr, col)
    for k, col in ((1, WHITE), (3, INK)):       # label the long segments only
        sr = ch.series[k - 1]
        for i in [i for i, r in enumerate(rowsx[::-1]) if r[k] / sum(r[1:]) > 0.1]:
            dl = sr.points[i].data_label
            dl.has_text_frame = True
            r = rowsx[::-1][i]
            v = 100 * r[k] / sum(r[1:])
            dl.text_frame.text = f"{v:.2f}%" if 99.5 < v < 100 else f"{v:.0f}%"
            fr = dl.text_frame.paragraphs[0].runs[0].font
            fr.size, fr.bold, fr.name, fr.color.rgb = Pt(14), True, BODY, col
            dl.position = XL_LABEL_POSITION.CENTER
    chart_title(ch, "Truth models of the 10,000-genome panel, by repair")
    x2 = 9.35
    w2 = W - M - x2
    stat(s, x2, BODY_TOP + 1.9, w2, f"{u['replayed']} of {u['replayed']}",
         "re-run gapfills blocked only the test, healthy models included", color=AMBER_TXT, h=1.9)
    H = u["headline"]
    if T["trial"]["usable"] != T["n"]:
        raise SystemExit("s18i_gapfill_screen: a model rebuilt with all three fixes fails")
    tf = takeaway(s, f"Rebuilt, {pr['usable'][1]:,} of {pr['organisms']:,} truth models are usable and "
                     "none leaks", M,
                  BODY_TOP + 4.87, W - 2 * M, h=0.45)
    tf.paragraphs[0].alignment = PP_ALIGN.CENTER
    footer(s, "The rebuild also splits multi-function names (next slide) · fix 1 is upstream "
              "(ModelSEEDpy #110), 2 and 3 in review (#116) · PANEL10K_DESIGN.md")
    tg = u["report"]["templates_gated"]
    four = ("s16_fl_incl", "s16_fl_excl", "s16_v4_excl", "s16_fl_fmask")
    notes(s, (
        "What went wrong. Gapfilling adds reactions until a model grows on glucose. Some "
        "combinations form a loop that makes ATP from nothing, so ModelSEEDpy screens the "
        "candidates: it adds them in order of reliability, maximizes ATP hydrolysis on water and "
        "protons alone, and when ATP appears it blocks the candidate added last. In the pinned "
        "version (c2e31a0) the list of candidates included ATPM_c0, the reaction that measures "
        "ATP. It came near the end, after the loop reactions, so the screen blocked that and "
        "nothing else; with no ATP drain left, every later check read zero and the loops went in. "
        "Method of the diagnosis: the gapfills of "
        f"{u['replayed']} panel models (60 leaky, 24 passing) were re-run with every screen call "
        "recorded, and the smallest loop was found in each leaky truth model. The screen failed "
        f"in all {u['replayed']}, the passing ones included; the models that leak are those where "
        "a loop happened to be picked. "
        f"Scale: {L['truth_leak']:,} of {L['truth']:,} distinct truth models "
        f"({100 * L['truth_leak'] / L['truth']:.1f}%) and {L['arm_leak']:,} of {L['arm']:,} "
        f"prediction models ({100 * L['arm_leak'] / L['arm']:.1f}%) leak. Among truth models: "
        + ", ".join(f"{100 * a / b:.1f}% on the {k} template" for k, (a, b) in tg.items())
        + ". One reaction running backwards, CMP nucleosidase (rxn00362), is in 55% of the loops. "
        "Repairs, each tested by rebuilding panel models from their gene content (chart: the middle "
        "three bars are leaky models; the first and last count the truth model of every panel "
        "organism, before and after the rebuild). Template edits alone (24 directions, 2 ferredoxin "
        f"counts): {A['A2:gated']['leak']} of {A['A2:gated']['n']} still leak, and "
        f"{A['A2:passing']['leak']} of {A['A2:passing']['n']} healthy models begin to. Fix 1, "
        "never offering test reactions, biomass or drains to the screen: none of 597 built models "
        f"leaks, but {A['A1:gated']['n'] - A['A1:gated']['usable'] + A['A1:passing']['n'] - A['A1:passing']['usable']} "
        "of 600 cannot grow or fail to build. Fix 2, checking a second solve that could fail "
        "silently, recovers all of those. Fix 3, a small tolerance for exact ties, stops rounding "
        "error from blocking thousands of harmless reactions. With all three, "
        f"{T['trial']['usable']} of {T['n']} models of a trial (150 random organisms, their truth models "
        "and four prediction bars) grow without free ATP. Healthy models "
        "change too: after fix 1 their fluxes agree with their own panel versions at a median of "
        f"only {A['A1:passing']['ruz']:.2f}. "
        "Trial: 150 random organisms, their truth models and four of the first run's ten bars "
        "rebuilt with all three fixes. All 150 can be scored (the panel could score 128), and "
        "the four bars keep their order (full-length kept, full-length removed, V4 removed, "
        "full-length family removed). Over all 150: "
        f"{H['s16_fl_incl']['mean1']:.3f}, {H['s16_fl_excl']['mean1']:.3f}, "
        f"{H['s16_v4_excl']['mean1']:.3f} and {H['s16_fl_fmask']['mean1']:.3f}. On the "
        f"{min(H[k]['n_both'] for k in four)} to {max(H[k]['n_both'] for k in four)} organisms "
        "scored both times: "
        f"{H['s16_fl_incl']['both1']:.3f}, {H['s16_fl_excl']['both1']:.3f}, "
        f"{H['s16_v4_excl']['both1']:.3f} and {H['s16_fl_fmask']['both1']:.3f}, against "
        f"{H['s16_fl_incl']['both0']:.3f}, {H['s16_fl_excl']['both0']:.3f}, "
        f"{H['s16_v4_excl']['both0']:.3f} and {H['s16_fl_fmask']['both0']:.3f} in the panel. "
        f"Status. {GAPFILL_FIXES}. The 14 template directions that no other proposal carries were "
        "submitted the same day (ModelSEEDTemplates #22, open); alone they leave 19 of 100 leaky models "
        "leaking, and once the gapfiller is repaired they have no leak left to remove. "
        f"{PANEL_REBUILD[0].upper()}{PANEL_REBUILD[1:]}. "
        f"In the rebuilt truth models the median number of gene-backed reactions rises from "
        f"{pr['gene_median'][0]} to {pr['gene_median'][1]}, that of gapfilled ones falls from "
        f"{pr['gapfilled_median'][0]} to {pr['gapfilled_median'][1]}, and median growth on glucose falls from "
        f"{pr['growth_median'][0]:.3f} to {pr['growth_median'][1]:.3f}, most of all in the models that had "
        f"made free ATP ({pr['growth_leaky'][0]:.3f} to {pr['growth_leaky'][1]:.3f}). The repairs and the "
        "splitting of names (next slide) changed together, so none of these differences can be assigned "
        "to one of them; and because the vote's unit changed too, the rebuilt prediction bars (previous slide) do not "
        "measure the gapfiller's fault alone. "
        "Where else the fault reached: the 200-organism flux comparison (31 of 200 truth models "
        "lost), the vote's flux check on glucose (121 of 1,020 models leak and are excluded) and "
        "one of 180 models of a deployment study (EmilyKin ASV 96e917ee, not uploaded). The "
        "phenotype, Stage O and launch-gate models are clean, but on complete medium, where "
        "nothing pushes the loop reactions backwards; in the phenotype run the screen was off too "
        "(20 of 20 re-run). The salterns 2026 models were built with the fix. Separately, "
        f"{LOOP_PRS}. CPU only (Gurobi). Source: {u['source']}."))
    return s


def s18m_split_strings(prs, D):
    """The second model fault: names that list several functions matched no reaction."""
    u = D["upd"]["multifunction"]
    T = u["trial"]
    if any(not v["diff"][1] < 0 < v["diff"][2] for v in T["arms"].values()):
        raise SystemExit("s18m_split_strings: an arm's agreement now changes measurably")
    s = blank(prs)
    title(s, "Second fault: names with two functions were lost",
          sub="The model builder looks up whole names; “A / B” rarely matches")
    status_chip(s, "DECIDED 22 DEC: SPLIT THEM · IN CODE 30 DEC")
    method_flow(s, [
        (f"{100 * u['share_of_strings']:.1f}% of names", "list several functions"),
        ("Looked up whole", f"{100 * u['whole_hit']:.0f}% match a reaction rule"),
        ("Parts added", f"{100 * u['split_hit']:.0f}% have a part that matches")])
    ch = vbar(s, M, BODY_TOP + 0.95, 8.5, 4.35, ["Reactions with a gene", "Gapfilled reactions"],
              [("Whole names, as in most models so far", [u["gene"][0], u["gapfilled"][0]]),
               ("Names split", [u["gene"][1], u["gapfilled"][1]])],
              fmt="0", vmin=0, vmax=1000, gap=70, colors=[RGBColor(0xA7, 0xB8, 0xBC), TEAL],
              label_size=16, cat_size=15)
    chart_title(ch, f"Reactions per model, mean of {u['genomes']} BV-BRC genomes")
    x2 = 9.35
    w2 = W - M - x2
    bio = u["biolog"]
    arrow_value(stat(s, x2, BODY_TOP + 1.1, w2, f"{bio[0]} → {bio[1]}",
                     f"Biolog media with growth, of {bio[2]}", h=1.5))
    d = [v["diff"][0] for v in T["arms"].values()]
    stat(s, x2, BODY_TOP + 2.85, w2, f"0 of {len(d)}",
         "re-checked panel bars change measurably: truth and prediction lose alike", color=MUTED,
         h=1.5)
    footer(s, "Repaired gapfiller · models built from EC sets are not affected · "
              "funcvote_rast/SEED_ROUTE_RESULT.md, part 3 · PANEL10K_DESIGN.md")
    lab = {"s16_fl_incl": "full-length 16S, source kept", "s16_fl_excl": "full-length, removed",
           "s16_v4_excl": "V4, removed", "s16_fl_fmask": "full-length, family removed"}
    arms = "; ".join(f"{lab[k]} {rd(v['ref'])} to {rd(v['new'])} ({sg(v['diff'][0])}, "
                     f"{sg(v['diff'][1])} to {sg(v['diff'][2])})" for k, v in T["arms"].items())
    notes(s, (
        "A gene can carry a name (its function string) that lists several functions, for example “FMN adenylyltransferase / "
        "Riboflavin kinase”, the two enzymes of one fused protein. ModelSEEDpy's model builder looks up "
        "the whole name, finds no template role and drops both functions. "
        f"How common, over {u['census_genomes']:,} BV-BRC genomes: {100 * u['share_of_strings']:.1f}% of a "
        f"genome's distinct names list several functions; {100 * u['whole_hit']:.1f}% of those match "
        f"whole, and {100 * u['split_hit']:.1f}% have a part that matches. "
        f"Test: {u['genomes']} genomes, each built twice with the repaired gapfiller, from whole names and "
        f"from split ones. Gene-backed reactions rise from {u['gene'][0]:.0f} to {u['gene'][1]:.0f}, "
        f"gapfilled ones fall from {u['gapfilled'][0]:.0f} to {u['gapfilled'][1]:.0f}, and Biolog media "
        f"with growth rise from {bio[0]} to {bio[1]} of {bio[2]}. All 30 pass every check both ways. "
        "Does it change our comparisons? The "
        f"{T['models']} models of the three-fix trial ({T['n']} random panel organisms, their truth models "
        "and four prediction bars) were built again with the parts added. Median gene-backed reactions "
        f"rise from {T['gene_median'][0]:.0f} to {T['gene_median'][1]:.0f} and gapfilled ones fall from "
        f"{T['gapfilled_median'][0]:.0f} to {T['gapfilled_median'][1]:.0f}, but agreement with the truth "
        f"does not change measurably in any bar: {arms}. Every interval includes zero, and the bars keep "
        "their order. Single models do change: the same model with and without the parts agrees with "
        f"itself at a median of {u['self_agreement']}. "
        "Which slides it touches: the 200-organism comparison, the vote's growth and glucose models, the "
        "vote on MAGs and E3 at n = 1, the 10,000-genome panel as first run, and the borrowing test's "
        "models. Models built from EC sets are not affected (the phenotype arm, the launch gate for "
        "ATP, the objective tests, the vote's flux on 360 amplicons and the reaction blend), and the "
        "models of the next slide, which compares function strings with families, used split names. "
        "Decision (Andrew, 2026-12-22): split such names, in the vote and in the panel's models. The "
        "panel's rebuild does so, and so does PrGR's default vote since 2026-12-30. In the "
        f"vote the effect is small, about {u['vote']['reactions']} more reactions per query, "
        f"{100 * u['vote']['right']:.0f}% of the added functions truly in the organism. "
        "Limits: the safest way is to keep the whole name and add its parts, because splitting alone "
        "loses one reaction in about 3% of genomes. The separators “ / ” and “ @ ” mean both functions, "
        f"but “; ” means probably one of them; it accounts for {u['semicolon'][0]} of the "
        f"{u['semicolon'][1]} added reactions. CPU only (Gurobi). Source: {u['source']}."))
    return s


def s16h_blend(prs, D):
    """The reaction blend: tested on flux against a size-matched control, and rejected."""
    u = D["upd"]["blend"]
    b, c = u["blend"], u["sizectl"]
    get = lambda arm, w: arm["main"]["diff"][w]                                          # noqa: E731
    if u["verdict"] != "worse" or get(b, "B")["ci95"][0] <= 0:
        raise SystemExit("s16h_blend: the verdict changed")
    s = blank(prs)
    title(s, "The reaction blend worsens flux: not adopted",
          sub="Relatives vote on reactions too: do the extra ones help the simulation?")
    status_chip(s, "TESTED · NOT ADOPTED (22 DEC)")
    method_flow(s, [
        ("PrGR's voted genome", "360 amplicons, genus held out"),
        ("Add voted reactions", "most relatives have them, q ≥ 0.5"),
        ("Run prFBA with and without", "flux on reactions it lacks")])
    ser = [("Blend: reactions that won the vote", b, AMBER),
           ("Control: as many that lost it", c, RGBColor(0xA7, 0xB8, 0xBC))]
    pops = (("B", "All amplicons"), ("A", "Two or more selected genomes"))
    bars = [(w, n, get(a, w), col) for w, _ in pops for n, a, col in ser]
    box = (M, BODY_TOP + 0.95, 8.4, 4.35)
    ch = vbar(s, *box, [f"{i}" for i in range(4)],
              [("Change", [100 * v["est"] for _, _, v, _ in bars])], fmt="+0.0", vmin=-1, vmax=5.2,
              gap=70, colors=[x[3] for x in bars], cat_size=13)
    cd = CategoryChartData(number_format="+0.0")
    for w, lab in pops:
        grp = cd.add_category(lab)
        for ww, n, v, _ in bars:
            if ww == w:
                grp.add_sub_category(f"{n.split(':')[0]}: {sg(100 * v['est'], 1)}")
    cd.add_series("Change", [100 * v["est"] for _, _, v, _ in bars], number_format="+0.0")
    ch.replace_data(cd)
    threshold_line(s, box, pin_plot(ch, 0.02, 0.12, 0.83, 0.7), -1, 5.2, 1, "1 point: what counts",
                   horizontal=True, outside=True, label_w=1.05, color=INK, text_color=INK)
    from pptx.enum.chart import XL_TICK_LABEL_POSITION
    ch.category_axis.tick_label_position = XL_TICK_LABEL_POSITION.LOW
    sr = ch.series[0]
    sr.invert_if_negative = False
    add_error_bars(sr, [100 * (v["ci95"][1] - v["est"]) for _, _, v, _ in bars],
                   [100 * (v["est"] - v["ci95"][0]) for _, _, v, _ in bars])
    no_labels(sr)
    chart_title(ch, "Change in flux through reactions the organism lacks, points (95% CI)")
    x2 = 9.35
    w2 = W - M - x2
    mm = b["main"]["means"]
    arrow_value(stat(s, x2, BODY_TOP + 1.1, w2,
                     f"{100 * mm['vote']['B']:.1f}% → {100 * mm['blend']['B']:.1f}%",
                     "of flux on reactions it lacks, without and with the blend", color=AMBER_TXT,
                     vsize=30, h=1.5))
    stat(s, x2, BODY_TOP + 2.85, w2, f"{100 * u['add']['share_in_role_truth']:.0f}%",
         "of added reactions are right; the vote's own: 83%", color=AMBER_TXT, vsize=30, h=1.5)
    footer(s, "Control (exploratory): as many reactions that lost the vote · cluster bootstrap · "
              "picrust2_matching_review/BLEND_STAGE_O_RESULT.md")
    def f(arm, k, w="B"):
        v = arm[k]["diff"][w]
        return (f"{sg(100 * v['est'], 1)} points ({sg(100 * v['ci95'][0], 1)} to "
                f"{sg(100 * v['ci95'][1], 1)})")
    q = u["amplicons"]
    notes(s, (
        "The relatives' vote decides which gene families a genome has. A second vote can decide "
        "reactions directly; on the benchmark it added reaction F1 of 0.006. The blend keeps the "
        "voted genome and adds what the second vote finds. "
        "Construction: every template reaction that a weighted majority of the same relatives can "
        "catalyze (q_r ≥ 0.5) and that no winning gene family reaches is added in the template's "
        "own direction, each on its own placeholder gene, before ATP correction and gapfilling. "
        f"That is a median of {u['add']['pseudo_per_model_median']:.0f} reactions per model. "
        f"Test: {u['n']} amplicons of the controlled benchmark (Stage O's set), the query's genus "
        "held out, each modeled twice, with and without the additions, then solved with the "
        "prFBA objective. Score: the share of gene-backed flux that runs through reactions the "
        "organism lacks (truth-absent flux), at the middle of the range of equally good "
        "solutions, with every gene-backed function priced alike, so only content differs. A "
        "reaction counts as present if it is in the truth genome's EC-based model or among its "
        "own gene-family reactions. Averages are weighted to the real mix of amplicons (87% with "
        "one selected genome); intervals are cluster bootstraps over holdout groups, 2,000 draws. "
        "The rule was fixed before any blended model was built: worse if the change is at least 1 "
        "point and its interval lies above zero. "
        f"Result: {100 * mm['vote']['B']:.1f}% to {100 * mm['blend']['B']:.1f}%, "
        f"{f(b, 'main')}: worse. Tuned objective with E3 prices: {f(b, 'tuned')}; counting "
        f"gapfilled reactions too: {f(b, 'whole')}; with the EC-only truth: {f(b, 'ec')}. For two "
        f"or more selected genomes: {f(b, 'main', 'A')}. That gives back about half of the 4.3 "
        "points the vote had gained over the union. "
        "Size-matched control: the same number of runner-up reactions, drawn from those that lost "
        f"the vote (0 < q_r < 0.5): {f(c, 'main')} over all amplicons and {f(c, 'main', 'A')} for "
        "two or more genomes. The blend cannot be told apart from it, although "
        f"{100 * u['add']['share_in_role_truth']:.0f}% of its additions are right against "
        f"{100 * u['add_ctl']['share_in_role_truth']:.0f}% of the control's. This control is "
        f"exploratory and does not enter the verdict ({u['n_ctl']} of "
        f"{u['n']} pairs). "
        "What it does improve: gapfilling adds 3.7 fewer reactions per model. Most models barely "
        f"move ({q['within_0.01']} of {u['n']} by less than a point; {q['up_gt_0.01']} get worse, "
        f"{q['down_gt_0.01']} better). "
        "Decision (Andrew, 2026-12-22): not adopted. "
        "Limits: the interval starts just above zero, and under the tuned objective it includes "
        "zero; the score rewards precision and does not credit a restored reaction except through "
        "gapfilling; the models use ModelSEEDpy c2e31a0 on complete medium, and all of them pass "
        "the ATP check. The 9.8% here and the 0.099 on the vote's flux slide differ because the "
        "truths differ. Checks: the vote models reproduced the stored ones 360 of 360; 3 of 360 "
        f"control models failed the ATP check. CPU only (Gurobi). Source: {u['source']}."))
    return s


def s16i_vote_mag_n1(prs, D):
    """Two launch choices checked on flux: the vote for MAGs, and E3 for single genomes."""
    from pptx.enum.chart import XL_TICK_LABEL_POSITION
    u = D["upd"]["votemag"]
    P, E = u["primary"], u["e3n1"]
    a = [P[f"flux_glc_internal|vote_{k}-{k}"] for k in ("mag_c100_excl", "mag_c50_excl")]
    e = [E[f"vote|{k}|internal"] for k in ("s16_fl_excl", "s16_v4_excl")]
    if any(v["q_bh"] < 0.05 for v in P.values()) or not (e[0]["q_bh"] < 0.05 < e[1]["q_bh"]):
        raise SystemExit("s16i_vote_mag_n1: a verdict changed")
    lab = lambda t, v: f"{t}\n{sg(v)}"                                                   # noqa: E731
    bars = [(lab("MAG, 100%\ncomplete", a[0]["mean_diff"]), a[0]["mean_diff"], a[0]["mean_diff_ci"], SEAFOAM),
            (lab("MAG, 50%\ncomplete", a[1]["mean_diff"]), a[1]["mean_diff"], a[1]["mean_diff_ci"], SEAFOAM),
            (lab("Full-length 16S,\none genome", e[0]["mean_diff"]) + " *", e[0]["mean_diff"], e[0]["mean_ci95"], AMBER),
            (lab("V4 16S,\none genome", e[1]["mean_diff"]), e[1]["mean_diff"], e[1]["mean_ci95"], AMBER)]
    s = blank(prs)
    title(s, "The vote holds for MAGs; E3 at n = 1 costs a little",
          sub="Two choices already made, checked on the flux harness")
    status_chip(s, "PROVISIONAL: TWO MODEL FAULTS")
    method_flow(s, [
        ("200 organisms", "169 with a usable truth model"),
        ("One change per model", "MAGs: vote or union · one genome: E3 or 1"),
        ("Glucose flux vs the truth", "paired, 95% CI")])
    ch = vbar(s, M, BODY_TOP + 0.95, 8.4, 4.35, [b[0] for b in bars],
              [("Change", [b[1] for b in bars])], colors=[b[3] for b in bars],
              fmt="+0.000;−0.000", vmin=-0.03, vmax=0.02, gap=75, axis=True, label_size=14,
              cat_size=13)
    va = ch.value_axis
    va.major_unit = 0.01
    va.tick_labels.number_format, va.tick_labels.number_format_is_linked = "+0.00;−0.00;0", False
    ch.category_axis.tick_label_position = XL_TICK_LABEL_POSITION.LOW
    sr = ch.series[0]
    sr.invert_if_negative = False
    add_error_bars(sr, [b[2][1] - b[1] for b in bars], [b[1] - b[2][0] for b in bars])
    no_labels(sr)
    chart_title(ch, "Change in glucose flux agreement: vote for MAGs (green), E3 at n = 1 (amber)")
    x2 = 9.35
    w2 = W - M - x2
    pg = u["pgfam"]["mag_c100_excl"]["vote"]["results_md_scoreable"]["vote_minus_union"]
    stat(s, x2, BODY_TOP + 1.1, w2, sg(pg["mean_diff"]),
         "gene-family F1 for complete MAGs: small but significant", color=SEA_TXT, h=1.5)
    stat(s, x2, BODY_TOP + 2.85, w2, f"{u['scope'][0]} of {u['scope'][1]}",
         "salterns MAG genomes the vote could change", color=TEAL, h=1.5)
    footer(s, "* significant, q < 0.001 · whiskers: 95% CI · both rules fixed before the runs "
              "(17 Dec) · VOTE_MAG_ARMS_RESULT.md, e3_n1/RESULT.md")
    pc = lambda k: P[k]                                                                  # noqa: E731
    def g(k):
        v = pc(k)
        return (f"{sg(v['mean_diff'], 4)} ({sg(v['mean_diff_ci'][0], 4)} to "
                f"{sg(v['mean_diff_ci'][1], 4)}, n = {v['n']}, q {v['q_bh']:.2f})")
    def h(v):
        return (f"{sg(v['mean_diff'], 4)} ({sg(v['mean_ci95'][0], 4)} to "
                f"{sg(v['mean_ci95'][1], 4)}), median {sg(v['median_diff'], 4)}, n = {v['n']}, "
                + ("q < 0.001" if v["q_bh"] < 1e-3 else f"q {v['q_bh']:.2f}"))
    pg5 = u["pgfam"]["mag_c50_excl"]["vote"]["results_md_scoreable"]["vote_minus_union"]
    notes(s, (
        "Two tests on the harness of the 200-organism flux comparison: the same organisms, model "
        "build and truth models, with one ingredient changed at a time. "
        "First, does the vote carry over to MAGs? For each organism's synthetic MAG at 100% and "
        "at 50% completeness, references at 95% ANI or more removed, the model built from the "
        "union of the selected references is compared with the model built from the vote, run "
        "with the MAG selector's own cut-offs (aligned fraction at least 0.15, ANI at least 83%). "
        "Every function is priced at 1, so only content differs. Harm was defined beforehand as "
        "any significant loss in Biolog growth calls or internal glucose fluxes (Wilcoxon, "
        "Benjamini-Hochberg over the four), or a loss in gene-family F1. Results: glucose flux "
        f"{g('flux_glc_internal|vote_mag_c100_excl-mag_c100_excl')} at 100% and "
        f"{g('flux_glc_internal|vote_mag_c50_excl-mag_c50_excl')} at 50%; Biolog "
        f"{g('biolog_jaccard|vote_mag_c100_excl-mag_c100_excl')} and "
        f"{g('biolog_jaccard|vote_mag_c50_excl-mag_c50_excl')}; gene-family F1 "
        f"{sg(pg['mean_diff'], 4)} ({rd(pg['mean_diff_ci'][0], 4)} to "
        f"{rd(pg['mean_diff_ci'][1], 4)}) and {sg(pg5['mean_diff'], 4)} "
        f"({rd(pg5['mean_diff_ci'][0], 4)} to {rd(pg5['mean_diff_ci'][1], 4)}). No harm, so the "
        "vote applies to MAGs. For about three quarters of the organisms the vote and the union "
        "hold the same gene families, so those tie. In the salterns pipeline it could change "
        f"{u['scope'][0]} of {u['scope'][1]} genomes "
        f"({100 * u['scope'][0] / u['scope'][1]:.1f}%); it is not ported there yet. "
        "Second, what does E3 do when only one genome is selected? k/n, the earlier weight, gave "
        "every function p = 1 there. After the decision to use E3 at every selection size, this test measured its "
        "effect. The organisms whose self-excluded 16S selection has exactly one genome keep the "
        "same vote-content model, solved twice with the released prFBA objective (exchange weight "
        "1, glucose): every gene-backed reaction at p = 1, then at leak-free E3 probabilities. "
        "Score: Ruzicka similarity of internal fluxes to the truth model's solution at p = 1, "
        f"with 0.01 as the smallest change that counts. Full-length 16S: {h(e[0])}: E3 agrees "
        f"slightly less with the truth. V4: {h(e[1])}: inconclusive. 122 of 131 and 70 of 70 "
        "solutions change. E3 at n = 1 was decided before this test; on its result, a single "
        "16S-selected genome is back at p = 1 by default since 2026-12-30, and E3 there stays an option. This is the one prFBA result on the "
        "slide; the MAG half compares gene content through plain flux balance. "
        "Limits: ModelSEEDpy c2e31a0, the version whose gapfill screen was off, so absolute "
        f"fluxes are provisional; both arms share it. {WHOLE_STRINGS} Controls: 396 of 396 union re-solves and 133 "
        "of 133 equal-content rebuilds identical; the multi-genome control of the E3 test "
        f"reproduced exactly. CPU only (Gurobi). Source: {u['source']}."))
    return s


def s18j_fragment_fates(prs, D):
    """Where the salterns read pairs that no MAG took end up, and the credit rule."""
    g = D["upd"]["greedy"]
    F, L, B = g["fates"], g["l3"], g["bar"]
    if F["pairs"] != (F["searched_further"] + F["credited"] + F["in_genomes"] + F["hit_on_mag"]
                      + F["unassigned"]) or F["credited"] != L["read_pairs_credited"]:
        raise SystemExit("s18j_fragment_fates: the fates do not add up")
    s = blank(prs)
    title(s, "Leftover fragments: most hit no reference",
          sub="Salterns, all 39 samples: what happens to the reads no MAG took")
    method_flow(s, [
        (f"{F['pairs'] / 1e6:.0f} M read pairs", "outside every MAG"),
        ("Map to references", "group the hits into genomes"),
        ("No hit, but near a passing MAG?", "credit it at ≥ 92% identity")])
    bars = [("No reference hit: searched further", F["searched_further"], MUTED),
            ("In a leftover genome", F["in_genomes"], TEAL),
            ("Reference hit, placed on a MAG", F["hit_on_mag"], SEAFOAM),
            ("No reference hit, credited to a MAG", F["credited"], AMBER),
            ("Reference hit, not placed", F["unassigned"], RGBColor(0xA7, 0xB8, 0xBC))]
    ch = hbar(s, M - 0.1, BODY_TOP + 0.95, 8.7, 4.35, [b[0] for b in bars],
              [b[1] / 1e6 for b in bars], colors=[b[2] for b in bars], fmt="#,##0.0", vmin=0,
              vmax=680, gap=45, cat_size=13)
    chart_title(ch, f"Read pairs, millions (of {F['pairs'] / 1e6:.1f})")
    x2 = 9.35
    w2 = W - M - x2
    ratio = F["credited"] / L["old_read_pairs_credited"]
    stat(s, x2, BODY_TOP + 1.1, w2, f"{ratio:.0f}×",
         "more pairs credited under the rule of 20 Dec", color=TEAL, h=1.5)
    pb, pn = 100 * B["chosen"]["precision"], 100 * B["natural_precision"]
    stat(s, x2, BODY_TOP + 2.85, w2, f"{pn:.0f}–{pb:.0f}%",
         f"right MAG in a held-out test ({pb:.0f}% balanced, {pn:.0f}% at natural shares): most are "
         "a relative's reads", color=AMBER_TXT, h=1.6)
    footer(s, "Credit aims to represent sequence in models, not to find each read's owner · "
              "greedy_stage/l3 · a1_pair_bar/RESULT.md")
    P, N = B["population"], B["natural"]
    notes(s, (
        f"Step 8's pools hold {F['pairs'] / 1e6:.1f} M read pairs and {F['contigs']:,} contigs "
        "that no MAG took, over all 39 salterns samples. Method: each is mapped with minimap2 to "
        "the reference genomes; those that hit are grouped into genomes by the greedy cover or "
        "placed on a MAG of the sample, and those with no reference hit are checked against the "
        "sample's own MAGs before going to the wider search. "
        f"Fates of the read pairs: {F['searched_further']:,} "
        f"({100 * F['searched_further'] / F['pairs']:.1f}%) hit no reference and are searched "
        f"further in the clearinghouse; {F['in_genomes']:,} ({100 * F['in_genomes'] / F['pairs']:.1f}%) "
        f"are in the {g['genomes']:,} leftover genomes; {F['hit_on_mag']:,} hit a reference and "
        f"fit a MAG best; {F['credited']:,} hit no reference but lie close to a MAG and are "
        f"credited to it; {F['unassigned']:,} had a hit but were left unplaced. "
        "The credit rule, decided on 2026-12-20: a no-hit read pair that the build placed on a "
        "MAG is credited to it at 92% identity or more, at any coverage; a contig needs at least "
        "500 aligned columns; and only MAGs that pass quality control take credit, so fragments "
        "on a failing MAG move to the best passing one or stay in the search. The aim is to "
        "represent as much of the sequence as possible in the models, not to find each read's "
        "true owner. "
        "How the identity bar was chosen: read pairs of "
        f"{P['test_mags']} salterns MAGs in {P['samples']} samples, {P['P']:,} of their own held "
        f"out and {P['N']:,} from MAGs left out of the database, were aligned as in production "
        "and F1 was computed over a grid of coverage and identity. The best bar is also a loose "
        f"one: F1 {B['chosen']['F1']:.2f}, precision {B['chosen']['precision']:.2f} with foreign "
        f"pairs down-weighted to equal the MAG's own and {pn / 100:.2f} at their natural share in the "
        "test (7.6 foreign pairs to 1), recall "
        f"{B['chosen']['recall']:.2f}. So most credited pairs come from relatives that the MAG "
        "stands in for. The earlier bar (80% coverage, 96% identity) had precision "
        f"{B['earlier']['precision']:.2f} but recall {B['earlier']['recall']:.3f}. "
        f"Effect over 39 samples: {L['read_pairs_credited']:,} read pairs credited, from "
        f"{L['old_read_pairs_credited']:,}, and {L['contigs_credited']:,} contigs "
        f"({L['contig_bp_credited'] / 1e6:.1f} Mbp), from {L['old_contigs_credited']:,}, because "
        "failing MAGs no longer take any. All 1,054 passing MAGs take credit, a median of "
        f"{g['l3_mag']['median_pairs']:.0f} pairs each, but one, "
        f"{g['l3_mag']['top_mag'].replace('__', ' ')}, holds {100 * g['l3_mag']['top_share']:.1f}%. Its "
        "sample takes 65.5% of the credit and is also the one in which the bar did worst in the test "
        "(precision 0.088, balanced, on only two test MAGs), so the total should not be read as that "
        "many correctly placed pairs. "
        f"The {L['contigs_moved']} contigs moved off failing MAGs sit at a median identity of only "
        "0.81, because the contig bar sets no identity. No genome changed. Every step ran on CPU. "
        "Sources: greedy/summary.json of the 39 runs, greedy_stage/l3/l3_summary.json, "
        "a1_pair_bar/RESULT.md and cpg_pool/old_vs_new/RESULT.md (notes of 12-20 and 12-21)."))
    return s


def s18k_rebin(prs, D):
    """Refining bins before the choice, with a second binning round: the ten-sample pilot; the earlier five-sample test in the notes."""
    u = D["upd"]["rebin"]
    A = u["arms"]
    per = lambda k: sum(v["per_sample"] for v in A[k].values()) / len(A[k])              # noqa: E731
    lost = lambda p: sorted(int(v["lost"] + v["merged"]) for k, a in A.items()            # noqa: E731
                            if k.startswith(p + "|") for v in a.values())
    if any(lost("N") + lost("Q")) or min(lost("A")) != 8 or max(lost("A")) != 12:
        raise SystemExit("s18k_rebin: the kept-MAG losses changed")
    q = D["upd"]["refine_first"]
    F, c1 = q["arms"], q["checkm1_pass"]
    if (F["F0"]["gained"], F["F1_das"]["gained"], F["F1_cg"]["gained"], F["R0"]["kept"], F["F1_das"]["lost"]) != (58, 87, 149, 259, 0) \
            or (q["up"], q["tied"]) != (9, 1):
        raise SystemExit("s18k_rebin: the pilot's counts changed")
    arms = (("F0", "Choose bins, then refine\n(the earlier order)"), ("F1_das", "Refine first,\nthen DAS Tool (adopted)"),
            ("F1_cg", "Refine first, then\nCheckM2 + GUNC choose"))
    s = blank(prs)
    title(s, "Refining bins first adds 87 genomes, not 58",
          sub="A second binning round on contigs in no kept MAG, failed MAGs' contigs included")
    status_chip(s, "PILOT, 23 DEC · ADOPTED 26 DEC")
    method_flow(s, [
        ("10 salterns samples", "production's 259 MAGs stay fixed"),
        ("Bin the leftovers again", "MetaBAT2, MaxBin2, CONCOCT"),
        ("Refine, then choose", "bins that still fail are dropped")])
    ch = vbar(s, M, BODY_TOP + 0.95, 8.7, 4.35, [lab for _, lab in arms],
              [("Genomes added", [F[k]["gained"] for k, _ in arms]),
               ("of these, pass CheckM1 too", [c1[k] for k, _ in arms])],
              fmt="0", vmin=0, vmax=170, gap=60, colors=[RGBColor(0xA7, 0xB8, 0xBC), TEAL],
              label_size=13, cat_size=13)
    chart_title(ch, "Genomes added over ten samples")
    x2 = 9.35
    w2 = W - M - x2
    t = u["today_five"]
    new = u["new_judging"]
    g12 = [A["Q|GD"][k]["gains"] for k in "12"]
    stat(s, x2, BODY_TOP + 1.0, w2, "9 of 10", "samples gain more by refining first; one ties",
         color=TEAL, h=1.35)
    stat(s, x2, BODY_TOP + 2.5, w2, f"{F['F1_das']['gained_hq']} of {F['F1_das']['gained']}",
         "added genomes are high quality; median 72% complete", color=AMBER_TXT, h=1.35)
    stat(s, x2, BODY_TOP + 4.0, w2, f"−{F['R2_das']['lost']}",
         "kept MAGs lost when starting from scratch instead", color=AMBER_TXT, h=1.3)
    footer(s, "Added: ≥ 50% complete, < 10% contaminated, GUNC pass, a species with no kept MAG in its sample · "
              "refine_first/RESULT.md")
    gd = A["Q|GD"]
    five = u["five_samples"]
    r = u["reassembly"]
    notes(s, (
        "Can more genomes be found, and in which order should bins be refined and chosen? Pilot of 2026-12-22 and 23, ten of 39 "
        "salterns samples: the five of the earlier test and five drawn at random, one per sample group. Contigs in no kept MAG, "
        "with those of MAGs that failed quality, were binned again (MetaBAT2 from 1.5 kb, MaxBin2 and CONCOCT from 1 kb). Serious "
        "candidates (at least 250 kb, 50% complete, under 50% contaminated) went through production's refinement loop, those that still "
        "failed were dropped, and DAS Tool 1.1.7 chose among the rest; the 259 kept MAGs were not touched. "
        f"Refining first adds {F['F1_das']['gained']} genomes, choosing first {F['F0']['gained']}, and the wider candidate set without "
        f"refinement {F['F1n_das']['gained']}, so about 25 of the 29 extra come from refining. CheckM1, which took no part in the "
        f"choice, passes {c1['F1_das']} of {F['F1_das']['gained']} against {c1['F0']} of {F['F0']['gained']}. Letting CheckM2 and GUNC "
        f"choose directly adds {F['F1_cg']['gained']}, but at least {q['marker_free_cg']} of them have almost no marker genes and are "
        "probably phage or other mobile DNA, and most of the rest are 50 to 60% complete. Refining and choosing everything from "
        f"scratch loses {F['R2_das']['lost']} of the 259 for no extra genomes. All counts were rebuilt with separate code. Only "
        f"{F['F1_das']['gained_hq']} of the {F['F1_das']['gained']} are high quality. Over all 39 samples the "
        "method adds 265 genomes (2026-12-25), and Andrew adopted it on 2026-12-26; the next slide shows how they join production. All on CPU, no GPU path. Source: {q['source']}. "
        "The test before the pilot (2026-12-21, five samples): can the contigs left over after binning give more genomes at all? "
        "Method, rules fixed before "
        "scoring (2026-12-21, two amendments): five salterns samples, of which three that had not "
        "been looked at before judge (R2_restored_H2O, R1_A_D1, SF2_A_H2O), two random seeds. "
        "Contig pools: contigs in no final MAG; those plus the contigs of MAGs that failed "
        "quality; all contigs; and production's own bins with only the choice of bins changed. "
        "New bins with MetaBAT2 from 1.5 kb, MaxBin2 and CONCOCT from 1 kb. Ways to choose: DAS "
        "Tool 1.1.7 at production's score of 0.5; bins that fail GUNC removed first, then DAS "
        "Tool; CheckM2 1.1.0 and GUNC directly. A gain must pass the keep rule (at least 50% "
        "complete, under 10% contaminated, GUNC pass) and be a species that no kept MAG of the "
        "sample represents. "
        f"Result for the proposed round (second pool, GUNC first): {gd['1']['gains']} and "
        f"{gd['2']['gains']} genomes in the two seeds, {gd['1']['per_sample']:.1f} and "
        f"{gd['2']['per_sample']:.1f} per judging sample "
        f"({(five['1'] + five['2']) / 10:.1f} over all five). Of the {g12[0]} and {g12[1]}, "
        f"{new['1']} and {new['2']} are species with no MAG in the sample; the others are species "
        "whose only MAG had failed quality. The gains have a "
        f"median contamination of {u['median_contamination']}% and completeness of "
        f"{u['median_completeness']}%, and no kept MAG can change, because their contigs are set "
        "aside. Adding the failed MAGs' contigs matters most: without them the gain is "
        f"{per('N|D5'):.1f} to {per('N|GD'):.1f}. Re-binning all contigs loses or merges 8 to 12 "
        "kept MAGs. Choosing by CheckM2 and GUNC finds more "
        f"({A['Q|CG']['1']['per_sample']:.1f} and {A['Q|CG']['2']['per_sample']:.1f} per sample), "
        "less complete (median 70%) and slightly dirtier (4.75% against 4.53% under DAS Tool). "
        f"GUNC before DAS Tool on production's bins, five samples: {t['gained']} gained, {t['lost']} "
        f"lost, {t['merged']} merged; all {t['lost']} lost ones are bins that refinement repairs "
        "later. "
        f"Re-assembly of one sample (R2_C_D2): MEGAHIT 1.2.9 on the {r['pairs_M']} M read pairs "
        f"outside final MAGs gave {r['contigs']:,} contigs ({r['mbp']} Mbp), {r['new_mbp']} Mbp "
        "of it sequence the first assembly lacks, and at most one new organism, in one of two "
        "seeds. Co-assembly was not tested. "
        "Limits. The reading is amended, by a rule written before either flagged sample's results "
        "were read but after the first sample's miss was known: each sample first had to show that the scoring "
        "reproduces production's, and two of the three judging samples missed that by one bin "
        "each (0.51 against 0.5 points of contamination; 2.89 against 1.0 of completeness); all "
        "178 keep decisions agree. Under the strict rule those two are not read and nothing can "
        "be judged; which reading counts is undecided. R1_A_D1 supplies about two thirds of the "
        f"gains, and only {u['hq_judging']['1']} and {u['hq_judging']['2']} of them are high "
        "quality. Five of 39 samples were tested, not chosen at random. Adopting the round means "
        "rerunning the pipeline, about 5 hours per sample. "
        "Decision (Andrew, 2026-12-22): run the second round first as a pilot, then on all samples if "
        "the pilot is promising, and refine every serious candidate bin before DAS Tool and GUNC choose "
        f"among them. Source: {u['source']}."))
    return s


def s18n_rf_merge(prs, D):
    """The 265 refine-first genomes join production without a rebuild: what was checked, on which sample or samples
    (rf_merge_constants.py; the MAG pipeline session's records in mag_pipeline/analysis/refine_first_merge)."""
    u = D["rfm"]
    P, O, R, L, A, G, Q = (u[k] for k in ("pinned", "one_more_reference", "reuse", "labels", "added", "gate_mags", "lane"))
    mv = L["domain_moves"]
    known, unknown, mixed = (mv[k] for k in ("Bacteria -> Archaea (the old lineage already named it)", "Bacteria -> Archaea",
                                             "Bacteria -> Unknown"))
    arch = known + unknown
    F, m = u["final_run"], u["mags"]
    read_t, t = F["read_tables"], u["totals"]
    sp = u["spot"].values()
    n_sp, eq_sp, done = sum(x["n"] for x in sp), sum(x["equal"] for x in sp), len(sp)
    for ok, claim in (
            (P["equal"] == P["tables"] and P["genomes_equal_masked"] == P["genomes"], "the merge's code equals production"),
            (R["equal_masked"] == R["shared"] >= R["linked"] and F["byte_identical"] == F["linked"], "every reused genome equals its rebuild"),
            ([x["differ"] for x in read_t.values()] == [0, 1, 1], "one row of the joint read profile differs, and its taxonomy"),
            ((m["added"], m["added_keep"], m["now_pass"]) == (A["genomes"], A["genomes"] - 1, 1), "all added genomes but one pass again"),
            (L["other"] == 0 and L["equal"] + L["skipped"] == L["built"], "no corrected label differs from a rebuild"),
            (eq_sp == n_sp and {x["n"] for x in sp} == {20} and done == A["samples"], "20 equal genomes in every merged run"),
            (Q["equal"] == Q["tables"] and Q["genomes_equal_masked"] == Q["genomes"], "the lane equals the test run")):
        if not ok:
            raise SystemExit("s18n_rf_merge: no longer true: " + claim)
    s = blank(prs)
    title(s, f"Adding {A['genomes']} genomes without starting over",
          sub="Recompute what changes, reuse the rest, and check both against a full rebuild")
    status_chip(s, "MERGED 29 DEC · CURRENT RUNS SINCE 30 DEC")
    method_flow(s, [
        ("Keep passing MAGs", "production's, unchanged"),
        (f"Add {A['genomes']} genomes", f"in {A['samples']} of {A['samples_all']} samples"),
        ("Reuse what is unchanged", "genomes built at step 7"),
        ("Rerun from step 6", "production's reference set")])
    rows = [("The merge's code repeats production", "one sample; elsewhere, 1 tied read-profile row differs", f"{P['equal']} of {P['tables']}", "result tables identical"),
            ("Reused genomes", "the same sample, against a full rebuild", f"{F['byte_identical']:,} of {F['linked']:,}", "byte-identical"),
            ("Corrected labels", f"all {L['samples']} samples, against a rebuild", f"{L['equal']:,}", f"identical; {L['other']} differ"),
            ("Spot check in every merged run", f"20 reused genomes in each of {done} samples", f"{eq_sp} of {n_sp}", "byte-identical")]
    x0, w0, y0, h, step = M, 8.55, BODY_TOP + 1.05, 0.93, 1.06
    link = rect(s, x0 + 0.5, y0 + h / 2, 0.05, step * 3, SEAFOAM, shape=MSO_SHAPE.RECTANGLE)
    link.name = "Ladder"
    for i, (head, small, num, what) in enumerate(rows):
        y = y0 + i * step
        rect(s, x0 + 1.15, y, w0 - 1.15, h, LIGHT)
        d = rect(s, x0 + 0.195, y + (h - 0.66) / 2, 0.66, 0.66, TEAL, shape=MSO_SHAPE.OVAL)
        d.name = f"Check {i + 1}"
        tf = d.text_frame
        tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
        tf.vertical_anchor = MSO_ANCHOR.MIDDLE
        para(tf, "✓", size=24, bold=True, color=WHITE, font="Segoe UI Symbol", align=PP_ALIGN.CENTER, first=True,
             space_after=0)
        tf = textbox(s, x0 + 1.4, y, 3.95, h, anchor=MSO_ANCHOR.MIDDLE)
        para(tf, head, size=18, bold=True, font=HEAD, first=True, space_after=1)
        para(tf, small, size=13, color=MUTED, space_after=0)
        tf = textbox(s, x0 + 5.35, y, w0 - 5.6, h, anchor=MSO_ANCHOR.MIDDLE)
        para(tf, num, size=24, bold=True, font=HEAD, color=TEAL, align=PP_ALIGN.RIGHT, first=True, space_after=0)
        para(tf, what, size=13, color=MUTED, align=PP_ALIGN.RIGHT, space_after=0)
    x2 = 9.5
    w2 = W - M - x2
    stat(s, x2, y0, w2, f"{m['before']:,} → {m['after']:,}", f"MAGs that pass; high quality {m['before_hq']} → {m['after_hq']}", color=TEAL, h=1.26)
    stat(s, x2, y0 + 1.42, w2, f"{arch:,}", f"genomes relabeled Bacteria → Archaea ({100 * arch / L['equal']:.0f}%); gene content unchanged",
         color=TEAL, h=1.26)
    stat(s, x2, y0 + 2.84, w2, f"{100 * O['contig_map_share']:.1f}%", "of one sample's step-8 contig map changes with a single extra "
         "reference genome, so the set is pinned", color=AMBER_TXT, h=1.27)
    footer(s, "PrGR genomes, 39 salterns samples · mag_pipeline/analysis/refine_first_merge/VALIDATION_FOR_PAPER_AND_SLIDES.md")
    notes(s, (
        f"Refining every serious bin before DAS Tool chooses adds {A['genomes']} genomes that pass the keep rule, in {A['samples']} of "
        f"{A['samples_all']} salterns samples: {m['before']:,} MAGs become {m['after']:,}. Scored again for the "
        f"merge, {m['added_keep']} of the {m['added']} pass (the other fell from 50.1% to 49.8% complete), and one failing production bin passes "
        f"once its shared contigs are gone. {m['added_hq']} of the added are high quality; the set has {m['after_hq']}, from {m['before_hq']}. The "
        "added genomes are weaker than production's earlier MAGs (median 72% complete against 92%). Andrew adopted them on 2026-12-26. Each sample gets a merged run instead of a full rebuild; reusing "
        "the step-7 genomes saves about 16 GB of disk per sample, though little time. "
        "Method: production's passing MAGs stay as they are. A failing production bin that shares contigs with added genomes is withdrawn when "
        "they hold at least half of its sequence, and otherwise trimmed. The pipeline then runs again from step 6; step 7 links production's "
        "probabilistic genomes whose inputs did not change instead of rebuilding them. These are PrGR genomes: nothing here is a flux result. "
        f"First check, on sample {u['gate_sample']}: the merge's code (snapshot of 2026-12-27) with production's MAGs and production's {P['references']:,} reference genomes "
        f"gives production's result in all {P['tables']} tables compared from step 6 to the clearinghouse, among them {P['read_calls']:,} read "
        f"calls, a step-8 contig map of {P['contig_map']:,} lines and read map of {P['read_map']:,}, {P['greedy_clusters']:,} greedy clusters and "
        f"{P['clearinghouse_calls']:,} clearinghouse calls. The {P['genomes']:,} step-7 genomes are equal too, apart from their label fields. One exception, outside those "
        f"tables: of {read_t['profile_joint.tsv']['rows']} rows of the clearinghouse's joint read profile, one names a reference from the other of its "
        "two databases. The two are copies of one genome with the same statistics, and sylph breaks such ties by chance; since 2026-12-29 a tie "
        "rule, applied to all 39 samples, always takes the GTDB copy. "
        f"Why the reference set is pinned: with one more reference genome ({O['references']:,}), {O['tables'] - O['equal']} of {O['tables']} "
        f"tables change, among them {100 * O['contig_map_share']:.1f}% of the contig map's lines ({O['contigs_changed']:,} of "
        f"{O['contigs_with_hits']:,} contigs with hits; counted by contig name, because the map numbers contigs by their place in the pool), "
        f"{O['credit_rows']} of {O['credit_rows_of']} MAG "
        f"credit rows and {O['calls']} of {O['calls_of']:,} clearinghouse calls. That genome had been fetched into the shared cache while an "
        "added genome was refined, so new fetches now go to a folder of their own. "
        f"Second check: all {F['linked']:,} genomes that the final merged run reused are byte-identical to those of that full rebuild, labels "
        f"included. In an earlier test run, before the labels were corrected, all {R['shared']:,} genomes shared with a rebuild were identical with "
        f"the label fields masked ({R['linked']:,} reused, {R['shared'] - R['linked']} built again). "
        "Third check, the labels: production's step-7 genomes were built on 2026-12-15, before a fix of the BV-BRC-to-KBase converter, which had "
        "called every genome Bacteria and cut lineages at their seventh element. The four label fields were rewritten in place on 2026-12-28, after "
        f"each of {L['built']:,} genomes in all {L['samples']} samples had been rebuilt and compared: {L['equal']:,} equal their rebuild once "
        f"relabeled, {L['skipped']} were left for the merged runs to rebuild because their gene DNA had been rewritten since, and {L['other']} "
        f"differ. {arch:,} went from Bacteria to Archaea ({known:,} whose old lineage already said so, {unknown} whose lineage was Unknown) and "
        f"{mixed} merged genomes with sources in both domains to Unknown. Scientific names: {L['name_descendant']:,} "
        f"({100 * L['name_descendant'] / L['equal']:.1f}%) more specific, {L['name_placeholder']:,} replace a placeholder, {L['name_same']:,} "
        f"unchanged, {L['name_other']} on another branch after NCBI reclassifications, {L['name_ancestor']} less specific, {L['name_unknown']} "
        "Unknown. Gene content, features and weights did not change, and no table of the pipeline reads these labels; they matter in KBase, "
        "where the domain can choose a model template. A restore gave back every old byte. "
        f"The merge itself, on the same sample: {G['before']} MAGs become {G['after']} ({G['unchanged']} unchanged, {G['trimmed']} trimmed, "
        f"{G['withdrawn']} withdrawn, {G['added']} added). The production run of 2026-12-28 equals the earlier test run in all {Q['tables']} tables "
        f"of steps 6 and 7 and in its {Q['genomes']:,} genomes, labels masked; it took 164 minutes and 8.6 GB of new disk. "
        f"Fourth check: in each of the {done} merged runs, 20 reused genomes were rebuilt and compared byte for byte after step 7: {eq_sp} of "
        f"{n_sp} are equal. All {done} runs finished by 2026-12-29, none failed, and since 2026-12-30 they are the current runs, with production's "
        "run for the one sample that gains no genome. "
        "One caveat: in five of the runs, steps 7 to greedy cover were built on a second machine. Two test repeats of the check sample "
        "there (next slide) did not meet their declared criterion that every table be equal: the first differed in CheckM2 estimates for 5 of 6,798 pool genomes and in "
        "the reason text of three MAGs, the second only in the read-profile ties described above. Andrew accepted the second machine for these steps on 2026-12-28 and "
        "29, with CheckM2, the pool and the clearinghouse kept on the first; no outcome changed in the repeats. "
        f"What the merge changed, over 39 samples: {u['bins']['withdraw']} failing bins withdrawn and {u['bins']['trim']} trimmed; kept MAGs "
        f"{t['mags'][0]:,} to {t['mags'][1]:,} by the tables (production's {t['mags'][0]:,} include {t['mags'][0] - m['before']} that the CheckM1 "
        f"floor of 2026-12-24 removes, hence {m['before']:,} here); greedy genomes {t['greedy_genomes'][0]:,} to {t['greedy_genomes'][1]:,}; of the "
        f"greedy genomes that quality control admits to the pool, {t['pooled'][0]} to {t['pooled'][1]}, none high quality; no-hit sequence credited to "
        f"MAGs, {t['a1_contigs'][0]:,} to {t['a1_contigs'][1]:,} contigs and {t['a1_pairs'][0]:,} to {t['a1_pairs'][1]:,} read pairs; contigs searched in "
        f"the clearinghouse {t['ch_contigs'][0]:,} to {t['ch_contigs'][1]:,}, and called {t['ch_contig_calls'][0]:,} to {t['ch_contig_calls'][1]:,}. The other "
        "salterns slides still show production's runs before the merge. "
        "The first two checks are of one sample. The code has changed since: the read-tie rule (2026-12-29) and a CheckM2 recipe (2026-12-30, next slide) came after them. Step 6 searches its reads on the GPU; the rest runs on CPU. The raw files of four of the one-sample test runs were deleted on 2026-12-28; "
        "the comparison tables, scripts and reports stay in mag_pipeline/analysis/refine_first_merge (GATE_R2D_REPORT.md, "
        "HEADER_PASS_REPORT.md, gate_R2D, header_pass, per_sample_totals, FF_*_RESULT.md). Numbers: presentations/rf_merge_constants.json, written by rf_merge_constants.py."))
    return s


def s18o_two_machines(prs, D):
    """Backup: why the same pipeline gave slightly different numbers on two machines (mag_pipeline/analysis/ff_parity,
    refine_first_merge/FF_CHECK_RESULT.md, FF_SPLIT_CHECK_RESULT.md, FF_WIDEN_TRIAL_RESULT.md). Andrew, 2026-12-28: the check copies may
    go once the lessons are in the manuscript and the slides."""
    s = blank(prs)
    title(s, "Same code, two machines: why numbers differed",
          sub="Backup · file order, cache size and ties, not a fault of either machine")
    status_chip(s, "NO GENOME'S STATUS CHANGED")
    rows = [["Tool", "What differed", "Cause", "Fix"],
            ["CheckM2, small bins", "5 of 6,798 estimates", "files read in the disk's own order", "sort them · in use"],
            ["CheckM2, MAGs", "11 of 18 estimates", "search chosen by CPU cache, 16 or 32 MB", "always report 16 MB · in use"],
            ["GUNC", "1 of 594 scores", "files joined in the disk's own order", "sort them · tested, not in use"],
            ["sylph", "2 of 158 profile rows", "two copies tie, even on one machine", "take the GTDB copy · in use"],
            ["File copy", "one run stopped", "a link in a chain was not copied", "copy every link · trial to come"]]
    tbl = table(s, M, BODY_TOP + 0.1, W - 2 * M, rows, col_w=[2.45, 2.65, 3.95, W - 2 * M - 9.05], size=16, row_h=0.62)
    for i in (3, 5):
        for r in tbl.cell(i, 3).text_frame.paragraphs[0].runs:
            r.font.color.rgb, r.font.bold = AMBER_TXT, True
    cw, gap = (W - 2 * M - 2 * 0.3) / 3, 0.3
    for i, (v, lab, col) in enumerate([
            ("594 of 594", "genomes with equal CheckM2 estimates on both machines, with both fixes", TEAL),
            ("2,365 of 2,365", "GUNC files equal on both machines, once sorted", TEAL),
            ("5 of 38", "merged runs built partly on the second machine", MUTED)]):
        stat(s, M + i * (cw + gap), BODY_TOP + 4.05, cw, v, lab, color=col, h=1.2)
    footer(s, "mag_pipeline/analysis/ff_parity · refine_first_merge/FF_CHECK_RESULT.md, FF_SPLIT_CHECK_RESULT.md, FF_WIDEN_TRIAL_RESULT.md")
    notes(s, (
        "Why this matters: the MAG pipeline is meant to run on two machines, and a sample should give the same numbers on either. The "
        "first (FM) has a Threadripper 3970X, the second (FF) a Ryzen 9 7950X. One salterns sample, R2_restored_D_shore, was repeated twice with part of "
        "the work on the second machine, against criteria declared before each run: every table equal. Both repeats missed them, and each miss "
        "was traced to its cause. "
        "First repeat (2026-12-28): 835 of 84,085 contig rows differ, only in the reason text of three MAGs, and 5 of 6,798 pool genomes differ in "
        "CheckM2 completeness, for example 4.28 against 4.34; all five fail quality control on both machines. "
        "Cause 1, file order: CheckM2 1.1.0 lists its protein files in the order the file system returns them and searches them with DIAMOND in "
        "chunks of 250 genomes, one hit per protein, so which genomes share a chunk can change a best hit. With the list sorted and "
        "TensorFlow's machine-specific optimizations off, both machines give the same estimates for all pool genomes of two samples. "
        "Cause 2, cache size: for one chunk of 18 MAGs, 11 rows still differed. DIAMOND 2.1.11 chooses between two search methods by "
        "whether its query table fits in the CPU's L3 cache, 16 MB on the first machine and 32 MB on the second, and the two find partly "
        "different best hits. Only a table of 32 MB is affected, roughly 10 to 20 million residues, which covers many calls on whole MAG sets. "
        "Making the second machine report 16 MB gives the first machine's output byte for byte, and the reverse holds too. "
        "Both fixes are one recipe in the pipeline since 2026-12-30 (qc.run_checkm2). It gives byte-equal reports on both machines for the 18 MAGs and for "
        "594 pool genomes in three chunks. The numbers stored in the 39 current runs were all made on the first machine without the "
        "sorted list; rerun with the recipe on 2026-12-30, all 283 of their outputs lead to the same decisions: 167 of 87,216 estimates "
        "change, the largest on a kept MAG from 81.3% to 78.5% completeness, and no quality gate, kept genome or high-quality genome changes. The stored numbers were not replaced. "
        "Cause 3, GUNC: one pool genome had a score of 0.43 on one machine and 0.42 on the other, passing on both, because GUNC joins its files in the disk's order "
        "too. Sorted, all 2,365 files compared are equal. The fix is tested but not in the pipeline; that is Andrew's decision. "
        "Second repeat (2026-12-28, CheckM2 kept on the first machine): everything the second machine made is equal. Two rows of the "
        "clearinghouse's read profile differ, both made on the first machine: sylph breaks an exact tie between two copies of one genome by "
        "chance. Since 2026-12-29 a rule takes the GTDB copy; it moved 15 of 217 tied rows over the 39 samples, at most 0.26% of a sample's no-hit read pairs. "
        "Consequence: Andrew accepted the second machine for steps 7 to greedy cover on 2026-12-28 and 29, with the quality tools kept on the "
        "first, and five of the 38 merged runs were built that way. Two more trials asked whether other kinds of sample can go there: one passed, the "
        "other stopped in step 7 before making any output, because one link in a chain to an archive drive had not been copied. The copy "
        "step now sends every link, and a new trial is declared but not run. "
        "Lessons for any pipeline: sort every file list, pin what a tool reads from the hardware, give ties a rule, and compare machines against "
        "criteria set beforehand. All of these tools run on CPU; they have no GPU path in our stack. Manuscript: Checks on the "
        "merge, and Why quality estimates differ between machines."))
    return s


def s18l_rescue(prs, D):
    """Genomes among the bins DAS Tool dropped (corrected on 2026-12-22, 9:31 PM CST)."""
    u = D["upd"]["rescue"]
    E = u["exclusive_bands"]
    near = [k for k in E if k[0] in "1234"]
    refined, rescued = (sum(E[k][q] for k in near) for q in ("n", "refined_pass"))
    if (u["passing"] != u["exclusive_pass"] + rescued or u["new"] != u["accepted"]
            or u["new"] != u["new_as_is"] + u["new_refined"] or u["new_hq"]):
        raise SystemExit("s18l_rescue: the counts no longer add up")
    s = blank(prs)
    title(s, f"Dropped bins give {u['new']} genomes, none high quality",
          sub=f"What DAS Tool passed over in {u['samples']} salterns samples")
    status_chip(s, "TESTED · NOT ADOPTED")
    method_flow(s, [
        (f"{u['candidates']} dropped bins", "≥ 50% complete by DAS Tool"),
        ("Remove kept DNA", "then CheckM2 + GUNC"),
        ("Refine near misses", "production's loop"),
        ("Remove duplicates", "new to the sample?")])
    bars = [("Dropped bins", u["candidates"], MUTED),
            ("Pass without refining", u["exclusive_pass"], TEAL),
            (f"Pass after refining ({refined} tried)", rescued, TEAL),
            ("Distinct genomes, each\nnew to its sample", u["new"], SEAFOAM)]
    ch = hbar(s, M - 0.1, BODY_TOP + 0.95, 8.6, 4.35, [b[0] for b in bars], [b[1] for b in bars],
              colors=[b[2] for b in bars], fmt="0", vmin=0, vmax=265, gap=50, cat_size=14,
              label_size=16)
    chart_title(ch, "From dropped bins to usable genomes")
    x2 = 9.35
    w2 = W - M - x2
    per = u["new"] / u["samples"]
    stat(s, x2, BODY_TOP + 1.1, w2, f"{per:.1f} vs {u['second_round_per_sample']}",
         "genomes per sample: rescue vs second binning round", color=AMBER_TXT, h=1.5)
    stat(s, x2, BODY_TOP + 2.85, w2, f"{u['new_comp_median']:.0f}% / {u['new_cont_median']:.0f}%",
         "median completeness / contamination", color=TEAL, h=1.5)
    footer(s, "Kept: ≥ 50% complete, < 10% contaminated, GUNC pass · the two tests share only 3 "
              "samples · predas_rescue/RESULT.md (corrected 22 Dec)")
    pct_ = lambda k: f"{E[k]['refined_pass']} of {E[k]['n']}"                                # noqa: E731
    R = u["production_rate"]
    k1, k2, k3, k4 = near
    n_ok, n_all = u["production_rescued"]
    notes(s, (
        "DAS Tool returns one set of bins per sample, and the bins it passes over never reach the MAG "
        "pipeline. How many of them are usable? Method, rules written on 2026-12-21 before scoring, "
        f"with no pass mark (the bins of three samples had already been scored for the second-round test): "
        f"the {u['samples']} samples whose complete bin sets were at hand, and the "
        f"{u['candidates']} bins of MetaBAT2, MaxBin2 and CONCOCT that DAS Tool did not select although "
        "it rated them at least 50% complete, and that have less than half of their sequence in the "
        "bins it selected. Each was scored with CheckM2 and GUNC as binned and again "
        "without the contigs that a kept MAG of its sample holds; the second score decides. Near misses "
        "(at least 50% complete, and 10 to 50% contaminated or, below that, failing GUNC) went through "
        "production's refinement loop, with the sample's kept MAGs present as competitors for doubtful "
        "contigs. Of the same genome found by two binners the better one is kept. A genome is new if no "
        "kept MAG is of its species (ANI at least 95). "
        f"Result: {u['whole_pass']} bins pass as binned and {u['exclusive_pass']} once the shared DNA is "
        f"out; refinement rescues {rescued} of {refined} near misses; without duplicates, {u['new']} "
        f"genomes remain ({u['new_as_is']} as they are, {u['new_refined']} refined), all of species that "
        f"no kept MAG of their own sample has and {u['new_species_to_collection']} of species that no "
        f"kept MAG of the 39 samples has. None is high quality: medians of {u['new_comp_median']:.0f}% "
        f"complete and {u['new_cont_median']:.1f}% contaminated, {u['new_mbp']:.1f} Mbp in all. "
        f"Refinement by how a bin missed: GUNC only {pct_(k1)} (on DAS Tool's own bins in production "
        f"{100 * R[k1]:.0f}% pass), contamination 10 to 20% {pct_(k2)} ({100 * R[k2]:.0f}%), 20 to 30% "
        f"{pct_(k3)} ({100 * R[k3]:.0f}%), 30 to 50% {pct_(k4)} ({100 * R[k4]:.0f}%); in production it "
        f"rescued {n_ok} of {n_all}. It mostly judges contigs against reference genomes, and 58 of the "
        f"{refined} have none. "
        f"Beside the second binning round (the earlier five-sample test in the previous slide's notes): {per:.1f} genomes per sample "
        f"against {u['second_round_per_sample']}, and neither touches a kept MAG. In the "
        f"{u['shared_samples']} samples that both tests cover, that round finds none of the 3 rescued "
        "genomes, so doing both would add nearly the full sum, judging by these few. "
        "Correction: the first version (17 genomes, 9 rescued) ran the refinement without coverage "
        "evidence and mixed the contig taxonomy of different binners. It was fixed and repeated on "
        f"2026-12-22; the corrected code returned production's own contigs and keep decisions for all "
        f"{u['control_bins']} bins of two samples. "
        "Limits: 15 of 39 samples, not a random draw; quality is as CheckM2 and GUNC estimate it, and "
        "one of the 16 lies within half a point of a threshold. Nothing is adopted: taking them in "
        "changes the pipeline's input for each sample, about 5 hours to rerun, so they would best join "
        "the second round. All on CPU: CheckM2, GUNC, skani and minimap2 have no GPU path in our "
        f"stack. Source: {u['source']}."))
    return s


# ------------------------------------------------------------------ section openers
# (tab label, the section's question, its answer in one line, its slides). The first five method
# slides and s06b-s06g need no opener: s03_pipeline is their map.
SECTIONS = (
    ("New organisms", "Does it work on an organism it has never seen?",
     "Family calls and two thirds of the genes carry over; the genus suffers most",
     (s07_validation, s08_regions, s09_denominators, s14_depth, s09b_tau995, s09c_bracket,
      s21_random_panel, s20_panel_space, s22_three_panel, s19_two_panel, s09d_classifiers)),
    ("PICRUSt2", "How does it compare with PICRUSt2?",
     "Ahead where it answers with its own reference; behind on a shared one",
     (s10_benchmark_design, s11_results, s12_novelty, s13_ceiling, s13b_dialect, s15_kfold_design,
      s16_kfold_result, s17_phenotype, s17b_c12_cause, s17c_c12_fix, s17d_template_audit,
      s17e_draft_loops)),
    ("The vote", "Can relatives vote on gene content?",
     "Yes: the default, close to PICRUSt2 where it answers; it now counts function strings",
     (s16b_vote_method, s16c_vote_result, s16d_vote_tiers, s16e_vote_calibration,
      s16f_vote_extensions, s16f2_vote_trees, s16l_string_vote, s16o_domain_filter)),
    ("Beyond BV-BRC", "Can genomes without BV-BRC annotation join?",
     "SEED comes closest, even by its fast route; borrowing works only within a species",
     (s18b_accession_map, s16j_venues, s16m_rast_table, s16k_borrow)),
    ("MAGs", "What if the input is a genome, not a 16S?",
     "When both answer, the MAG beats the amplicon; it answers for about a third",
     (s20_mag_build, s19_mag_why, s19b_picrust2_mags, s16_mag_arm, s17_crossover, s18_abstain,
      s23_reversal)),
    ("Flux", "Do the models behave like the real ones?",
     "Agreement follows gene content; two model faults keep the older values provisional",
     (s18c_gem_design, s18d_gem_result, s16g_vote_flux, s16h_blend, s16i_vote_mag_n1,
      s18h_panel10k, s18i_gapfill_screen, s18m_split_strings, s16n_string_models)),
    ("Salterns", "What does it add to real samples?",
     "Most leftover reads hit no reference; a second binning round adds genomes",
     (s18j_fragment_fates, s18e_greedy_prod, s18f_greedy_qc, s18g_clearinghouse, s18k_rebin,
      s18n_rf_merge, s18o_two_machines, s18l_rescue)),
)


# what an opener's notes add for one section
SECTION_NOTES = {
    "Flux": "Say here what the PROVISIONAL label on several slides means: the pinned model-building "
            "library had two faults, a gapfill screen that let ATP loops through and names with "
            "several functions that were not found. Each has its own slide near the end of the "
            "section. The last slide, function strings against families, has both repaired, and so has the "
            "10,000-genome panel, whose slide shows the scores of the rebuild (2026-12-31).",
}


def _opener(i):
    """The slide that opens section i: its question, the answer in one line, and where we are."""
    def f(prs, D):
        s = blank(prs)
        background(s, DEEP)
        lab, question, answer, fns = SECTIONS[i]
        tf = textbox(s, M, 2.35, W - 2 * M, 2.4)
        para(tf, question, size=40, bold=True, color=WHITE, font=HEAD, first=True, space_after=10)
        para(tf, answer, size=22, color=MINT, font=HEAD, space_after=0)
        gap = 0.16
        w = (W - 2 * M - gap * (len(SECTIONS) - 1)) / len(SECTIONS)
        for k, sec in enumerate(SECTIONS):
            here = k == i
            c = rect(s, M + k * (w + gap), 6.35, w, 0.42, MINT if here else RGBColor(0x0A, 0x4A, 0x55),
                     adj=0.3)
            ctf = c.text_frame
            ctf.margin_left = ctf.margin_right = ctf.margin_top = ctf.margin_bottom = 0
            ctf.vertical_anchor = MSO_ANCHOR.MIDDLE
            para(ctf, sec[0], size=13, bold=here, color=INK if here else MINT, align=PP_ALIGN.CENTER,
                 first=True, space_after=0)
        notes(s, f"Section {i + 1} of {len(SECTIONS)}, {len(fns)} slides. {question} In short: "
                 f"{answer[0].lower() + answer[1:] if not answer.startswith(('SEED', 'Yes')) else answer}. "
                 "The slides that follow give the tests and their limits."
                 + (" " + SECTION_NOTES[lab] if lab in SECTION_NOTES else ""))
        return s
    f.__name__ = f"opener_{i + 1}"
    return f


OPENERS = tuple(_opener(i) for i in range(len(SECTIONS)))
REGIME.update({f.__name__: None for f in OPENERS})      # no result of their own


def main():
    global CURRENT_SLIDE
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=None,
                    help="default presentations/prFBA_updates_2026-12.pptx "
                         "(prFBA_updates_2026-10_d20.pptx at --depth 20; the 2026-10 "
                         "files are the decks as of 2026-11-01)")
    ap.add_argument("--depth", type=int, default=100, choices=[20, 100],
                    help="amplicon record depth whose results the deck reports (default 100, "
                         "the standard since the depth-100 rerun; 20 rebuilds the earlier deck)")
    ap.add_argument("--rule", default="union", choices=["legacy", "union"],
                    help="--depth 100 only: selection rule of the original-panel and "
                         "three-panel inputs (default union, the exact-tie rule the paper "
                         "uses throughout since 2026-10-27; legacy is the optional reducer)")
    ap.add_argument("--constants", default=None,
                    help="--depth 100 only: JSON with SELF_TOP20/SELF_SAT/SELF_CRED/EMPTIED")
    args = ap.parse_args()
    configure_depth(args.depth, args.rule, args.constants)
    if args.out is None:
        args.out = os.path.join(REPO, "presentations", "prFBA_updates_2026-12.pptx"
                                if args.depth == 100 else "prFBA_updates_2026-10_d%d.pptx" % args.depth)
    D = load()
    D["greedy"] = load_greedy()          # the earlier chain's 27 samples (name match, notes only)
    cm = D["ctl"]["C12"].get("measured") or {}
    D["c12_rescored"] = bool(D["c12fix"] and ("phenotype_gf" + D["amend_tag"] + "/") in
                             (cm.get("binding") or {}).get("phenotype_summary", ""))
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(W), Inches(H)
    gem_slides = (s18c_gem_design, s18d_gem_result)
    vote_slides = (s16b_vote_method, s16c_vote_result, s16d_vote_tiers,
                   s16e_vote_calibration, s16f_vote_extensions, s16f2_vote_trees)
    if D["cons"] is None:
        print("[make_deck] consensus_constants.json absent: consensus-vote slides skipped")
    if D["gem"] is None:
        print("[make_deck] gem_flux_validation summary.json absent: GEM slides skipped")
    order = (s01_title, s02_problem, s03_pipeline, s04_alignment, s05_selection,
             s06_synthetic, s06b_weighting, s06c_calibration, s06d_wobj,
             s06f_estimators, s06g_objective)
    for opener, (*_, fns) in zip(OPENERS, SECTIONS):
        order += (opener,) + fns
    order += (s24_audit, s15_next)
    for fn in order:
        if fn in gem_slides and D["gem"] is None:
            continue
        if fn is s18g_clearinghouse and not os.path.exists(CLEARINGHOUSE_PY):
            print("[make_deck] overview_clearinghouse.py absent: clearinghouse slide skipped")
            continue
        if fn in vote_slides and D["cons"] is None:
            continue
        if fn is s16f2_vote_trees and (D["cons"] is None or not D["cons"].get("trees")):
            continue
        if fn is s16g_vote_flux and (D["cons"] is None or not D["cons"].get("gem")
                                     or not D["cons"].get("stage_o")):
            continue
        CURRENT_SLIDE = fn.__name__
        _STATS.clear()
        fn(prs, D)
        regime_tag(prs.slides[len(prs.slides) - 1], fn.__name__)
        if _STATS:                      # one value size for all of a slide's stat cards
            size = min(v for _, v in _STATS)
            for run, _ in _STATS:
                run.font.size = Pt(size)
    prs.core_properties.title = "PrGR and prFBA project update"
    prs.core_properties.author = "Andrew Freiburger"
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    prs.save(args.out)
    print(f"[make_deck] {len(prs.slides.__iter__.__self__._sldIdLst)} slides -> {args.out}")


if __name__ == "__main__":
    main()
