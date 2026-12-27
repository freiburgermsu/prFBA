#!/usr/bin/env python
"""One JSON and one markdown table (with its PDF) per part, from the summaries of ec.py, gem.py and stageo.py.

  report.py ec     --groups pilot rest        -> out/report/ec.json, ec.md, ec.pdf
  report.py gem    [--setup repaired]         -> out/report/gem_<setup>.*
  report.py stageo [--setup historical]       -> out/report/stageo_<setup>.*
Descriptive only: values, paired differences and intervals, no verdicts."""
import argparse
import json
import os
import subprocess
import sys
import time

import common as C

OUT = os.path.join(C.OUT, "report")
NAMES = {"pgfam": "PGFam vote", "string": "String vote", "role": "Role vote", "picrust2": "PICRUSt2", "cvmap": "PGFam vote, family-to-EC map"}
CON = [f"{a}-{b}" for a, b in C.CONTRASTS]
CON_NAME = {"string-pgfam": "String − PGFam", "role-pgfam": "Role − PGFam", "role-string": "Role − string"}


def ci(x, key="mean", k=4, sign=False):
    """'0.8063 (0.7845 to 0.8135)' of {'mean' | 'est' | ..., 'ci95': [lo, hi]}."""
    v, c = x.get(key, x.get("est")), x.get("ci95") or x.get(f"{key}_ci")
    if v is None:
        return "–"
    s = f"{v:{'+' if sign else ''}.{k}f}"
    return s + (f" ({c[0]:.{k}f} to {c[1]:.{k}f})" if c else "")


def table(head, rows):
    return ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)] + ["| " + " | ".join(str(x) for x in r) + " |" for r in rows] + [""]


def write(name, data, lines):
    os.makedirs(OUT, exist_ok=True)
    C.dump(data, os.path.join(OUT, name + ".json"))
    md = os.path.join(OUT, name + ".md")
    with open(md, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    subprocess.run([sys.executable, os.path.join(C.DOCS, "repo_reports", "md_to_pdf.py"), md], check=True)
    print(md, os.path.join(OUT, name + ".json"))


def stamp(store):
    return f"Written {time.strftime('%F %-I:%M %p %Z')}. Values and paired differences with 95% intervals; no thresholds. fv1 snapshot: {store['genomes']:,} genomes, records {store['records_sha256'][:12]}."


# ---------------------------------------------------------------- ec
METRICS = [("ec", "EC F1, truth from the organism's strings"), ("ecu", "the same, benchmark's EC universe"), ("ecf", "EC F1, benchmark's PGFam-based truth"),
           ("rx", "Template-reaction F1"), ("fn", "Named-function F1, single functions"), ("fnb", "the same, EC numbers ignored"), ("fns", "Named-function F1, whole strings")]


def ec(a):
    S = {g: json.load(open(os.path.join(C.OUT, "ec", f"summary_{g}.json"))) for g in a.groups}
    L = ["# Gene content: PGFam, string and role votes on the EC benchmark", "",
         f"Written {time.strftime('%F %-I:%M %p %Z')}. Values and paired differences with 95% intervals; no thresholds.",
         "Intervals: bootstrap over holdout groups (2,000 draws, seed 1729).", ""]
    for g, s in S.items():
        o, arms = s["overall"], ("pgfam", "string", "role", "picrust2")
        L += [f"## {'The 263 pilot groups' if g == 'pilot' else 'All other groups' if g == 'rest' else 'All groups'}", "",
              f"{s['cells']:,} answered cells, {s['groups']} groups with answered cells, {s['organisms']:,} organisms. fv1 snapshot: {s['meta']['store']['genomes']:,} genomes, "
              f"records {s['meta']['store']['records_sha256'][:12]}. The largest group holds {100 * s['largest_group_share_of_cells']:.0f}% of the cells; the second table weighs every group the same.", ""]
        L += table(["Mean per cell"] + [NAMES[x] for x in arms], [[t] + [ci(o[m]["f1"][x]) if x in o[m]["f1"] else "–" for x in arms] for m, t in METRICS])
        L += table(["Mean of the group means"] + [NAMES[x] for x in arms],
                   [[dict(METRICS)[m]] + [f"{v[x]:.4f}" if x in v else "–" for x in arms] for m, v in s["mean_of_group_means"].items()])
        L += table(["Paired difference"] + [CON_NAME[c] for c in CON] + ["Role − PICRUSt2"],
                   [[t] + [ci(o[m]["difference"][c], sign=True) if c in o[m]["difference"] else "–" for c in CON + ["role-picrust2"]] for m, t in METRICS])
        for by, lab in (("region", "Region"), ("tier", "Rank-1 identity"), ("pgfam_share", "PGFam share of the relatives' strings")):
            L += table([lab, "Cells", "PGFam vote EC F1", "String − PGFam, EC", "Role − PGFam, EC", "Role − PGFam, EC (PGFam truth)", "Role − PGFam, reactions"],
                       [[k, f"{x['cells']:,}", ci(x["ec"]["f1"]["pgfam"])] + [ci(x[m]["difference"][c], sign=True) for m, c in
                        (("ec", "string-pgfam"), ("ec", "role-pgfam"), ("ecf", "role-pgfam"), ("rx", "role-pgfam"))] for k, x in s["breakdown"][by].items()])
        c = s["pgfam_share_cuts"]
        L += [f"PGFam share thirds are cut at {c[1]:.3f} and {c[2]:.3f}.", "", "**EC numbers in the role key** ('X (EC 1.2.3.4)' and 'X' are different votes)", ""]
        e = s["ec_digits_in_role_key"]
        L += table(["Per cell", "Value"], [["Named functions among the relatives", e["named_functions_among_relatives_per_cell"]],
                                           ["of those, carried under two or more keys", f"{e['of_those_carried_under_2plus_keys_per_cell']} ({100 * e['share']:.2f}%)"],
                                           ["Functions that would win only without EC numbers in the key", e["functions_that_win_only_without_ec_digits_per_cell"]],
                                           ["of those, split between 'with' and 'without' an EC number", e["of_those_split_between_with_and_without_ec_per_cell"]]]
                   + [[f"F1 change if EC numbers were ignored: {dict(METRICS)[m]}", ci(v, sign=True)] for m, v in e["f1_ecfree_minus_role"].items()])
        k = s["meta"]["controls"]
        L += [f"Checks: the PGFam vote recomputed from fv1 equals the stored benchmark vote in {k['cvmap_equals_benchmark_vote']:,} of {k['cells']:,} cells; PICRUSt2's F1 equals the stored value in "
              f"{k['picrust2_f1_equals_benchmark']:,}. Cells with a neighbour that only strings can use: {s['cells_with_neighbours_only_strings_can_use']:,}.", ""]
    write("ec", S, L)


# ---------------------------------------------------------------- gem
GEM = [("biolog_jaccard", "Biolog growth, Jaccard"), ("biolog_mcc", "Biolog growth, MCC"), ("flux_glc_internal", "Glucose fluxes, internal"),
       ("flux_glc_exchange", "Glucose fluxes, exchange"), ("flux_biolog_internal_mean", "Biolog-media fluxes, internal"), ("fva_required_jaccard", "Required reactions, Jaccard"),
       ("atp_core_jaccard", "Core ATP media, Jaccard"), ("atp_gs_jaccard", "Genome-scale ATP media, Jaccard"), ("rxn_jaccard_gene", "Reactions with a gene, Jaccard"),
       ("rxn_jaccard_final", "Final reactions, Jaccard"), ("gapfill_new", "Gapfilled reactions"), ("gapfill_truth_share", "Gapfilled reactions the organism has a gene for"),
       ("prfba_twotier_vs_truth", "prFBA fluxes, p = 1"), ("prfba_shipped_vs_truth", "prFBA fluxes, p = vote share")]


def gem(a):
    S = json.load(open(os.path.join(C.OUT, "gem", a.setup, "summary.json")))
    L = [f"# Metabolic models: PGFam, string and role votes ({a.setup} model setup)", "", stamp(S["store"]), f"ModelSEEDpy: {S['modelseedpy']}. "
         "Each value compares an arm's model with the organism's own model, built the same way. An arm's mean covers the organisms scored in that arm, "
         "a paired difference those scored in both. Every readout of score.py is in the JSON.", ""]
    for mode, s in S["modes"].items():
        L += [f"## {'Whole strings' if mode == 'whole' else 'Split strings'}", ""] + ([] if mode == "split" else ["The builder does not match multi-function strings here, in the organism's own model either. The role vote's "
              "functions are single already, so its models hold reactions this truth lacks; compare it with the others under split strings.", ""]) + ["Organisms: " + ", ".join(f"{k} {v}" for k, v in s["organisms"].items()) + ".", ""]
        rows = []
        for k, g in s["gates_all_organisms"].items():
            rows.append([k, g["organisms"], g["not_built"] + g["build_error"], g["atp_from_nothing"], g["prfba_not_optimal"], g["pass"], ", ".join(f"{w} {n}" for w, n in g["gated"].items()) or "–"])
        L += table(["Model", "Organisms", "Missing or failed", "Make ATP from nothing", "prFBA solve failed", "Pass all gates", "Gated by"], rows)
        for reg, name in (("fl", "Full-length 16S"), ("v4", "V4")):
            L += [f"**{name}**: mean per organism, and mean paired difference", ""]
            L += table(["Readout"] + [NAMES[x] for x in C.ARMS] + [CON_NAME[c] for c in CON],
                       [[t] + [ci(s["metrics"][f"{x}_{reg}"].get(m, {}), k=3) for x in C.ARMS] +
                        [ci({"mean": p["mean_diff"], "ci95": p["mean_diff_ci"]}, k=3, sign=True) if "mean_diff" in p else f"n = {p.get('n', 0)}"
                         for x, y in C.CONTRASTS for p in [s["paired"][f"{x}_{reg}-{y}_{reg}"].get(m, {})]] for m, t in GEM])
    write(f"gem_{a.setup}", S, L)


# ---------------------------------------------------------------- stage O
SO_ROWS = [("taf_two_tier|truth ec|mid", "Truth-absent flux, p = 1, truth: own strings' ECs"), ("taf_two_tier|truth role|mid", "the same, truth also accepts the PGFam role set"),
           ("taf_tuned_est|truth ec|mid", "Truth-absent flux, tuned objective, truth: own strings' ECs"), ("taf_tuned_est|truth role|mid", "the same, PGFam role set accepted"),
           ("static_precision|truth ec", "Gene-backed reactions the organism has"), ("static_precision|truth role", "the same, PGFam role set accepted"),
           ("truth_reactions_recovered", "Organism's reactions recovered"), ("n_gene_backed", "Gene-backed reactions"), ("n_gapfilled", "Gapfilled reactions")]


def stageo(a):
    S = json.load(open(os.path.join(C.OUT, "stageo", a.setup, "summary.json")))
    fb = json.load(open(os.path.join(C.OUT, "stageo", "population_role.json")))["meta"]["fv_bench"]
    store, chk = fb["store"], fb["checks"]
    arms = [x for x in C.ARMS if x in S["arms"]]
    L = [f"# Stage O: PGFam, string and role votes ({a.setup} model setup)", "", stamp(store), f"ModelSEEDpy: {S['modelseedpy']}. {S['scored_in_every_arm']} of {S['n_amplicons']} amplicons scored in every arm.",
         "Averages use Stage O's population weights (87% with one selected genome); intervals: bootstrap over holdout groups. Lower truth-absent flux is better.",
         f"The truth ECs come from the organism's own strings, not limited to the benchmark's EC universe: they equal the stored Stage O truth in {chk.get('ec_truth_equals_stored', 0)} of {S['n_amplicons']} amplicons, "
         f"the PGFam-role truth in {chk.get('role_truth_equals_stored', 0)}. Do not compare these values with the stored runs.", ""]
    if not S["pooled_estimates_complete"]:
        L += [f"**Incomplete:** only the strata {S['strata']} are present, so there are no weighted averages; the amplicons one by one:", ""]
    L += table(["Arm", "Built", "Status", "Make ATP or biomass from nothing"], [[NAMES.get(x, x), v["rows"], "; ".join(f"{k} {n}" for k, n in v["status"].items()), v["fail_atp_from_nothing"]] for x, v in S["arms"].items()])
    if not S["pooled_estimates_complete"] and "per_amplicon" in S:
        L += table(["Amplicon", "Arm", *(dict(SO_ROWS)[n] for n in next(iter(next(iter(S["per_amplicon"].values())).values())))],
                   [[k, NAMES[x]] + [f"{y:.4f}" for y in v.values()] for k, z in S["per_amplicon"].items() for x, v in z.items()])
    if S.get("mean"):
        for w, name in (("B", "All answered amplicons"), ("A", "Two or more selected genomes")):
            L += [f"**{name}**", ""] + table(["Readout"] + [NAMES[x] for x in arms] + [CON_NAME[c] for c in CON if c in S["difference"]],
                                             [[t] + [ci(S["mean"][x][n][w], k=3) for x in arms] + [ci(v[n][w], k=3, sign=True) for v in S["difference"].values()] for n, t in SO_ROWS])
    if "control_equals_stored_rows" in S:
        c = S["control_equals_stored_rows"]
        L += [f"Check: rerunning the stored benchmark population gives the stored rows in {c['equal']} of {c['compared']} amplicons.", ""]
    write(f"stageo_{a.setup}", S, L)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("part", choices=("ec", "gem", "stageo"))
    ap.add_argument("--groups", nargs="+", choices=("pilot", "rest", "all"), default=["pilot", "rest"])
    ap.add_argument("--setup", choices=("repaired", "historical", "p10kfix"))
    a = ap.parse_args()
    a.setup = a.setup or ("historical" if a.part == "stageo" else "repaired")
    {"ec": ec, "gem": gem, "stageo": stageo}[a.part](a)
