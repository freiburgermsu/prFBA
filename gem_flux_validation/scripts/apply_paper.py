#!/usr/bin/env python
"""Insert the GEM flux validation into prFBA_paper/prFBA.tex (main). Every number comes from
the generated files of the scored run; every edit must match exactly once or nothing is written.
Usage: apply_paper.py --run <run> --tex <prFBA.tex>"""
import argparse
import os

ap = argparse.ArgumentParser()
ap.add_argument("--run", required=True)
ap.add_argument("--tex", required=True)
ap.add_argument("--dry", action="store_true")
a = ap.parse_args()
rd = lambda f: open(os.path.join(a.run, f)).read().rstrip("\n")  # noqa: E731
s = open(a.tex).read()

section = "\n".join([
    "\\subsection{Metabolic models from probabilistic genomes}\\label{sec:gemflux}",
    "The validations above score the gene content of the selected references against the source "
    "genome, but the object prFBA simulates is a metabolic model, so we also asked whether a model "
    "built from a probabilistic genome behaves like the model of the organism's own genome.",
    "Each comparison is between two models built by the same procedure, one from the truth genome "
    "and one from an arm's genome set, so it measures how much of the truth model's predicted "
    "behavior a selection carries, not agreement with measured phenotypes.",
    "",
    rd("paper_construction.tex"),
    "",
    rd("paper_results.tex"),
    "",
    rd("paper_table.tex"),
    "",
    rd("paper_figure.tex"),
    "",
    ""])

edits = [
    # abstract: one sentence after the region-penalty sentence
    ("where full-length queries abstain more often (coverage 0.890 against 0.933 under either "
     "rule).\n",
     "where full-length queries abstain more often (coverage 0.890 against 0.933 under either "
     "rule).\n" + rd("paper_abstract.tex") + "\n"),
    # validation intro: reporting order
    ("where it does and where the two markers can be compared organism by organism; then a "
     "repetition",
     "where it does and where the two markers can be compared organism by organism; then "
     "metabolic models built from the probabilistic genomes of both markers, compared with the "
     "model of the organism's own genome; then a repetition"),
    # validation intro: exceptions to 'no arm solves the objective'
    ("; the other exceptions, two post-hoc in-silico tests that solve \\Cref{eq:objective} with "
     "an EC-set analogue of \\Cref{eq:frequency} or with a neighbor-and-clade estimate, are "
     "reported with the objective (the \\nameref{sec:prfba} section).",
     "; the other exceptions are two post-hoc in-silico tests that solve \\Cref{eq:objective} "
     "with an EC-set analogue of \\Cref{eq:frequency} or with a neighbor-and-clade estimate, "
     "reported with the objective (the \\nameref{sec:prfba} section), and the genome-scale model "
     "comparison, which solves \\Cref{eq:objective} on glucose with each arm's weights as an "
     "exploratory readout (the \\nameref{sec:gemflux} section)."),
    ("Apart from those tests, a metabolic model enters at one place only, the phenotype readout "
     "of the \\nameref{sec:sharedref} section.\nThere, ModelSEED draft models",
     "Apart from those tests, metabolic models enter at two places: the phenotype readout of the "
     "\\nameref{sec:sharedref} section, and the genome-scale model comparison of the "
     "\\nameref{sec:gemflux} section, which builds models from the 16S and MAG selections of 200 "
     "panel organisms and compares them with the model of each organism's own genome.\n"
     "In the phenotype readout, ModelSEED draft models"),
    ("What this work validates is therefore the reference selector, with GEM reconstruction "
     "exercised only as a downstream readout of it; the objective of \\Cref{eq:objective} is "
     "evaluated only by the post-hoc in-silico tests of the \\nameref{sec:prfba} section,",
     "What this work validates is therefore the reference selector, with GEM reconstruction "
     "exercised only as downstream readouts of it (the phenotype readout and the genome-scale "
     "model comparison); the objective of \\Cref{eq:objective} is evaluated only by the post-hoc "
     "in-silico tests of the \\nameref{sec:prfba} section and, as an exploratory readout, in the "
     "genome-scale model comparison,"),
    # reconstruction section: pointer
    ("and each reaction carries its function's weight as an attribute consumed by the prFBA "
     "objective (the \\nameref{sec:prfba} section).\n",
     "and each reaction carries its function's weight as an attribute consumed by the prFBA "
     "objective (the \\nameref{sec:prfba} section).\n"
     "The \\nameref{sec:gemflux} section builds such models from the unweighted merges of the 16S "
     "and MAG selections of 200 panel organisms and compares them with the model of each "
     "organism's own genome.\n"),
    # new subsection before the panel-composition subsection
    ("\\subsection{Panel composition: three sampling schemes}\\label{sec:twopanel}",
     section + "\\subsection{Panel composition: three sampling schemes}\\label{sec:twopanel}"),
    # discussion
    # (this line held three sentences; the edit puts each on its own line)
    ("and \\Cref{eq:objective} only in two post-hoc in-silico tests on selections of the "
     "controlled benchmark (the \\nameref{sec:prfba} section). In the first, the weighting",
     "and \\Cref{eq:objective} only in two post-hoc in-silico tests on selections of the "
     "controlled benchmark (the \\nameref{sec:prfba} section) and as an exploratory readout of "
     "the genome-scale model comparison (the \\nameref{sec:gemflux} section).\nIn the first, "
     "the weighting"),
    ("so the internal weights only choose among solutions of equal exchange flux. A second "
     "post-hoc test shows",
     "so the internal weights only choose among solutions of equal exchange flux.\nA second "
     "post-hoc test shows"),
    ("In this work the MAG front end has been evaluated only as a selector: no validation arm "
     "scores a MAG's probability-weighted merge against truth,",
     "In this work the MAG front end has been evaluated as a selector and, in the genome-scale "
     "model comparison, through models built from the unweighted merge of its selection (the "
     "\\nameref{sec:gemflux} section): no validation arm scores a MAG's probability weights "
     "against truth,"),
    # limitations: the objective's scope claim names the GEM comparison too
    ("with the first test's decision rules adopted after a smoke run and the second's "
     "configuration chosen on 121 of the 201 holdout groups, and with no measured flux, growth or "
     "exchange to compare against;",
     "with the first test's decision rules adopted after a smoke run and the second's "
     "configuration chosen on 121 of the 201 holdout groups, and with no measured flux, growth or "
     "exchange to compare against, and otherwise only as an exploratory readout of the "
     "genome-scale model comparison, which compares models with models (the "
     "\\nameref{sec:gemflux} section);"),
    # limitations: the released estimate was also used, exploratorily, for flux
    ("its released form, used for selections of two or more genomes, was checked on the "
     "10{,}000-organism panel for calibration and ranking but not for flux (the "
     "\\nameref{sec:validation} section).",
     "its released form, used for selections of two or more genomes, was checked on the "
     "10{,}000-organism panel for calibration and ranking (the \\nameref{sec:validation} "
     "section), and for flux only in the exploratory model-against-model readout of the "
     "genome-scale model comparison (the \\nameref{sec:gemflux} section)."),
    # limitations: GEM comparison sentence after the reconstruction-limitations line
    ("The implementation at ModelSEEDpy c2e31a0 adds a practical limit:",
     rd("paper_limitations.tex") + "\n"
     "The implementation at ModelSEEDpy c2e31a0 adds a practical limit:"),
]
for old, new in edits:
    n = s.count(old)
    if n != 1:
        raise SystemExit(f"apply_paper: {n} matches for: {old[:80]!r}")
    s = s.replace(old, new)
if a.dry:
    print("dry run: all", len(edits), "edits match once")
else:
    open(a.tex, "w").write(s)
    print("applied", len(edits), "edits to", a.tex)
