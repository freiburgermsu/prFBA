import sys; sys.path.insert(0, '/tmp/claude-1000/-home-freiburger-Documents-prFBA/0d5f9fac-fbf1-57cf-b710-0be7653100ff/scratchpad/fix3')
from apply import apply
E = []
# #4 (line 558) and line 540
E.append((r"""That neighborhood is the released estimate's (the \nameref{sec:recon} section): the hits""",
r"""That neighborhood is the released estimate's (the \nameref{sec:recon} section), except that it is kept in identity order rather than with the exact-tie references first, so that where a species has several assemblies in the record another assembly may stand for a tied reference (46 of the 400 records of the genome-scale model comparison, and none of the 50{,}842 answered queries of the controlled benchmark): the hits"""))
E.append((r"""A post-hoc variant, which is not released, uses the same neighborhood to decide""",
r"""A post-hoc variant, which is not released, uses nearly the same neighborhood to decide"""))
# #1
E.append((r"""The EC prediction is the union of the EC numbers that the gene-family cache assigns to the families of $\hat{G}$, restricted to the benchmark's EC vocabulary;""",
r"""The EC prediction is the union of the EC numbers in the BV-BRC product strings of the families of $\hat{G}$ (the shared map of the \nameref{sec:picrust2} section), restricted to the benchmark's EC vocabulary;"""))
# #2
E.append((r"""Two flux tests, declared with the vote's rule and specified before any model was built from it, build models from the vote.""",
r"""Two flux tests, declared in the vote's rule before any consensus model was built and detailed in clarifications written before any of their results were scored, build models from the vote."""))
# #5
E.append((r"""In the objective test of the \nameref{sec:prfba} section, each of its 360 amplicons, all of which the vote answers, is rebuilt with the vote's EC set in place of the union's and every other input unchanged, through the same harness and pins, and solved under the two-tier, released and tuned objectives and the oracle.""",
r"""In the second post-hoc test of the \nameref{sec:prfba} section, each of its 360 amplicons, all of which the vote answers, is rebuilt with the vote's EC set in place of the union's and every other input unchanged, through the same harness and pins, and solved under the two-tier and tuned objectives and the oracle (on these models the released objective equals the two-tier one, since a single EC set gives every function $p_{\text{func}}=1$)."""))
# #0
E.append((r"""Each family of $\hat{G}$ contributes the function strings of its BV-BRC feature in the highest-weight neighbor that carries it, and each function is weighted by the largest $q_p$ among its families; the functions of the exact-tie references' features that carry no family, which the vote cannot see, are kept with their weights from \Cref{eq:frequency}; and the genome passes through that section's reconstruction, gapfilling and readouts.""",
r"""Each family of $\hat{G}$ contributes the function strings of its BV-BRC feature in the highest-weight neighbor that carries it, and each function is weighted by the largest $q_p$ among its families; a function that a tied reference carries only on features without a family, which the vote cannot see there, keeps the arm's own weight, which is \Cref{eq:frequency} unless another tied reference carries the function on a family in a selection of two or more genomes, where it is the neighbor-and-clade estimate (1{,}533 of 6{,}303 such full-length and 11{,}783 of 31{,}625 such V4 entries), and is raised to $q_p$ where a family of $\hat{G}$ also contributes the function at a larger $q_p$; and the genome passes through that section's reconstruction, gapfilling and readouts."""))
# #3
E.append((r"""and the post-hoc vote of relatives, whose EC sets and consensus genomes are built into models in both of those tests (the \nameref{sec:consensusres} section).""",
r"""and the post-hoc vote of relatives, whose EC sets are built into models in the second of those post-hoc tests and whose consensus genomes are built into models in the genome-scale model comparison (the \nameref{sec:consensusres} section)."""))
# #6
E.append((r"""What this work validates is therefore the reference selector (and, post hoc, the vote of the \nameref{sec:consensusres} section), with GEM reconstruction exercised only as downstream readouts of it (the phenotype readout and the genome-scale model comparison); the objective of \Cref{eq:objective} is evaluated only by the post-hoc in-silico tests of the \nameref{sec:prfba} section and, as an exploratory readout, in the genome-scale model comparison, and""",
r"""What this work validates is therefore the reference selector (and, post hoc, the vote of the \nameref{sec:consensusres} section), with GEM reconstruction exercised only as downstream readouts of it (the phenotype readout, the genome-scale model comparison and, for the vote, the rebuilt models of the second post-hoc test); the objective of \Cref{eq:objective} is evaluated only by the post-hoc in-silico tests of the \nameref{sec:prfba} section (the second also on the vote's models, reported in the \nameref{sec:consensusres} section) and, as an exploratory readout, in the genome-scale model comparison, and"""))
# #7 (with the tree clarification)
E.append((r"""The full run's rule, with its two endpoints and every setting below, was written on 2026-12-11 before any prediction outside the pilot was computed.""",
r"""The full run's rule, with its two endpoints, the vote's settings and the extensions' grids, was written on 2026-12-11 before any prediction outside the pilot was computed; the objective test's contrasts and pooling and the genome-scale variants' details were written after the benchmark had been scored but before any flux-test model was scored, and the patristic kernel's confirmation outside the pilot after the benchmark results had been read but before any tree outside the pilot was built; the isotonic recalibration of \Cref{eq:frequency}, the pilot's comparison of the patristic kernel with a tuned identity kernel (the rule compared it with the identity kernel at $\tau=0.02$) and the patristic vote's comparisons with PICRUSt2 and the forced vote are not in the rule."""))
# #11
E.append((r"""Each endpoint is also reported on the 32{,}092 cells of the 2{,}113 holdout groups the pilot did not touch, but those cells""",
r"""Each endpoint is also reported on the 32{,}092 cells of the 2{,}113 holdout groups the pilot did not touch, all in folds 1--4 (the pilot's 263 groups hold the other 31{,}779 cells, 28{,}616 of them answered, and all of fold~0, which is a single holdout group), but those cells"""))
E.append((r"""\emph{outside pilot} is population F1 on the 32{,}092 cells of the holdout groups the vote's pilot did not touch.""",
r"""\emph{outside pilot} is population F1 on the 32{,}092 cells of the holdout groups the vote's pilot did not touch (folds 1--4)."""))
# #10
E.append((r"""and trails PICRUSt2 by $-0.006$ $([-0.011, -0.003])$, against $-0.031$ for the forced selector.""",
r"""and trails PICRUSt2 by $-0.006$ $([-0.011, -0.003])$, against $-0.031$ for the forced legacy arm ($-0.033$ for the forced exact-tie rule)."""))
# #9
E.append((r"""only on the 0.2\% and 0.1\% of these bands' cells""", r"""only on the 0.1\% and 0.2\% of these bands' cells"""))
# #12
E.append((r"""and 37\% in the 0.865--0.945 band (58\% and 45\% outside the pilot's groups).""",
r"""and 37\% in the 0.865--0.945 band (58\% and 45\% outside the pilot's groups, where the band at 0.945 and above contributes $-2\%$, its forced difference being $+0.0005$, $[-0.0020, +0.0038]$)."""))
# #8
E.append((r"""and a model built from it holds about 30\% fewer gene families than the organism's own.""",
r"""and its predicted family set is about 30\% smaller than the truth genome's (median per-cell ratio 0.70)."""))
# #31 (paper)
E.append((r"""In the mid-identity band the 0.5 threshold therefore admits families that are more often absent than present.""",
r"""In the mid-identity band the 0.5 threshold therefore admits families at $q_p$ 0.5--0.7 that are more often absent than present."""))
# extensions: patristic scope
E.append((r"""and the patristic kernel was tried only on the pilot's cells.""",
r"""and the patristic kernel, whose width was chosen on the pilot's cells, was then confirmed outside them under a later clarification of the rule."""))
# tree results (replaces the 'was not run' sentence)
E.append((r"""Replacing identity by patristic distance on a local FastTree tree of each query and its neighbors, tried only on the pilot's 2{,}900 cells and on the pilot's own neighborhoods (EC numbers, one hit per genome, no family floor), with the kernel width chosen by leave-one-fold-out, scores 0.769 against 0.766 for an identity kernel on the same neighborhoods tuned the same way ($+0.0035$ $[0.0005, 0.008]$); confirming it outside the pilot's groups would need a local tree for each of their about 27{,}000 answered queries and was not run.
Every extension is distinguishable from zero and every F1 gain is below a third of the smallest effect of interest; the vote was fixed before they were tested, none is part of the results reported above, and whether to adopt any of them is open.""",
r"""A patristic kernel replaces identity by the path length $d_j$ from the query to neighbor $j$ on a local FastTree tree \cite{Price2010FastTree} of the query and its neighbors, with weights $e^{-(d_j-d_{\min})/\tau_d}$.
It was first tried on the pilot's 2{,}900 cells and on the pilot's own neighborhoods (EC numbers, the first 100 hits that pass the reliability gate, one per genome, no family floor), with each kernel's width chosen by leave-one-fold-out: it scored 0.769 at $\tau_d=0.08$ against 0.766 for the identity kernel at its chosen $\tau=0.015$ ($+0.0035$ $[0.0005, 0.008]$).
A clarification of the rule then fixed both widths at the pilot's choices and built a local tree for each of the 30{,}415 queries outside the pilot's groups (30{,}267 trees; the 148 cells with fewer than three neighbors copy their neighbors' union under both kernels).
There the patristic kernel scores 0.777 against 0.773 for the identity kernel ($+0.0039$ $[0.0027, 0.0052]$ over all 32{,}092 cells, and $+0.0042$ $[0.0030, 0.0055]$ against the identity kernel at $\tau=0.02$), and on each kernel's grid of widths the best is again the pilot's choice.
The gain lies where the vote abstains: below the family floor (3{,}650 cells, all declined) it is $+0.019$ $([0.013, 0.025])$, at 0.865--0.945 $+0.0027$ $([0.0017, 0.0037])$, and at 0.945 and above $+0.0008$ $([-0.0007, +0.0025])$.
Within the vote it adds nothing: with patristic weights in place of $w_j$ in \Cref{eq:vote} ($\tau_d=0.08$, chosen again on the pilot's answered cells), the vote scores 0.789 either way on the 28{,}405 cells outside the pilot's groups that it answers ($-0.0003$ $[-0.0009, +0.0003]$), where the 10\% of cells with a neighbor of the vote missing from the local tree keep the vote's prediction, and it is no better than an identity kernel retuned on the same pilot cells ($-0.0008$ $[-0.0016, +0.0001]$).
Below the floor, compared after these results had been read and on the same 3{,}650 cells, the patristic EC-number vote (F1 0.623) lies between the forced vote (0.597; $+0.027$ $[0.020, 0.033]$) and PICRUSt2 (0.637; $-0.014$ $[-0.021, -0.006]$), but part of its lead over the forced vote is its unit and neighborhood, since the identity kernel on the same neighborhoods already leads the forced vote there by $+0.008$ $([0.005, 0.011])$.
Over all 32{,}092 cells, forced to answer, it scores 0.777 against PICRUSt2's 0.775 ($+0.0022$ $[0.0003, 0.0043]$), well within the smallest effect of interest; as an EC-number vote it yields no gene-associated genome for the objective.
Every extension's primary contrast is distinguishable from zero and every F1 gain over all cells is below a third of the smallest effect of interest, and the patristic kernel's larger gain below the floor does not carry into the vote; the vote was fixed before they were tested, none is part of the results reported above, and whether to adopt any of them is open."""))
# #13/#19 (+#24 paper part)
E.append((r"""fell by 0.043 $([0.017, 0.075])$ over all 360 amplicons""", r"""fell by 0.043 $([0.017, 0.074])$ over all 360 amplicons"""))
E.append((r"""in the multi-genome strata, four times the smallest effect of interest; with each model""",
r"""in the multi-genome strata, four times the objective test's smallest effect of interest of 0.01; with each model"""))
# #16
E.append((r"""and are gapfilled with 7.0 $([5.0, 8.8])$ more reactions.""",
r"""and are gapfilled with 7.0 $([5.0, 8.8])$ more reactions, whereas at population weights, where single-genome selections carry 0.868 of the weight, they hold about as many gene-backed reactions ($-14$ $[-44, +31]$), at a static precision 0.028 $([0.011, 0.040])$ higher, and are gapfilled with 4.5 $([0.03, 11.5])$ fewer."""))
# #14/#15/#18
E.append((r"""Pricing adds less on top of the vote's content: in the multi-genome strata the tuned objective lowered truth-absent flux by 0.011 $([0.007, 0.014])$ on the vote's models against 0.023 $([0.019, 0.027])$ on the union's, and at population weights the vote's models at flat pricing (0.099) were below the union's under oracle pricing (0.123).""",
r"""In the multi-genome strata pricing adds less on top of the vote's content: the tuned objective lowered truth-absent flux by 0.011 $([0.007, 0.014])$ on the vote's models against 0.023 $([0.019, 0.027])$ on the union's, a difference of 0.012 $([0.007, 0.018])$, and the vote's models at two-tier pricing (0.088) were below the union's under oracle pricing (0.105; $-0.017$ $[-0.031, -0.005]$); at population weights neither difference is distinguishable from zero (0.003 $[-0.004, +0.009]$, and 0.099 against 0.123, $-0.025$ $[-0.061, +0.003]$)."""))
# #23
E.append((r"""does not show the vote's content gain in the models' behaviour.""", r"""does not show the vote's content gain in the models' primary behavioral readouts."""))
# #20
E.append((r"""$q = 0.051$) and on internal flux ($-0.024$ $[-0.056, +0.010]$), and the V4 ones""",
r"""$q = 0.051$) and differ by $-0.024$ $([-0.056, +0.010])$ on internal flux, and the V4 ones"""))
# #17/#22
E.append((r"""the reaction-level vote's gene-less additions (a median of 6 per organism) raised Biolog Jaccard by 0.014 $([0.003, 0.026]$, $p = 0.052$, 73\% of organisms unchanged)""",
r"""the reaction-level vote's additions on pseudo-genes (a median of 6 per organism) raised Biolog Jaccard by 0.014 $([0.003, 0.026]$, $p = 0.052$; unchanged for 73\% of the 147 organisms with Biolog data)"""))
# #21
E.append((r"""with empty scores the gapfill reproduced the consensus model's solution on 16 of 16 scoreable control organisms,""",
r"""with empty scores the gapfill reproduced the consensus model's gapfill solution, Biolog calls and final reaction set on all 20 control organisms (16 with a scoreable truth model),"""))
apply('/home/freiburger/Documents/prFBA_paper/prFBA.tex', E, dry=('--dry' in sys.argv))
