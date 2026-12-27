# L2 tie-break and flux concentration

*Does biology favour concentrating flux on few reactions, or spreading it? December 22, 2026, corrected the same day after an independent check. For the panel-10k flux comparison (prFBA project).*

> **Corrected.** The first version said the tied reactions mostly use the same enzyme, that there was little room between spread and concentrated solutions, and that a list of preferred cofactors would settle the ties. Independent agents re-tested all three with their own code, and all three were wrong. The suggestion to go 75% of the way toward concentration is workable, with one addition.

## Summary

**The question.** pFBA often leaves several flux patterns tied: same growth, same total flux. The minimum-L2 rule picks the tied pattern with the smallest sum of squares, which spreads flux over the tied routes. Is that what cells do, or is it cheaper to run a few enzymes hard?

**Answer: theory favours concentration, but measured cells do both.** Confidence in the theory is moderate. It assumes steady conditions and a cell that maximises its growth rate, and no study tests it on tied routes.

- **The proposed mechanism is largely right.** Loading flux onto fewer enzymes is cheaper, and a fixed cost does exist: cells keep a baseline amount of many proteins whatever their flux. About half of the *E. coli* proteome by mass does not change with growth rate (Hui 2015). The gene itself is not that cost; its DNA costs about 0.3% of what its average amount of protein costs.
- **Three other effects also favour fewer routes** (no study ranks them): one of the parallel routes is often cheaper; running two forces a compromise on shared metabolite levels; and enzymes already present work faster as flux rises.
- **Theory agrees.** In a constant environment, a cell that maximises growth under enzyme limits uses at most as many independent pathways as there are active limits (Wortel 2014; Müller 2014; de Groot 2019). Liebermeister says of sums of squares: "as proxies for actual enzyme cost, such functions are poorly justified".
- **But cells do run parallel routes,** in uneven splits that depend on conditions. Glycolysis takes 64 to 96% of the flux at its branch point across six *E. coli* conditions.

**So minimum L2 is a numerical convention, not a biological claim.** It is still worth having, because it gives each model one repeatable answer.

## What it does to our scores

Measured on models rebuilt with the repaired gapfiller (the 150-organism trial of the ATP-loop report, 685 models).

| Same model solved again with its reactions shuffled (60 models, worse of two re-solves) | pFBA | Minimum L2 |
|---|---|---|
| Mean agreement with the first solution | 0.90 | 0.99997 |
| Lowest | 0.59 | 0.9993 |

| Flux agreement with the true genome's model, 150 organisms | pFBA | Minimum L2 | Difference (95% CI) |
|---|---|---|---|
| Full-length 16S, source kept | 0.833 | 0.866 | +0.032 (+0.023 to +0.042) |
| Full-length 16S, source removed | 0.635 | 0.656 | +0.021 (+0.013 to +0.029) |
| V4 16S, source removed | 0.568 | 0.590 | +0.022 (+0.015 to +0.030) |
| Full-length 16S, family masked | 0.489 | 0.504 | +0.016 (+0.009 to +0.023) |

- The order of the four arms does not change.
- Most of the rise (60 to 84%) comes from giving each model one repeatable answer, so two similar models no longer disagree by accident. The rest comes from spreading the flux.
- The spread across organisms stays the same (SD 0.20 to 0.25), so the error bars mostly reflect real differences between organisms.

## What the ties are

In the median model, 26 of about 420 active reactions are tied. The most even and the most concentrated ties differ by about 5% of total flux, and by more than 11% in a quarter of the models.

| What the tie decides | Share of the tied range |
|---|---|
| Which of several unrelated enzymes turns NADH into NADPH | 46% |
| The same step with a different quinone | 19% |
| Which terminal oxidase ends the respiratory chain | 16% |
| The same step with ATP or another nucleotide | 2% |
| Everything else, mostly small alternative routes | 17% |

*Range = highest minus lowest flux over all the ties, 679 models.*

**The largest group is a choice between different enzymes.** In two thirds of the models, one enzyme runs forward with one cofactor and backward with the other, for example glycerol-3-phosphate dehydrogenase. The net effect is only to turn NADH into NADPH. A median of five different enzymes could do that job, and only 4% of them share a gene with another. Minimum L2 runs about four of them at once; the most concentrated solution runs one.

**So the question for these ties is:** is it more plausible that one enzyme carries this flux, or several? About two thirds of the tied range changes no net chemistry, only which enzyme or carrier is used. The rest changes real steps.

## Can we go 75% of the way toward concentration?

*The suggestion, read as a sum of squares 75% of the way from the lowest to the highest. That is not the same as the 75th percentile of all tied solutions, which lies only about 28% of the way up.*

**Yes, if we also say which enzyme should lead.** A sum of squares alone does not name one answer. Two equal routes carrying 10 units give 87.5 (75% of the way from 50 to 100) as either 9.3 + 0.7 or 0.7 + 9.3. In 99% of the models, at least two different ties share the 75% value.

**The rule that works:** give each enzyme a preference score. Among the ties, take the one that follows the scores best while its sum of squares stays at or below the 75% point. This gave one repeatable answer for 60 of 60 test models, at about 2.5 seconds each. It has only been tested with arbitrary scores.

**What could supply the score:**

| Preference | Result |
|---|---|
| Does the reaction have a gene? | Not enough. 97% of tied reactions have one, so 98% of the tied range stays open. |
| Preferred cofactor (NADPH for biosynthesis, ATP before dATP) | Not enough. It leaves 81% open, because each competing enzyme uses both cofactors equally. |
| Enzyme cost (protein mass, ideally divided by catalytic rate) | Fits best, because it ranks the enzymes themselves. Not tested yet. |
| How confident PrGR is in each function | Could settle most ties for predicted genomes, but a true genome gives every function the same confidence. Not tested. |

**How much it would matter.** The most concentrated tie has a sum of squares 1% above the lowest in the median model, 4% on average and up to 35%. That understates the choice, because most of the sum comes from fluxes that cannot move: the two ends agree with each other at 0.92 on average and 0.70 at worst. Going 75% of the way with arbitrary scores lowered agreement with the true models by 0.004 to 0.007 against minimum L2, and kept the order of the arms.

## Recommendation

1. **Report minimum L2 beside pFBA** in the rebuilt panel, as a convention that gives each model one answer. Keep pFBA as the main readout, as planned. Both can be recomputed from the saved models, so a better rule can replace L2 later without rebuilding.
2. **Do not read L2's splits as predictions.** In theory it also has a side effect in the wrong direction: when two tied routes differ in length, the longer one does more of the job.
3. **If we want a tie-break with biology in it, test the 75% rule with enzyme cost.** A first version could use protein mass alone, from the typical protein length of each function, which needs no catalytic rates. Predicted catalytic rates are unreliable for enzymes unlike those already measured.

No study was found that compares tie-break rules inside the pFBA optimum against measured fluxes.

*Scripts: `gem_flux_validation/data/l2_ties/` (`ties.py`, `ties2.py`). The records of the independent check are not in the repository.*

---

# Supporting notes

*Compiled by a research agent from the papers themselves. Each source is marked **[full]** (full text read or searched), **[abs]** (abstract only), **[chapter]** or **[preprint]**. The Liebermeister quote was checked against the paper separately; the others were not re-checked.*

## 2. Is enzyme cost linear, convex or concave? Is there a fixed cost?

### Linear in expression (measured)

- **Kafri, Metzl-Raz, Jona, Barkai 2016**, Cell Rep 14:22-31, doi:10.1016/j.celrep.2015.12.015 [full]. *S. cerevisiae*, unneeded mCherry, 1 to ~18-20 gene copies. "In all conditions tested, growth rate decreased linearly with increasing mCherry expression"; each extra copy costs about 1% of growth rate in rich medium. Transcription dominates the cost in low phosphate, translation in low nitrogen, both in standard medium.
- **Scott, Gunderson, Mateescu, Zhang, Hwa 2010**, Science 330:1099-1102, doi:10.1126/science.1192588 [abs]. *E. coli*; the theory accounts for "the effect of gratuitous protein expression on cell growth". O'Brien 2016 (below) cites it for "a predictable linear reduction in growth rates".
- **Dekel & Alon 2005**, Nature 436:588-592, doi:10.1038/nature03842 [abs]. *E. coli* lac operon; measured cost and benefit and showed evolution to the predicted optimum "in a few hundred generations". I could not open the full text, so **the shape of their cost function (often described as rising faster than linearly) is unverified here**.
- **Shachrai, Zaslaver, Alon, Dekel 2010**, Mol Cell 38:758-767, doi:10.1016/j.molcel.2010.04.015 [abs]. *E. coli*: the cost is large after an upshift, then "much reduced despite vigorous unneeded protein production"; "protein cost is a transient phenomenon". So the cost per protein is not a constant.
- **Stoebel, Dean, Dykhuizen 2008**, Genetics 178:1653-1660, doi:10.1534/genetics.107.085399 [abs]. The cost lies in "the process of making the lac gene products", not in the products.
- **Eames & Kortemme 2012**, Science 336:911-915, doi:10.1126/science.1219083 [abs]. Disagrees: in 27 redesigned operons "protein production is not the primary origin of fitness costs"; LacY permease *activity* is. Transporters can therefore carry a cost of their own.

### Size of the fixed part

- **Lynch & Marinov 2015**, PNAS 112:15690-15695, doi:10.1073/pnas.1514974112 [abs]. Gene costs at DNA, RNA and protein level fall with cell volume and are "usually sufficiently large to be perceived by natural selection in bacterial populations".
- **Lynch, book chapter "Cellular costs"** (cellularevolution.asu.edu, Ch17_CellularCosts.pdf) [chapter]. *E. coli* averages: chromosome-level cost ~10^5 ATP, transcription "only a few fold greater than 10^5", protein ~3 x 10^7 ATP. "The vast majority of the energetic cost of a protein-coding gene in bacteria is associated with translation." (My ratio: DNA is ~0.3% of the protein cost.) The DNA cost is paid whether or not the reaction runs, so it cannot decide between routes the genome already encodes.
- **Hausser, Mayo, Keren, Alon 2019**, Nat Commun 10:68, doi:10.1038/s41467-018-07391-8 [full]. "The cost of transcription is typically smaller than the cost of translation"; extra mRNA is bought for precision (less noise).

### An effective fixed cost does exist: enzyme does not fall in step with flux

- **Hui et al. 2015**, Mol Syst Biol 11:784, doi:10.15252/msb.20145697 [full]. *E. coli* proteome sectors are linear in growth rate **with non-zero offsets**; growth-dependent parts are "about half of the proteome by mass". The authors suggest "the biophysical difficulty to tightly repress gene expression" and faster adaptation as reasons. An offset plus a slope means cost per unit flux falls as flux rises.
- **Valgepea, Adamberg, Seiman, Vilu 2013**, Mol Biosyst 9:2344-2358, doi:10.1039/c3mb70119k [abs]. *E. coli*, growth rate 0.11-0.49 per h: five-times faster growth came "through 3.7-fold increase of apparent catalytic rates of enzymes". Most extra flux came from faster enzymes, not more enzyme.
- **Hackett et al. 2016**, Science 354:aaf2786, doi:10.1126/science.aaf2786 [abs]. 25 yeast steady states: metabolite levels had "more than double the physiological impact of enzymes" on flux.
- **Adadi et al. 2012** (MOMENT) [full; reference in section 4]. High-flux *E. coli* enzymes have higher kcat (Pearson r = 0.45 and 0.46, log scale, at low and high growth rate).

Caution: these are changes across growth rates, not tests of one route against two at fixed growth.

### Flux to enzyme demand (theory)

- **Noor et al. 2016**, PLoS Comput Biol 12:e1005167, doi:10.1371/journal.pcbi.1005167 [full]. With identical, saturated enzymes "the cost will be proportional to the sum of fluxes" (this is pFBA's assumption); with known values the weight is enzyme burden/kcat. "Catalytic constants span many orders of magnitude... suggesting that EMC0 is an oversimplification." Tested on *E. coli* central metabolism: typical fold errors 4.1 (metabolites) and 2.6 (enzymes).
- **Flamholz et al. 2013**, PNAS 110:10039-10044, doi:10.1073/pnas.1215283110 [abs]. The ED pathway is "expected to require several-fold less enzymatic protein" than EMP for the same glucose flux, at half the ATP. Calculated, supported by which genomes carry which pathway.
- **Beg et al. 2007**, PNAS 104:12663-12668, doi:10.1073/pnas.0609845104 [abs]. A cytoplasmic crowding limit predicts *E. coli* growth rates and the order and mode of substrate use, in "good agreement" with later experiments.

## 3. Theory: optimal states use few pathways

- **Wortel et al. 2014**, FEBS J 281:1547-1555, doi:10.1111/febs.12722 [abs]. "Optimal states are elementary flux modes, which are minimal metabolic networks operating at a thermodynamically-feasible steady state with one independent flux."
- **Müller, Regensburger, Steuer 2014**, J Theor Biol 347:182-190, doi:10.1016/j.jtbi.2013.11.015 [abs]. "A rigorous proof" of the same for general kinetics under an enzyme limit.
- **de Groot et al. 2019**, PLoS Comput Biol 15:e1006858, doi:10.1371/journal.pcbi.1006858 [full]. "The maximal number of flux-carrying EFMs is determined only by the number of imposed constraints on enzyme expression, not by the size, kinetics or topology of the network." Support: uptake rates in carbon-limited chemostats are proportional to growth rate up to the overflow point. The authors say this is an indication only: "A possibility that we cannot exclude... is that many EFMs are used". They limit the claim to static conditions and to cells maximising a rate.
- **de Groot et al. 2020**, PLoS Comput Biol 16:e1007559, doi:10.1371/journal.pcbi.1007559 [abs]. "Only one EGM will be active when growth rate is maximised", plus one more per extra limit.
- **Dourado & Lercher 2020**, Nat Commun 11:1226, doi:10.1038/s41467-020-14751-w [full] and **Dourado et al. 2023**, PLoS Comput Biol 19:e1011156, doi:10.1371/journal.pcbi.1011156 [abs]. Same conclusion with full growth models: "at optimality, only a minimal subset of reactions can have nonzero flux".
- **Liebermeister 2018, revised 2022**, "Flux cost functions and optimal metabolic states", arXiv:1801.05742 [preprint, full]. **The most directly relevant source.** Enzymatic flux costs are concave; adding two flux profiles creates "an extra compromise cost" because both must share one metabolite profile. On our exact question:
  > "The resulting flux distributions will be sparse, located on F-polytope boundaries rather than in its interior. This excludes heuristic flux cost functions like the sum of squared fluxes, which are convex with an optimum inside a B-polytope. Of course, such functions may be used for other reasons (e.g. for obtaining a simple unique solution based on a principle of minimal information) as in geometric FBA, stating that alternative pathways fluxes should be used simultaneously unless data are telling us otherwise. But as proxies for actual enzyme cost, such functions are poorly justified."

  It also names the exceptions: truly identical isoenzymes cost the same however flux is split; and if enzyme cost itself rises faster than linearly, or if enzyme levels are fixed on the time scale of interest, the optimum can be a mixture.

### When theory predicts mixtures

- **de Groot et al. 2020**, Cell Mol Life Sci 77:441-453, doi:10.1007/s00018-019-03380-2 [abs]. All compared models "predict overflow metabolism when two, model-specific, growth-limiting constraints are hit".
- **Molenaar et al. 2009**, Mol Syst Biol 5:323, doi:10.1038/msb.2009.82 [abs]. The shift comes from "a tradeoff between investments in enzyme synthesis and metabolic yields".
- **Basan et al. 2015**, Nature 528:99-104, doi:10.1038/nature15765 [full]. *E. coli* excretes acetate in a threshold-linear way above ~0.76 per h while still respiring; fermentation is "at least 50% more efficient" per unit proteome. Measured mixed use, in a ratio set by growth rate, not 50:50.
- **Zhuang, Vemuri, Mahadevan 2011**, Mol Syst Biol 7:500, doi:10.1038/msb.2011.34 [abs] and **Szenk, Dill, de Graff 2017**, Cell Syst 5:95-104, doi:10.1016/j.cels.2017.06.005 [abs]. Membrane area as the second limit.
- **Wang, Xia, Yang, Tang 2019**, Nat Commun 10:1279, doi:10.1038/s41467-019-09261-3 [abs]. Whether two carbon sources are used together or in turn follows from where they enter the network; predicted shares were "quantitatively verified by experiments".

## 4. Tests of flux objectives against measured (13C) fluxes

### Schuetz, Kuepfer, Sauer 2007, Mol Syst Biol 3:119, doi:10.1038/msb4100162 [full, Table III, Supplementary Table III]

This paper tested the objective in question. Details:

- *E. coli*, 98 reactions, 11 objectives, 6 conditions, 10 split ratios compared.
- **"ATP yield per flux unit" = max v_ATP / sum(v_i^2)**. The denominator is the sum of *squared* fluxes over all reactions. The text calls it "the overall intracellular flux", with the rationale "maximize ATP yield while minimizing enzyme usage".
- **min sum(v_i^2)** was also tested by itself ("analogous to minimization of the Euclidean norm"). So was **min reaction steps** (number of active reactions). No linear sum of fluxes was tested, so the paper says nothing about L2 against L1.
- Best: ATP/sum(v^2) for **unlimited growth on glucose in aerobic and nitrate-respiring batch culture**. In glucose- and ammonium-limited **chemostats**, plain max ATP or max biomass yield won, and ATP/sum(v^2) "was basically useless without further constraints". In anaerobic batch without nitrate all objectives did about equally well.
- The authors explain its success by *few* enzymes: "small networks with yet high, albeit suboptimal catabolic ATP formation are identified".

Distance to measured fluxes from Supplementary Table III, no extra constraints (**lower is better**):

| Condition | min sum v^2 | min reaction steps | max ATP / sum v^2 | max biomass (range over alternate optima) |
|---|---|---|---|---|
| Batch, aerobic | 0.015 | 0.107 | **0.003** | 0.030-0.041 |
| Batch, nitrate | 0.115 | 0.297 | **0.039** | 0.221-0.236 |
| Batch, anaerobic | 0.012 | 0.067 | 0.008 | **0.004** |
| Chemostat, C-limited, D = 0.1 | 0.146 | 0.048 | 0.170 | **0.016-0.018** |
| Chemostat, C-limited, D = 0.4 | 0.071 | 0.208 | 0.092 | **0.009-0.033** |
| Chemostat, N-limited, D = 0.4 | 0.098 | 0.040 | 0.313 | **0.001-0.005** |

Squares beat fewest-steps in 4 of 6 conditions. With all extra constraints switched on, the count is 2 for squares, 3 for fewest steps, 1 tie. Neither wins.

What min sum(v^2) got wrong (my reading of the same table):

- ED share of 6-phosphogluconate, aerobic batch: predicted 0.96, **measured 0.13 +/- 0.06**.
- Methylglyoxal pathway: **measured zero in all six conditions**; min sum(v^2) sends flux through it in four of six (split ratios 1.00, 0.63, 0.44, 0.76). Spreading switched on a route the cells were not using. (Fewest-steps also did so in two.)
- What it got right: flux divided between glycolysis and the PPP (Pgi share 0.57, measured 0.70); fewest-steps gave 0.00.

Limits: here the squared term is the *main* objective with free glucose uptake. It is not a tie-break after growth and total flux are fixed.

### Other tests that include a squared-flux rule

- **Kim, Lane, Kelley, Lun 2016** (E-Flux2), PLoS One 11:e0157101, doi:10.1371/journal.pone.0157101 [full]. **Closest published relative of our rule**: maximise growth, then minimise sum(v^2). 20 datasets (11 *E. coli*, 9 *S. cerevisiae*), correlation with 13C fluxes: FBA 0.795 +/- 0.232 (possible range 0.497-0.852), **pFBA (L1) 0.834 +/- 0.180, FBA + min L2 0.811 +/- 0.174**. No significance test for that pair; the spread is far larger than the gap. Their reasons are uniqueness and reproducibility, plus Bonarius's idea that a cell should "channel metabolites as efficiently as possible". They note pFBA "does not... necessarily produce a unique solution".
- **Rivas-Astroza & Conejeros 2020**, PLoS One 15:e0243067, doi:10.1371/journal.pone.0243067 [full]. Compares MinFlux (= **min sum v^2**), geometric FBA (L1, then centre) and maximum entropy (as even as possible), on 25 *E. coli* and 8 *S. cerevisiae* conditions with growth and glucose uptake fixed at measured values. The two minimal-flux rules have lower error than maximum entropy at low overflow; maximum entropy does better at high overflow, "although not statistically significant". Squares and geometric FBA both predict **zero** flux through *E. coli*'s glyoxylate shunt, which is measured to be active; maximum entropy and sampling do not. "Geometric predicts flux configurations where more reactions have zero flux."
- **Adadi et al. 2012** (MOMENT), PLoS Comput Biol 8:e1002575, doi:10.1371/journal.pcbi.1002575 [full]. 28 measured *E. coli* fluxes: **kcat- and mass-weighted enzyme limit r = 0.76; ATP/sum(v^2) 0.68; crowding FBA 0.64; FBA 0.51**. Shuffled kcat values "led to worse predictions".
- **Bonarius et al. 1996**, Biotechnol Bioeng 50:299-318, doi:10.1002/(SICI)1097-0290(19960505)50:3<299::AID-BIT9>3.0.CO;2-B [abs]. Origin of the minimum-Euclidean-norm rule in this field; mouse hybridoma cells. Concluded that ">90%" of glucose goes through the PPP. **Bonarius et al. 2001**, Biotechnol Bioeng 74:528-538, doi:10.1002/bit.1145 [abs], then measured hybridoma cells with 13C: "approximately **20%**". Different cultures and an added cofactor balance, so this is suggestive, not a clean test. **Bonarius et al. 1998**, Biotechnol Bioeng 58:258-262 [abs]: "maximize ATP" and "maximize NADH" came closest to the tracer fluxes.

### Tests of linear (absolute) flux minimisation

- **Schuetz, Zamboni, Zampieri, Heinemann, Sauer 2012**, Science 336:601-604, doi:10.1126/science.1216882 [full main text; supplement not seen]. 54 objectives, 44 *E. coli* flux maps, then eight more bacteria. Three objectives together place all maps near the Pareto surface: max ATP yield, max biomass yield, and "**minimum sum of absolute fluxes**". This is L1, not squares. Cells also sit slightly *below* the optimum, which the authors explain as "minimal adjustment between conditions".
- **Holzhütter 2004**, Eur J Biochem 271:2905-2922, doi:10.1111/j.1432-1033.2004.04213.x [abs]. Linear, with equilibrium constants weighting the backward direction; erythrocytes and *Methylobacterium extorquens*. Significant correlations, but "**larger deviations occur for segments of the network composed of redundant branches where the flux-minimization method always attributes the total flux to the thermodynamically most favourable branch**". A direct warning against full concentration.
- **Lewis et al. 2010** (pFBA), Mol Syst Biol 6:390, doi:10.1038/msb.2010.47 [full]. Total flux is "a proxy for minimizing the total necessary enzyme mass". Evolved *E. coli* raise genes in the pFBA optimum and lower genes outside it. This tests expression, not fluxes.
- **Machado & Herrgård 2014**, PLoS Comput Biol 10:e1003580, doi:10.1371/journal.pcbi.1003580 [full]. pFBA matched or beat most transcript-based methods on three 13C datasets. No squared-flux method was tested.
- **Harcombe et al. 2013**, PLoS Comput Biol 9:e1003091, doi:10.1371/journal.pcbi.1003091 [full]. After 50,000 generations on glucose, *E. coli* fluxes moved slightly *away* from the predicted optimum. Optimality arguments have limits.

## 5. What fluxes look like in cells

### Uneven overall

- **Almaas et al. 2004**, Nature 427:839-843, doi:10.1038/nature02289; read as arXiv:q-bio/0403001 [full]. **Correction to the lead: the genome-wide distribution is an FBA calculation, not a measurement.** Fluxes follow a power law (exponent 1.5). A small measured set from *E. coli* central metabolism also fits a power law (exponent 1). Randomly sampled non-optimal states show it too, so it reflects network structure and is **not evidence that cells choose to concentrate**. Rivas-Astroza 2020 found that even maximum-entropy fluxes follow a power law.

### Parallel routes do run together (measured)

- *E. coli*, aerobic glucose batch: 70% of G6P through Pgi, the rest through the PPP; 13% of 6-phosphogluconate through ED (Schuetz 2007, Table II).
- **Fischer & Sauer 2003**, J Biol Chem 278:46446-46451, doi:10.1074/jbc.M307968200 [abs]. "Parallel operation of the PEP-glyoxylate cycle and the tricarboxylic acid cycle" in slow, glucose-limited *E. coli*.
- **De Martino et al. 2018**, Nat Commun 9:2988, doi:10.1038/s41467-018-05417-9 [full]. *E. coli* central carbon fluxes fit a maximum-entropy spread around ~80% of maximal growth "significantly" better than the FBA optimum, including the glyoxylate shunt. The spread is across states of a population, *below* the optimum.
- **Law, Nurwono, Park 2024**, Nat Chem Biol 20:314-322, doi:10.1038/s41589-023-01395-2 [full]. *E. coli* EMP and ED together. In steady conditions, removing ED had "a negligible effect on cell growth"; the benefit appears in the first minutes of a nutrient upshift (ED/EMP ratio rises to 20% on nitrogen, 130% on carbon upshift). **Parallel routes pay in changing environments, not in the steady state FBA describes.**

### Concentration is also common (measured)

- **Fuhrer, Fischer, Sauer 2005**, J Bacteriol 187:1581-1590, doi:10.1128/JB.187.5.1581-1590.2005 [abs]. Seven species: ED was "the almost exclusive catabolic route" and the PPP had "exclusively biosynthetic functions". *E. coli* and *B. subtilis* are "not representative".
- **Nikel et al. 2015**, J Biol Chem 290:25920-25932, doi:10.1074/jbc.M115.687749 [abs]. *P. putida*: almost all glucose via ED, but ~10% of triose phosphates recycled.
- **Ihmels, Levy, Barkai 2004**, Nat Biotechnol 22:86-92, doi:10.1038/nbt918 [abs]. Yeast expression data: "transcription regulation biases metabolic flow toward linearity by coexpressing only distinct branches at metabolic branchpoints"; isozymes are "often separately coregulated with distinct processes". Expression, not flux.
- **Shlomi, Berkman, Ruppin 2005** (ROOM), PNAS 102:7695-7700, doi:10.1073/pnas.0406346102 [abs]. Counting changed fluxes predicts knockout steady states that "maintain flux linearity, in agreement with experimental flux measurements"; the L2-based MOMA is better for the first transient state.

### Spare capacity and redundancy

- **O'Brien, Utrilla, Palsson 2016**, PLoS Comput Biol 12:e1004998, doi:10.1371/journal.pcbi.1004998 [full]. *E. coli*, 16 conditions: "nearly half of the proteome mass is unused in certain environments"; the cost of this explains ">95% of the variance in growth rates". Hedging is the authors' interpretation. The estimate depends on their model.
- **Utrilla et al. 2016**, Cell Syst 2:260-271, doi:10.1016/j.cels.2016.04.003 [abs]. RNA polymerase mutations speed steady growth but "reduce tolerance to stress and environmental fluctuations".
- **Mori et al. 2017**, Nat Commun 8:1225, doi:10.1038/s41467-017-01242-8 [abs]; **Sander et al. 2019**, Cell Syst 8:66-75, doi:10.1016/j.cels.2018.12.005 [abs]; **Christodoulou et al. 2018**, Cell Syst 6:569-578, doi:10.1016/j.cels.2018.04.009 [abs]. Reserves in ribosomes, amino-acid enzymes and the PPP. Note: this is spare *enzyme*, held back by regulation, not spread *flux*.
- **Papp, Pál, Hurst 2004**, Nature 429:661-664, doi:10.1038/nature02636 [abs]. Yeast duplicates are "better explained by selection for high enzymatic flux" than by backup. Isozymes add capacity to one busy step, which models with one reaction per step do not see.
- **Price et al. 2013**, Mol Syst Biol 9:660, doi:10.1038/msb.2013.16 [abs]. "Little correlation between when genes are important for optimal growth or fitness and when those genes are upregulated." A reason to doubt any optimality tie-break.
- **Davidi et al. 2016**, PNAS 113:3401-3406, doi:10.1073/pnas.1514240113 [abs]. In-cell and test-tube kcat agree with r^2 = 0.62 and a 3.5-fold typical difference.

## 6. Existing ways to break ties, and their justification

| Method | Rule | Stated reason | Biological? |
|---|---|---|---|
| Bonarius 1996 | min sum v^2 | one more constraint; "channel metabolites as efficiently as possible" (as quoted by Kim 2016) | Loose argument |
| E-Flux2, Kim 2016 | max growth, then min sum v^2 | Unique, reproducible | Mostly numerical |
| COBREXA.jl docs | min sum v^2 as default pFBA | "unique (and possibly more realistic) solution" | None given |
| COBRA Toolbox forum, 30 Oct 2018 | L2 recommended for uniqueness | "tends to distribute fluxes as much as possible" | None; states the side effect |
| Geometric FBA, Smallbone & Simeonidis 2009, J Theor Biol 258:311-315, doi:10.1016/j.jtbi.2009.01.027 [abs] | centre of the optimal space | "representative of the space as a whole", "reproducible format" | None |
| MOMA, Segrè, Vitkup, Church 2002, PNAS 99:15112-15117, doi:10.1073/pnas.232349399 [abs] | min L2 distance to wild type | knockouts are not yet adapted | Yes, but about *change*, not size |
| pFBA, Lewis 2010 | min sum of absolute v | proxy for enzyme mass | Yes; not unique |
| MOMENT, sMOMENT, GECKO | enzyme mass / kcat weights | proteome limit | Yes |
| Fewest reactions, Burgard et al. 2001, Biotechnol Prog 17:791-797, doi:10.1021/bp0100880 [abs] | min count | minimal networks | Design question |
| MICOM, Diener et al. 2020, mSystems 5:e00606-19, doi:10.1128/mSystems.00606-19 [full] | L2 on *growth rates* of taxa | identical strains should grow equally; matched replication rates | Partly, but for growth rates, not reactions |
| manylp, Cumbo 2026, arXiv:2610.14566 [preprint, full] | pFBA, then a fixed pseudo-random direction | Reproducibility only | None claimed |

Points that matter for us:

- **sMOMENT**: Bekiaris & Klamt 2020, BMC Bioinformatics 21:19, doi:10.1186/s12859-019-3329-9 [full]. For isozymes it "always assumes that the enzyme with the minimal cost is used". Enzyme-cost models concentrate.
- **GECKO**: Sánchez et al. 2017, Mol Syst Biol 13:935, doi:10.15252/msb.20167411 [full]. Already uses the pattern we would need: fix growth, fix uptake, then minimise enzyme use, "similarly to the parsimonious FBA procedure".
- **Ties can matter.** Cumbo 2026: a 12-species gut community under 49 rules for picking among tied optima; acetate varied 4.2-fold and butyrate 3.0-fold.
- **Ties are local.** Kelk et al. 2012, Sci Rep 2:580, doi:10.1038/srep00580 [full]. *E. coli* iJR904 on glucose: 17,280 optimal corners, but only 59 of 1,066 reactions differ between them, in five small subnetworks. (FBA optima; pFBA leaves fewer.)
- **PSEUDO**: Wintermute, Lieberman, Silver 2013, BMC Syst Biol 7:98, doi:10.1186/1752-0509-7-98 [abs]. Treats all near-optimal states as "equally plausible", and improves knockout predictions.

## 7. What minimum L2 does inside the pFBA optimum (my derivation, checked numerically)

- All tied solutions have the same growth and the same total flux, so pFBA's own enzyme proxy is indifferent between them. The sum of squares adds no information about enzyme cost.
- For separate tied routes with equal total flux and even flux along each route, minimum L2 gives route *i* the share **n_i / sum(n)**, where n is its number of reactions. Equal-length routes split evenly. **If routes differ in length, the one with more reactions gets more flux** (2 against 4 reactions: 33% and 67%). That is the opposite of any rule that charges for each extra enzyme.
- The alternative raised in the question, the *largest* sum of squares, would sit at a corner. It is not a convex problem and need not be unique, so it cannot replace L2 directly.
- In favour of L2: if exactly one of k equal routes is really used and we do not know which, the even split has **half the expected squared error** of picking a route at random (k = 2: 0.5 against 1.0). It is never exactly right, but never badly wrong. This is a statistical reason, not a biological one.
- Numbers from L2 for tied reactions should not be read as predicted splits, and the number of active reactions will be inflated.

## 8. A better-grounded tie-break

1. **First choice: least enzyme mass.** Fix growth and total flux, then minimise sum(MW_i / kcat_i x |v_i|). It is a linear program. Different weights normally leave one solution; keep minimum L2 as the last step for exact ties.
   - Needs: protein mass per reaction, including subunit counts (from sequences and gene-reaction rules), and kcat (BRENDA, SABIO-RK, or predicted).
   - Warning on predicted kcat: Kroll & Lercher 2024, Biol Methods Protoc 9:bpae061, doi:10.1093/biomethods/bpae061 [abs]: for enzymes with <60% sequence identity to training data, DLKcat is "worse than simply assuming a constant average kcat". GECKO 3.0 (Chen et al. 2024, Nat Protoc 19:629-667, doi:10.1038/s41596-023-00931-7 [abs]) uses such predictions.
   - Class averages carry some signal: central-metabolism enzymes are on average ~30-fold faster than secondary ones (Bar-Even et al. 2011, Biochemistry 50:4402-4410, doi:10.1021/bi2002289 [abs]).
2. **With no kcat values:** use protein mass alone (constant kcat), or penalise steps close to equilibrium. Noor et al. 2014, PLoS Comput Biol 10:e1003483, doi:10.1371/journal.pcbi.1003483 [abs]: "the enzyme level required to achieve a given flux increases dramatically near equilibrium". The ModelSEED biochemistry database includes computed thermodynamic properties (Seaver et al. 2021, Nucleic Acids Res 49:D575-D588, doi:10.1093/nar/gkaa746 [abs]). Holzhütter 2004 is the precedent.
3. **Suggestion of mine, not from the literature:** where the model comes from a probabilistic genome, prefer the tied route with the stronger gene evidence. That uses data we already have and answers a question ties really raise: which route does this organism carry?
4. **Whichever rule is used,** report the flux range across the pFBA optimum for any reaction a conclusion depends on.

## 9. Strongest arguments against these conclusions

- **Against "concentration":** the optimality theory assumes a static environment and maximal growth. Cells carry large reserves, run parallel routes, sit below the optimum, and regulate genes poorly. Holzhütter's all-on-one-branch predictions fail exactly at redundant branches. In aerobic batch, min sum(v^2) beat fewest-steps seven-fold.
- **Reply:** measured splits are uneven and specific to each condition (87:13, not 50:50). They come mostly from routes that differ in yield or product, which are *not* pFBA ties. The one direct test of removing a parallel route in steady state found no growth effect.
- **Against "L2 is only a convention":** FBA + min L2 correlates with 13C fluxes about as well as pFBA (0.81 against 0.83).
- **Reply:** that shows L2 does little harm in central metabolism, not that spreading is right. Adding kcat data did better than either kind of flux norm (0.76 against 0.68).

## 10. Gaps

- No study found that varies only the tie-break inside the pFBA optimum and scores it on 13C data. The six Schuetz conditions, or the 33 used by Rivas-Astroza, would allow it.
- How many pFBA ties in our models involve reactions with 13C data? If few, no rule can be validated this way.
- 13C data cover central metabolism. Ties elsewhere (lipids, nucleotides, transport) are untested.
- Not verified: Dekel & Alon's cost curve; the supplements of Schuetz 2012 (whether a squared-flux objective was among the 54); the full texts of Wortel 2014, Müller 2014, Bonarius 1996/1998/2001, Ihmels 2004, Holzhütter 2004.
- Isozyme shares measured inside one organism were not reviewed.

## 11. Corrections to the leads

- **Almaas 2004**: computed by FBA, with only a small measured set for comparison.
- **Schuetz 2012**: uses absolute fluxes, not squares.
- **Schuetz 2007**: the squared term is right; best only in aerobic and nitrate batch.
- **Machado & Herrgård 2014** and **Lewis 2010**: neither tests a squared-flux rule; Lewis tests expression, not fluxes.
- **Shachrai 2010**: the cost is transient, which weakens a constant cost per protein.
- **sMOMENT paper**: title is "...with enzyme constraints" (Bekiaris & Klamt 2020).
- **Lynch & Marinov 2015**: the per-gene ATP numbers above are from Lynch's later book chapter, because the PNAS full text was not accessible.
