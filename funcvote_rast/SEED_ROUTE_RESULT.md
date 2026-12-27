# Is the fast SEED route enough for PrGR and prFBA?

Written 2026-12-22, 2:27 PM CST. 40 BV-BRC genomes unless stated. No pass/fail bar is applied.
Each part was recomputed by a second agent; numbers below are the corrected ones.
One part, on what the fast route does not supply, is left out of this copy because it was not independently confirmed.

## In short

| Question | Answer |
|---|---|
| Is the full pipeline worth it over the fast route? | **No, for function strings and models.** The fast route is about 12 to 30 times faster and gives BV-BRC's name for 98.4% of its named genes, against 99.0%. |
| Why did the last 2% stay blank? | **The organism's name was not sent.** One step picks its database by genus, so without a real genus it searches nothing. |
| Do models lose multi-function proteins? | **Yes, in every model built through our shared harness.** The model builder never splits them, which costs about 100 gene-backed reactions per model. |

## 1. Fast route against full pipeline

Fast = genes called with pyrodigal, then proteins sent with the real organism name. Full = contigs sent to the whole SEED pipeline.

| | Fast | Full |
|---|---|---|
| Time for 40 genomes | 467 s (1,076 s in another run) | 13,805 s |
| BV-BRC's named genes that get the same name | 98.4% | 99.0% |
| BV-BRC's named genes that are not called at all | 1.1% | 0.4% |
| Identical strings, on proteins both routes call | 99.9% | |

**Models, fast against full (whole strings):**
- Draft models: 30 gene-backed reactions lost and 25 gained, of 26,065.
- After gapfilling, 17 of 40 models differ somewhere. Growth on glucose changes by more than 1% in 3 of them, at most 10% (31% in one model built from split strings).
- Fragmented genomes lose more: 0.22% of reactions with 100 or more contigs, 0.07% otherwise. That is the usual MAG case.
- None of the models makes ATP from nothing.

**What only the full pipeline returns that PrGR uses:** the 16S gene, and only for genomes meant to become 16S references. A local 16S caller is already in the repository, so this does not need the full pipeline either.

### The blanks

- The similarity step takes the first word of the organism name and opens the database of that genus. Without a match it searches nothing and only logs a warning.
- Sending the real name cut the blanks from 1,456 to 139 of 67,417 named genes. The genus alone works as well as the full name.
- **Most new genomes have no such database:** a genus database exists for 22% of GTDB representatives, 10% of the salterns MAGs, 17% of the GROW MAGs, and no archaeal genus.
- For MAG-type names (for example "Candidatus ..." or a family name), a placeholder leaves about 5% of BV-BRC's named genes blank.
- Sending a related genus instead adds names of doubtful quality: only 9 of 18 checkable metabolic ones were right.

## 2. Multi-function proteins

About 5.6% of a genome's distinct strings name several functions, for example "FMN adenylyltransferase / Riboflavin kinase". ModelSEEDpy's builder looks up the whole string, finds no match and drops both.

| 30 models, mean per genome | Whole strings | Split |
|---|---|---|
| Gene-backed reactions | 771 | **873** |
| Gapfilled reactions | 125 | **96** |
| Biolog media with growth (of 329) | 15.2 | 18.3 |
| Pass every check, ATP included | 30 of 30 | 30 of 30 |

- **It affects past work:** every model built through our shared harness, including the flux comparisons on 200 and 10,000 organisms, and our KBase genomes when the model app reads them (tested offline only). Some model sets of other projects already split.
- **The rankings should hold:** 34 comparisons of gene-backed reactions on 800 organisms keep their direction. No gapfilled model or flux was rebuilt to confirm this.
- **In the vote, the effect is small:** about 10 more reactions per query. About 58% of the functions this adds are truly in the organism.
- **Safest way to split:** keep the whole string and add its parts. Splitting alone loses one reaction in about 3% of genomes.
- **The separator "; " is less certain.** In SEED, " / " and " @ " mean both functions; "; " means probably one of them. It accounts for 17 of the 102 added reactions.

## Limits

- All 40 genomes are already in BV-BRC, which used the same kind of databases. Agreement shows that the route reproduces BV-BRC, not that the names are right.
- Three of the 40 genomes filled many of their blanks from their own old record.
- No genome that is truly outside BV-BRC has gone through the whole path yet.

## Compute

Annotation ran on the public SEED server, at most 3 calls at once. Gene calling, scoring and models ran on FM's CPU; none of these has a GPU version.

Data: `~/prfba_funcvote/fvwf/` (`fast_vs_full/`, `multifunction/`).
