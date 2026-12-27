# Borrowing a gene's BV-BRC annotation from a relative: results

Written 2026-12-22, 12:41 AM CST. Plan fixed beforehand: `BORROW_PREDECLARE.md` (12-21, 8:42 PM CST; amendment 1 at 8:52 PM).
Nothing here has entered PrGR.

**Decision (Andrew, 2026-12-22, about 12:53 PM CST):** borrowing is only a backup to SEED-server annotation, and only for close matches within the same species. Implementation (in progress on the function-string branch) follows the tested gate, 80% identity and 70% coverage; genus and family relatives are not used, and each borrowed function records its donor, identity and coverage.

## In short

| Question | Answer |
|---|---|
| Is a borrowed gene the **same gene**, at your 99% bar? | **Yes from a relative of the same species** (99.5%). **No** from the same genus (96.0%) or family (98.0%). |
| Is a borrowed genome **equally usable**? | **Not quite.** It keeps nearly all growth behaviour, but loses about 3% of its metabolic reactions, which misses the 99% I proposed for this part. |
| What goes wrong? | **Genes that cannot be borrowed, not genes borrowed wrongly.** 15% of genes are not borrowed; 0.17% get a wrong family. |
| How far does it reach? | **Not far for metagenome genomes.** 38 of the 80 tried had too few usable relatives. |

**Recommendation:** accept borrowing from the same species only, as a fallback. Where a genome's own proteins can be annotated by the SEED server, that is the better route: it needs no relatives, and in the earlier pilot it matched BV-BRC on 99.2% to 99.7% of metabolic genes' reactions. It waits on your bar for sources outside BV-BRC.

## What was done

- 60 genomes that BV-BRC has annotated (30 from metagenomes, 30 isolates) had that annotation hidden. Their genes were called again, matched to relatives' BV-BRC genes, and given the match's PGFam and function string.
- A match had to be each protein's best hit in both directions. The cutoffs were chosen on 30 genomes and read once on the other 30: **identity ≥ 80%, coverage ≥ 70%.**
- All numbers below are from those other 30 genomes (98,935 BV-BRC genes).

## Part 1. Same gene

| Relatives | Same PGFam as BV-BRC (95% CI) | Genes borrowed | Verdict |
|---|---|---|---|
| **Same species** | **99.48%** (99.21 to 99.69) | 82,349 | **Proven, with margin** |
| **All together** (what production would do) | **99.42%** (99.14 to 99.64) | 83,677 | **Proven, with margin** |
| Same genus, other species | 96.00% (95.10 to 96.95) | 46,168 | Not proven |
| Same family, other genera | 98.05% (97.51 to 98.57) | 7,889 | Not proven |

- "All together" is nearly the same as "same species", because the closest match usually comes from the same species.
- **Confirmed on 30 more genomes** (those used for the vote test): 99.33% all together, 99.37% same species, 96.58% same genus.
- **Counting blanks as misses:** 98.96% all together, 99.05% same species. Identical proteins reach 99.91% on this count, so the bar was reachable.
- **Function strings:** 98.5% identical from the same species, 99.3% among genes with a named function. Identical proteins manage 98.9% within BV-BRC itself.

## Part 2. Equally usable

| Borrowed genome against its own annotation (median of 30) | All relatives | Same genus only |
|---|---|---|
| PGFams recovered | 93.2% | 62.1% |
| Draft reactions shared | **97.8%** | 76.1% |
| Reactions lost / gained (of about 765) | 11 / 1 | 174 / 2 |
| Extra gapfilled reactions | 3 | 46 |
| Growth on the Biolog media: same answer | 100% | 98.8% |

- **My proposed bar (99% for both the vote and the draft reactions) is not met.** The vote passes at 99.97%; the draft reactions do not. 8 of 30 genomes reach 99% on draft reactions, 18 reach 95%, and the lowest is 85.7%.
- **Growth holds up:** 21 of 30 models give the same answer on every medium. The worst agrees on 92.7%.
- **The vote result says little.** A swapped genome held a median of 0.9% of the vote among about 80 others (20 genomes, 388 cases), so its errors were diluted. Where one relative decides alone, as for most contigs in the MAG pipeline, the borrowed genome's own losses count in full. In the one case where the swapped genome held most of the vote, the voted families agreed only 88%.

## Part 3. How often genes miss, and how much it matters

**Every BV-BRC gene, all relatives together**

| Outcome | Share | Genes |
|---|---|---|
| Right | 68.6% | 67,896 |
| Right: both have no PGFam | 15.2% | 15,065 |
| **Wrong PGFam** | **0.17%** | 166 |
| Relative's gene has no PGFam | 0.23% | 229 |
| PGFam given where BV-BRC has none | 0.32% | 321 |
| Not borrowed: gene not called | 5.0% | 4,902 |
| Not borrowed: no relative has it | 2.8% | 2,759 |
| Not borrowed: identity below 80% | 2.8% | 2,734 |
| Not borrowed: not the best match both ways | 2.6% | 2,564 |
| Not borrowed: coverage below 70% | 2.3% | 2,299 |

**By kind of gene**

| | Borrowed | Same PGFam |
|---|---|---|
| Metabolic | 94.3% | 99.78% |
| Other named function | 90.9% | 99.37% |
| Hypothetical | 72.3% | 99.12% |
| Under 100 amino acids | 49.9% | 99.06% |
| Isolate genomes | 87.0% | 99.54% |
| Metagenome genomes | 81.2% | 99.24% |

**By genome:** 10 of the 30 fall below 99% on their own; the lowest is 96.0%.

**What the wrong genes do: very little.** Of the 166, 21 carry the same function as the right family, and only 23 change any metabolic reaction. They look like good matches (median identity 98%), so a stricter identity cutoff would not catch many. The score margin over the runner-up barely separates them either (0.87 against 0.91).

**What the missing genes do: most of the damage.** Borrowed genomes lost 712 of 23,233 reactions (3.1%). The causes:

| Cause of a lost reaction | Share |
|---|---|
| Match rejected on coverage | 36% |
| Match rejected on identity | 35% |
| No relative has the gene | 13% |
| Not the best match both ways | 11% |
| Wrong or blank PGFam | 2% |
| Gene not called | 1% |
| Other | 3% |

**If the bar moves** (cutoffs re-chosen on the first 30 genomes for each bar, all relatives):

| Bar | Cutoffs (identity / coverage) | Agreement reached | Genes borrowed |
|---|---|---|---|
| 95% | 30 / 50 | 98.5% | 88.4% |
| 98% | 40 / 50 | 98.8% | 87.9% |
| **99%** | **80 / 70** | **99.4%** | **84.6%** |
| 99.5% | 98 / 70 | 99.7% | 77.4% |
| 99.9% | 100 / 90 | 99.96% | 53.9% |

Same-genus relatives reach 99% only at 98% identity, and then cover 3.7% of genes.

## Ideas for the next iteration

- **A looser cutoff for metabolic genes** (tested afterwards, so only a lead). From same-species relatives, metabolic genes stay at 99.7% agreement even at 30% identity and 50% coverage. Using that cuts lost reactions from 4.0% to 3.0%, which helps but does not reach the bar.
- **Join fragments:** coverage failures are the largest single cause. Many are probably genes split at contig ends; that has not been checked.
- **More relatives per genome.** This test used at most 3 of the same species.

## How far borrowing reaches

Genomes tried in random order until 30 of each kind qualified:

| | Tried | Qualified | Too few usable relatives | Too few PGFams of their own to test |
|---|---|---|---|---|
| Metagenome-derived | 80 | 30 | 38 | 12 |
| Isolates | 37 | 30 | 7 | 0 |

"Usable" means at least one relative of the same species and two of the same genus with PGFams on half their genes. All genomes tried already had relatives in GTDB, so genomes with none would do worse.

## Limits

- 30 test genomes. All have same-species relatives in BV-BRC, which many clearinghouse genomes lack.
- The vote test is weak, as said above. A test where every voter is borrowed has not been run.
- The models use ModelSEEDpy c2e31a0, which lacks a later gapfilling fix (311f720). Both sides of each comparison use the same version.

## Compute

- **GPU (FM):** protein matching, 636 genome pairs, sharing the card with the wetland worker.
- **CPU:** gene calling, identity and coverage, the vote and 180 metabolic models. None has a GPU path here.
- BV-BRC was read only, with at most 6 requests at once.

## Decisions for Andrew

1. Allow borrowing from the same species only, at 80% identity and 70% coverage?
2. Is 99% the right bar for "equally usable" too? At 97.8% of draft reactions, a lower bar such as 95% would pass on the median, though 12 of 30 genomes would still miss it.
3. Or annotate these genomes with the SEED server instead? That needs your bar for sources outside BV-BRC.

Data and code: `~/prfba_funcvote/borrow/`.
