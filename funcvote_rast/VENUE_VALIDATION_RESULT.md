# RASTtk venue pilot: result on 40 BV-BRC genomes

Written 2026-12-21, about 9:45 AM CST. The design and measures were declared in `VENUE_VALIDATION_DESIGN.md` (2026-12-20, 11:00 PM CST) before any output was scored. Andrew asked on 2026-12-20: "explore the function-string route and validate the outputs of other RASTtk sources". Data: `funcvote_rast/scripts/rasttk/venue_pilot/results/scores.json`; scripts in the same folder.

## Answer

**The full SEED pipeline from contigs (route B1) reproduces BV-BRC's own annotation:**
- 99.57% of non-hypothetical function strings are identical;
- 99.91% of template-reaction sets are identical;
- 98.9% of PGFams are identical, and 1.000 (median per genome) for genomes BV-BRC added since 2024.

That is closer to BV-BRC than BV-BRC is to itself across genomes annotated at different times: 98.05% identical strings for the same protein.

**The protein-only routes (A1, A2) give the same strings whenever they give one,** but return nothing for 4.6–4.8% of the genes BV-BRC annotates. Those blanks cost 2.3 points of reaction agreement on metabolic genes.

**Against the proposed bar** (reaction agreement within 1 point of BV-BRC's noise floor; PGFam agreement ≥ 0.99):
- B1 passes the reaction part.
- B1 is 0.1 point short of 0.99 on PGFams pooled. The shortfall is all in genomes added before 2021.
- The bar is Andrew's to set.

## Routes

| Route | What is sent | Stages |
|---|---|---|
| A1 | BV-BRC's own proteins | RastClient stages: kmer_v2, similarity for hypotheticals only |
| A2 | BV-BRC's own proteins | BV-BRC's protein stages in BV-BRC's order, including `annotate_families_patric` (PGFams) |
| B1 | the genome's contigs | SEED's default workflow (its own gene calls, then all annotation stages); genes matched to BV-BRC's by protein MD5 |

- All three ran on the public SEED server (tutorial.theseed.org).
- Sample: 40 genomes in four strata of 10: high or low PGFam row share × added to BV-BRC before 2021 or in 2024 or later; seed 20261220.

## Per-gene agreement with BV-BRC (non-hypothetical BV-BRC products)

| Measure | A1 | A2 | B1 | BV-BRC vs itself, same protein in other genomes (256 MD5s) | Within the 40 genomes (688 pairs) |
|---|---|---|---|---|---|
| Genes scored | 67,417 | 67,417 | 66,588 | 256 | 688 |
| 1. Identical string | 95.18% | 95.37% | **99.57%** | 98.05% | 99.85% |
| 3. Same role set | 95.18% | 95.37% | 99.58% | 98.05% | 99.85% |
| 4. Same EC set | 99.35% | 99.35% | 99.91% | 100% | 100% |
| 5. Same template reactions | 99.16% | 99.16% | **99.91%** | 100% | 100% |
| 5, metabolic genes only | 97.72% | 97.73% | **99.74%** | 100% (88) | 100% (280) |
| 6. Venue blank where BV-BRC has a function | 4.80% | 4.61% | 0.06% | – | – |
| Median per genome, identical string | 98.25% | 98.30% | 99.78% | – | – |

- Measure 2 (normalised string) equals measure 1 in every route.
- **The A-route gap is blanks, not different calls.** Strings that differ while both are present are about 0.02%.
- **The blanks concentrate in old genomes with a low PGFam share** (medians per genome):

  | Stratum | A1 blank | A1 identical string | B1 identical string |
  |---|---|---|---|
  | added before 2021, low PGFam share | 10.5% | 89.5% | 99.5% |
  | added before 2021, high | 0.0% | 99.96% | 100% |
  | added 2024 or later, low | 1.3% | 98.8% | 99.7% |
  | added 2024 or later, high | 4.0% | 96.0% | 99.5% |

## PGFams (A2 and B1 return them; A1 does not)

| | A2 | B1 |
|---|---|---|
| BV-BRC genes with a PGFam | 86,760 | 85,237 |
| Same PGFam | 98.78% | 98.94% |
| Different PGFam | 0.012% | 0.015% |
| No PGFam returned | 1.20% | 1.05% |
| Release | 2018-0531 (all) | 2018-0531 (all) |
| Median per genome, added 2024 or later | 1.0000 | 1.0000 |
| Median per genome, added before 2021 | 0.9972 | 0.9972 |

- Where the server returns a PGFam, it is BV-BRC's in all but about 1 in 7,000 genes.
- The misses are almost all "no PGFam". They sit in genomes added before 2021, whose stored PGFams predate the current placement inputs. This is inferred: placement requires the k-mer function call to match the family's function exactly.

## Gene calls (B1 only)

- B1 calls its own genes. A median of 98.6% of BV-BRC's CDSs per genome are matched by an identical protein (minimum 89.2%).
- The genome-level Jaccard of distinct string sets is lower (median 0.961) because unmatched proteins count against it. Per-gene agreement on matched proteins is the measure above.
- **A setup error was found and corrected:**
  - 3066321.3 is a *Spiroplasma* (Mollicutes, genetic code 4). Our first B1 call sent genetic code 11, so only 613 of 2,788 proteins matched.
  - Re-run with code 4 (`seed_full.py` now takes `gc`): all 2,788 matched; identical strings 98.4%, same PGFam 100%.
  - The code-11 output is kept in `out/B1_code11/`.
  - A production route from contigs must pass each genome's genetic code.

## What this means for the two routes

**Function strings.** The SEED pipeline from contigs gives BV-BRC's strings, so the function-string route has a validated venue for genomes outside BV-BRC, if Andrew accepts the bar.

**PGFams.** B1 and A2 return BV-BRC's PGFams, release 2018-0531. That is the release BV-BRC still uses (inferred: about 10.8 of 13 million PGFam records were inserted on 2018-08-02, and 2024+ genomes agree 0.9999).

**Placement depends on a remote BV-BRC k-mer family server.**
- The server's data directory has no public download that we found, so running a copy ourselves would need the data from BV-BRC.
- Placement is about as fast as function calling: about 1,100 proteins/s against about 1,760.

**KBase's RAST_SDK almost certainly returns no PGFams.** The PGFam stage is in `genome_annotation`, a dependency of RAST_SDK, and RAST_SDK's own workflows never include it. That is read from code, not tested on a KBase job.

## Decisions for Andrew

1. **The bar.** Is B1 (SEED's full pipeline from contigs) good enough for genomes outside BV-BRC? It passes the reaction part. It is 0.1 point under 0.99 on PGFams pooled, and at 1.000 for genomes added since 2024.
2. **PGFam placement beyond BV-BRC.** The public SEED server already places PGFams for genomes sent to it; a local copy would need the family server's data and a validation on these 40 genomes.

## Compute

- The annotation ran on the public SEED server: 40 genomes per route, 160–360 s per genome for B1.
- Scoring was table work on FM's CPU (a few minutes). No step has a GPU path.
- BV-BRC was read only through public API GETs with a generic client name.

## Note added 2026-12-21, 9:44 PM CST: most of the protein-only routes' blanks came from a missing step (post hoc)

The full pipeline (B1) runs a FIGfam k-mer step, `annotate_proteins_kmer_v1` with `annotate_null_only`, after `kmer_v2`. Routes A1 and A2 did not. Adding it, on the same 40 genomes, server and scorer:

| Route | Seconds per genome (median) | Identical string | Blank | Same reactions, metabolic genes | Same PGFam |
|---|---|---|---|---|---|
| A1, as piloted | 1.7 | 95.18% | 4.80% | 97.72% | – |
| A2, as piloted, with PGFams | 24.3 | 95.37% | 4.61% | 97.73% | 98.78% |
| **A3 = `kmer_v1` added, no PGFams** | **4.8** | **97.48%** | **2.14%** | **99.18%** | – |
| **A4 = A3 + PGFams** | **7.5** | 97.47% | 2.14% | 99.16% | 98.78% |
| B1, full pipeline from contigs | 306 | 99.57% | 0.06% | 99.74% | 98.94% |

- The step closes a little over half of the gap to B1. It is not the whole explanation.
- 1,456 genes are still blank or hypothetical in A3. B1 gives 1,281 of them BV-BRC's exact string; why the protein-only route misses them is not known. 145 of the 1,456 are metabolic, and 418 sit in one genome (397291.7).
- A3 and A4 exclude gene calling, which takes seconds per genome with pyrodigal.
- This was run after the results above were known, so it is a finding to confirm, not part of the pre-declared test. Script: `venue_pilot/run_kmer_v1.py`; output: `venue_pilot/results/kmer_v1_posthoc.json`.

## Correction added 2026-12-22, about 11:30 AM CST: the leftover blanks came from the placeholder organism name

- Routes A1–A4 sent every genome as "pilot genome"; B1 sent the real name. The similarity stage picks its database by genus, so it searched nothing in A1–A4.
- With real names and otherwise the same stages as A3 (route A3n, same 40 genomes): **99.38% identical, 0.19% blank, 99.71% same reactions on metabolic genes**, at a median of 11 s per genome. It recovers 1,274 of the 1,281 genes noted above as unexplained.
- So A1–A4 understate the protein-only route. Send the real organism name in every RastClient call.
- Route B3 (local RASTtk) is no longer blocked: see `LOCAL_RASTTK_RESULT.md`.
