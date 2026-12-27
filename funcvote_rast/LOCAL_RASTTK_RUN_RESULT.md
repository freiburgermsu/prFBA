# RAST function names for 84,741 unannotated representatives: result

2026-12-23. Ran on poplar from 9:43 AM to 2:33 PM CST, as planned in `LOCAL_RASTTK_RUN_PLAN.md`.

## Result

**All 84,741 genomes are annotated. The checks found no missing rows and no sign of lost, shifted or damaged names.** About half of the genes (52.2%) got a function name.

| Source | Genomes | Genes (million) | Named | "Hypothetical protein" | Blank |
|---|---|---|---|---|---|
| SPIRE | 63,999 | 159.7 | 50.5% | 20.8% | 28.7% |
| GTDB r232 | 14,999 | 50.2 | 52.2% | 21.2% | 26.7% |
| AllTheBacteria | 4,116 | 20.7 | 65.6% | 19.2% | 15.2% |
| MGnify | 1,627 | 4.6 | 52.6% | 20.2% | 27.2% |
| **All** | **84,741** | **235.2** | **52.2%** | **20.7%** | **27.0%** |

- **Plan:** it expected about 49% named, 23% hypothetical and 28% blank.
- **Informative names:** about 49% of the genes. The other named ones say nothing useful, such as "FIG003003: hypothetical protein" or "putative membrane protein".
- **No PGFams:** these genomes can only join a function-string vote.

## What it does not show

- **Whether the names are right.** For 69,468 of the genomes there is nothing to compare with. The other 15,273 have an annotated relative of the same species; that comparison hasn't been made.
- **Whether they improve PrGR.** That hasn't been tested. The names stay out of PrGR and all analyses until Andrew decides.

## Before using the names in a vote

- **A blank means "no match", not "function absent".** The share of named genes depends strongly on the lineage: the median genome has 22% in Nanoarchaeota, 37% in Patescibacteria and 64% in Proteobacteria. Counting blanks as absent would remove functions from exactly the new lineages this run adds.
- **6.9% of the names come from RASTtk's older k-mer set** (`kmer_v1`). They are weaker, and a third of them use spellings that the main set never gives. Test the vote with and without them.
- **Leave out the 497 SPIRE genomes labelled "Unclassified".** 493 of them have at most 4 different ribosomal proteins (the median of the other genomes is 42), so they are probably not whole bacteria or archaea.
- **Some classified genomes look broken or mixed.** The reviewer counted about 230, for example SAMN05920673, SAMN41498405 and GCA_965263245.1. They need a quality rule first.
- **At least 121 pairs of genomes are nearly the same,** mostly one isolate in both AllTheBacteria and GTDB. Each pair should count once.
- **Genetic codes:** only 11, 4 and 25 were considered. A few genomes, such as spire_mag_02747043, have many genes split at a stop codon; the cause is unknown.

## Checks

These used separate code on the FM copy. Two reviewers then tried to refute this report, and their corrections are included.

| Check | Result |
|---|---|
| Every gene of every genome has a row | 235,172,863 of 235,172,863; none twice |
| Gene count against the job list | equal for all 84,336 genomes with an expected count; the 405 whose genes we called ourselves have none |
| Proteins translated again from the raw sequences, 440 genomes with genetic code 11 | 1,291,518 of 1,291,857 identical; the other 339 have ambiguous bases, which we write as X |
| The same for all 348 genomes with genetic code 4 or 25 | all 331,602 identical (reviewer) |
| Names against the 12-22 rehearsal, 4.49 million proteins | 697 differ (0.016%) |
| Gene length against the name | fits for 96% of 73.9 million genes; 31% if names were shifted by one (reviewer) |
| 60 packs annotated a second time | 202 of 1.2 million names differ (0.017%) |
| Copy on FM against poplar | 6,441 files, all equal by checksum |

- **Repeat runs:** every difference is a name against a blank from `kmer_v1`. The rehearsal used the same software, so it shows that the run is repeatable, not that the names are right.
- **Not shown:** the names were also compared with an existing RAST annotation of GTDB proteins; those numbers are not part of this copy.
- **The 60 packs:** 20 had very few names and 40 were random. Their logs were deleted before I saved them; the result was copied from the screen.

## Run

| Step | Time |
|---|---|
| Extract and translate the genes | 21 min |
| Pack into 11,530 files | 20 min |
| Annotate with 16 containers | 3 h 56 min |
| Collect and check completeness | 12 min |

- No pack failed or had to be repeated.
- Everything on poplar ran on CPU, because RASTtk has no GPU version. The hash lookups of my check ran on FM's GPU.
- 380 representatives were left out from the start: 112 that don't look like bacteria or archaea, and 268 exact copies of another genome.

## Files

- **FM:** `~/prfba_funcvote/scale_plan/full/` (17 GB)
  - `out/functions.parquet`: one row per distinct protein, 230.6 million (SHA-256, name, step that named it, k-mer hits).
  - `cds/`: one row per gene (genome, contig, position, protein SHA-256).
  - `out/genomes.parquet`: counts per genome.
- **poplar:** `$RASTTK_ROOT/full/` (73 GB): the same files, the protein sequences (45 GB) and the raw results per pack (12 GB).
- **Repository:** `funcvote_rast/scripts/rasttk/run/` (the scripts) and `funcvote_rast/scripts/rasttk/full_check/` (the checks), with the lists in `full_check/results/`:
  - `leave_out_candidates.tsv`: the 497 genomes and the clearest other cases.
  - `low_vs_family.tsv` and `near_identical_pairs.tsv`: genomes far below their family, and the near-identical pairs.

## Decision

**Test whether these genomes improve PrGR's function-string vote?** I'd say yes, before any deployment is rebuilt with them.
