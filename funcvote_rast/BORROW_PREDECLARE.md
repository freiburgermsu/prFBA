# Can a gene's BV-BRC annotation be borrowed from a relative? Test plan, fixed before any data are fetched

Written by the taxfold session, 2026-12-21, 8:41 PM CST. Status: **frozen** (hash in `~/prfba_funcvote/borrow/PLAN_SHA256.txt`).

**Andrew's rule (2026-12-20, about 10:30 PM CST):** "its fine to borrow gene annotations from a relative if its proven that they are the same gene and equally transferrable."
**Andrew's go-ahead (2026-12-21, about 8:21 PM CST):** "yes, write the test plan as designed for the proved borrowing and 99% seems reasonable but be sure to measure the frequency of genes missing this threshold or how significant this can be so that we can iterate this later."

## Question

PrGR can use a genome only if it carries BV-BRC's annotation (a PGFam and a function string per gene). About 121,100 clearinghouse representatives have none.
If a gene in such a genome is matched to a relative's BV-BRC gene and the relative's PGFam and function string are copied over, do we get what BV-BRC itself would have written?

## Method: hide, borrow, compare

1. Take genomes BV-BRC has annotated (**targets**) and hide that annotation.
2. Call their genes as for an unannotated genome: pyrodigal 3.7.1 on the contigs (the clearinghouse's gene caller), genetic code from GTDB.
3. Match each called protein against the BV-BRC proteins of its **relatives**. The target itself, and any genome with the same assembly or BioSample, is never a relative.
4. Copy the matched gene's PGFam and function string.
5. Compare with BV-BRC's own annotation of the target. A called gene and a BV-BRC gene are the same gene if they share contig, strand and stop position.

## Sample

- **60 targets**, seed 20261221, from GTDB r232 genomes with a live BV-BRC record of the same assembly (tiers `exact`, `pair_same_version`), one per genus:
  - 30 derived from metagenomes (the kind of genome that needs borrowing) and 30 isolates;
  - at least 300 BV-BRC genes with a PGFam; CheckM2 completeness ≥ 70 and contamination ≤ 5 (GTDB metadata); 200 contigs or fewer for isolates, 1,000 or fewer for metagenome-derived.
- **Relatives per target**, by GTDB r232 lineage, all with live BV-BRC records:
  - up to 3 of the same species;
  - up to 3 of the same genus, each a different other species;
  - up to 2 of the same family, each from a different other genus.
- A target needs at least 1 same-species and 2 same-genus relatives.
- **Donor floor:** a relative must have a PGFam on at least 50% of its genes and at least 300 such genes. One that fails is replaced by the next in the seeded order.
- **Split:** within each half (metagenome, isolate), 15 targets **calibrate** and 15 **validate**, assigned by the seed.

## Matching

- Protein Smith–Waterman, BLOSUM62, gap −11/−1, every called protein against every relative protein (`gpusw`, on FM's GPU).
- **Reciprocal best hit** against each relative separately.
- Identity and coverage (of both proteins) come from the traceback of the best-hit pairs.
- Within a class of relatives, each gene borrows from the passing match with the highest identity (ties: higher score, then genome id).
- **Arms:** same species only; same genus only (other species); same family only (other genera); and all relatives together, which is what production would do.

## The gate and how it is chosen

- **Gate:** reciprocal best hit, identity ≥ I, coverage of both proteins ≥ C.
- **Grid:** I in {30, 40, 50, 60, 70, 80, 90, 95, 98, 100}%; C in {50, 70, 80, 90, 95}%.
- On the **calibration** half, all relatives together: take the gate that borrows the most genes among those whose PGFam agreement has a 95% CI lower bound ≥ 99%. If none qualifies, take the gate with the highest lower bound, and say so.
- That one gate is then read on the **validation** half. Nothing is re-chosen there.

## Part 1. Same gene

**What a blank means.** BV-BRC leaves some genes without a PGFam, and not consistently.
In existing data (257 proteins found in several BV-BRC genomes, 21,849 genome pairs), identical proteins carried the same PGFam in all 20,727 pairs where both had one, but in 206 of 20,933 pairs (1.0%) only one of the two had a PGFam.
So a strict "equal, blanks included" rate tops out near 99.0% even for identical proteins. Two rates are therefore kept apart:

- **PGFam agreement (primary):** borrowed genes whose PGFam equals BV-BRC's own / borrowed genes where BV-BRC gives the target gene a PGFam.
- **Strict agreement (reported beside it):** the same numerator over all borrowed genes that have a matching BV-BRC gene, so a blank in the target counts as a miss. Its ceiling is measured here on identical proteins.

**Verdict, per arm, on the validation half:**

| Verdict | Condition |
|---|---|
| **Proven** | PGFam agreement ≥ 99% |
| **Proven with margin** | its 95% CI lower bound is also ≥ 99% |
| **Not proven** | below 99% |

CIs: bootstrap over targets, 2,000 draws, seed 1729. The function string is scored the same way and reported against BV-BRC's own consistency (98.05% identical strings for identical proteins), not against 99%.

## Part 2. Equally transferable

Each validation target is rebuilt from borrowed annotation alone and compared with its own BV-BRC annotation:

1. **PGFam set:** share recovered, share wrong, Jaccard.
2. **Vote:** for targets that vote in the EC benchmark's neighbourhoods, the target's PGFam set is swapped for its borrowed set and the vote is re-run (up to 20 cells per target, seeded). Readouts: Jaccard of the voted families, and the change in EC F1. A harsher version puts the target alone in the neighbourhood.
3. **Model:** GEMs from the two sets of function strings, same template, gapfilling and media (the GEM harness of `gem_flux_validation`). Readouts: draft reaction Jaccard, gapfilled reactions, Biolog growth agreement.

**Bar.** Andrew set 99% for the same-gene part only. For this part I use the same number, as my own proposal for him to change: **transferable** if the median target has a voted-family Jaccard ≥ 0.99 and a draft reaction Jaccard ≥ 0.99. The full distributions are reported either way.

## Part 3. How often genes miss the bar, and how much it matters

This is the part Andrew asked for so that the bar can be iterated. All of it is descriptive.

**How often.** Every gene BV-BRC annotated in a target gets exactly one outcome, per arm:

| Outcome | Meaning |
|---|---|
| right | borrowed, same PGFam |
| wrong | borrowed, a different PGFam |
| donor blank | borrowed, but the relative's gene has no PGFam |
| extra | borrowed a PGFam where BV-BRC has none |
| failed identity / failed coverage | a reciprocal best hit exists but the gate rejects it |
| not reciprocal | a best hit exists, but the relative's gene matches another gene better |
| no match | no relative has the gene (best score below 50 bits) |
| not called | pyrodigal did not call the gene |

Called genes with no BV-BRC counterpart are counted apart.

- By arm, by relatedness (genome-level amino-acid identity, the median over reciprocal best hits, in bands), by metagenome or isolate, by protein length, and by function class: metabolic (its string maps to a template reaction), other named, hypothetical.
- **Genomes:** how many targets fall below 99% on their own.
- **Trade-off curve:** genes borrowed against agreement over the whole grid, and the best yield at bars of 95, 98, 99, 99.5 and 99.9%.
- **What a wrong or missed gene looks like:** identity, coverage, length, and the score margin over the best competing gene with another PGFam. The margin is the first candidate for a better gate.

**How much it matters.**
- **Harmless and harmful wrongs:** a wrong PGFam with the same function string changes nothing in a model; one that adds or removes a template reaction does.
- Reactions gained and lost per genome through wrong genes and through missed genes, separately.
- The same for the vote and the model of Part 2, with missed genes only (wrong ones corrected) and wrong genes only (missed ones restored), to show which kind drives any difference.

## Rules

- BV-BRC only: PATRIC rows whose `patric_id` starts with the genome's own `fig|<id>.`; read-only API calls, at most 6 at once, no personal details sent.
- A failed fetch drops the genome and the next in the seeded order replaces it; replacements are listed.
- Nothing here enters PrGR. Adopting borrowing, the gate and the relatedness limit are Andrew's decisions.
- Any change after this freeze is written below as a dated amendment, saying what had been seen.

## Compute

- Protein matching: FM's GPU (`gpusw`), sharing the card with the wetland worker (about 8 GB free).
- CPU, no GPU path: gene calling (pyrodigal), tracebacks, model building (Gurobi).
- Data and code: `~/prfba_funcvote/borrow/`. Report: `funcvote_rast/BORROW_RESULT.md` and PDF.

## Amendment 1, 2026-12-21, 8:52 PM CST

**Seen so far:** the sample draw and part of the fetch, and matching tables for two targets (run times and hit counts only). No borrowed PGFam has been compared with BV-BRC's.

1. **Extra targets for the vote readout of Part 2.** Only 22 of the 180 drawn candidates vote in the EC benchmark, so about 4 of the 30 validation targets would have carried that readout.
   - 30 more targets are drawn from the 13,795 benchmark voters that have a GTDB lineage and a BV-BRC record of the same assembly: 15 derived from metagenomes and 15 isolates, or as many metagenome genomes as qualify, filled with isolates.
   - Same eligibility, relatives, floors and seed; no genus of the 180 candidates.
   - They use the gate chosen on the calibration half. They serve only the vote readout; their Part 1 numbers are shown apart and do not enter its verdict.
2. **The "target alone" version of the vote readout is dropped.** With one voter the voted families are that voter's own set, so it repeats readout 1.
3. **Reach is reported.** The share of drawn candidates with no qualifying relative, and why, is reported by metagenome or isolate. Genomes in lineages whose BV-BRC records carry few PGFams have nothing to borrow, whatever the gate.
4. **Gap cost, stated exactly:** `gpusw` charges 11 for the first gap position and 1 for each further one. BLAST's 11/1 charges 12 for the first. The bit scores use BLAST's constants, so the 50-bit floor is approximate. It is not the gate.
