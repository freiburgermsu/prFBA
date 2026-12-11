# Mapping targets that carry both the MAG's contigs and its reference genes: design

Written 2026-12-10, about 10:15 PM CST, for two requests from Andrew:
- "try to leverage the sequences to facilitate mapping";
- "can the DNA in the MAG probabilistic genomes contain both the genetic content of the reference genomes and the MAGs
  own contigs, to facilitate mapping to either?"

Status: **design, not run.**

## What a MAG genome holds today

- **Features.** A MAG's probabilistic genome (step 1, `synth.build`) takes its features from its selected references:
  BV-BRC PATRIC annotation, k/n, one reference by default.
  - Since 2026-12-10, each feature also carries its reference gene's DNA and protein.
  - The MAG's own contigs are not in it, and neither are the MAG's own genes.
- **Step 6 already maps to "either".**
  - `recruit.build_db` indexes the MAG's contigs together with its grouped references' whole genomes
    (ANI ≥ 95, AF ≥ 50; `mag_read_lca --genome-groups`).
  - A read that aligns best to either one credits the MAG's leaf.
  - So the combination exists, but as a FASTA database built per run, not inside the genome object.

## Can the genome object carry both? Yes, in one of two ways, and they differ

1. **Contigs as the genome's assembly; features unchanged.**
   - KBase genome objects keep contigs outside the features, through an assembly (`assembly_ref`, `contig_ids`,
     `contig_lengths`).
   - Pointing that at the MAG's FASTA adds the MAG's DNA, intergenic regions included, without changing any feature,
     function or k/n. The model is unchanged.
   - The DNA equality check (analysis/gene_dna) would allow these contig fields as well.
2. **The MAG's own genes as features.** This changes the gene set, and so the model. It would be a new kind of genome,
   not a DNA addition, so it is not proposed here.

**Recommended:** option 1, plus two per-genome products built from the object and the MAG FASTA.
1. **Per-feature MAG evidence.** Align each feature's reference gene DNA to the MAG's contigs (`minimap2 -x asm20`,
   seconds per MAG). Each feature then records whether, where and at what identity the MAG holds that gene.
   - This also gives the probabilistic genome observed support: "present in the MAG" against "reference-only, possibly
     MAG incompleteness".
2. **A mapping FASTA** (`<mag>.targets.fna`): the MAG's contigs, plus the reference genes that the MAG does not hold.
   - The reference genes fill in what the MAG's incompleteness left out.
   - Records are tagged by origin (`mag|…`, `refgene|<gid>|<feature>`), so a read credits the same genome either way.

## Pilot (to declare in full before it runs)

**Sample.** One run's step-6 read sample: the GPU-classified pairs, tiers 0.98 / 0.96.

**Arms.** Four target sets, each mapped with step 6's flags, the same reads and the same competing genomes. Only the
MAG's own target changes, so -p and -N act the same way in every arm (the lost-mates lesson).

| arm | the MAG's target |
|---|---|
| A, today | MAG contigs + whole grouped reference genomes |
| B | MAG contigs + reference genes the MAG lacks |
| C | MAG contigs + all reference genes |
| D | MAG contigs alone |

**Measures:**
- reads credited per MAG and their identity tiers;
- reads that move between MAGs or to decoys;
- the reference-only genes' share of credit, by gene;
- the cost: index bytes and mapping time.

**Expectations, declared:**
- B and C lose intergenic and gene-edge reads relative to A.
- B and C gain specificity over A where the whole reference carries genes from relatives' lineages.
- D gives the floor.

**Adoption.** A new target is adopted only if it changes credited reads by at most a declared margin, or improves
held-out recruitment in `validation/recruit_holdout`.

**GPU.** Step 6 already classifies reads on the GPU (`mag_read_lca --backend gpu`). A gene-level target set is only
slightly smaller than a whole reference (genes are about 85–90% of a bacterial genome), so the index cost changes
little; any benefit would be specificity, not speed.
