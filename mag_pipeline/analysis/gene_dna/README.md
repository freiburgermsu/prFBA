# Gene DNA for the MAG genomes (written 2026-12-10 ~1:35 AM CST, before any rebuild output)

**Request.** Andrew, 2026-12-10 ~12:40 AM CST: "gene DNA should be a part of all MAG genomes". Earlier, 2026-12-08:
"have the genomes carry their gene DNA, so that the probabilistic genomes are actual genomes too".

**Today.** The MAG genomes of steps 1-5 (`build_synthetic_genomes.build_for_asv`, fast builder) carry functions,
aliases and k/n probabilities, but no sequences: the cached source genomes hold BV-BRC PATRIC CDS functions and
aliases only. Every feature has `dna_sequence ''`, `protein_translation ''` and location length 0.

**Store.** `/mnt/hot/mag_gene_seqs` (`mag_pipeline/gene_seqs.py`, from the taxfold branch, b6c8644). It holds one
entry per source genome: every PATRIC CDS, with DNA and protein fetched from BV-BRC by sequence md5, and each
sequence checked against its md5. The 39 salterns combined_031 runs have 909 built MAG genomes over 250 source
genomes. All 250 are stored: 114 are hardlinks into the taxfold session's store, and 136 were fetched 2026-12-10
with 0 errors.

**Rebuild (`rebuild.py`).**
* **Inputs, per built MAG of `<run>/final/manifest.json`.** The MAG's own selection record, from the
  `selection.json` of the iteration that built it, read from `genome_object_path`'s iteration directory.
* **References.** The selected references minus those its build lost to fetch errors (`fetch_errors`), in
  selection order. This is the list the original build was handed.
* **Build call.** The same `BSG.build_for_asv` call as `synth.build`, inside `gene_seqs.patch(store)`. Source
  genomes are read through a private directory of symlinks into the shared genome cache. Before the build:
  * every source must have both a cache file and a store entry;
  * nothing may fetch, and nothing is written to `cache/genomes`, whose file count and mtimes are compared before
    and after.
* **Output.** A new directory, `/mnt/hot/mag_genomes_dna/<sample>/`, with its own sidecar `manifest.json`.
  Nothing in `final/`, `iter*/synth` or any cache is written. `final/manifest.json` keeps pointing at the
  sequence-less objects until Andrew decides how consumers switch.

**Acceptance (declared before the output).** A rebuilt MAG genome is accepted only if all four checks below hold.
The comparison covers both files a build writes, `<mag>.json` and `genome_objects/<mag>.json`.
1. **Same sources.** The rebuilt entry's `genomes` equals the original's, and its source digests equal the
   original synth directory's `source_digests` for those genomes. A digest difference is a cache change, reported
   as such, not as a rebuild error.
2. **Equal except for the sequence fields.** The rebuilt object equals the original once these fields are
   normalized (set to the original's values). Nothing else may differ: same keys, same order of features and
   CDSs, same ids, functions, aliases, ontology terms, probabilities, taxonomy and gc_content.
   * In every feature and every CDS: `dna_sequence`, `dna_sequence_length`, `protein_translation`,
     `protein_translation_length`, `md5`, `protein_md5`, and the length (4th element) of each `location` entry.
   * In the genome: `contig_lengths`, `dna_size` and `md5`.
3. **Sequences are the store's.** Every feature with a sequence has a `PATRIC_id` alias. Its DNA and protein
   equal the store's entry for that PATRIC id. Its `md5` is the md5 of its DNA, and its location length is the DNA
   length.
4. **Coverage.** Every source genome is in the store (`in_store`). The share of features with DNA and with protein
   is reported per MAG; a MAG with less than 95% of features carrying DNA is listed for review, not rejected.

**Normalizer check, before any MAG is rebuilt.** Check 2's normalizer must accept all 2,234 before/after pairs of
the taxfold session's `_c` genomes. Those are `pilot_R2A_B_H2O_v2_nonpoolfold` and `..._dna`, built from the same
selection without and with the store. Any pair it rejects is explained before MAGs are touched.

**Order.** First the normalizer check, then a pilot on one run (SF2_A_H2O), then the other 38 runs, reported to
Andrew. Step-7 fragment genomes, and step-8 genomes once built, are a separate decision. At about 3.2x the
sequence-less size (the `_c` pairs), step 7's `synth/` would grow from about 3 GB to about 9 GB per run.
