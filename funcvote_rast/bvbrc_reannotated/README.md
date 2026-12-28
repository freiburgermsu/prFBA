# BV-BRC genomes without function names, annotated with RASTtk

Written 2026-12-28. Function names for 312 public BV-BRC genomes whose genes BV-BRC called but almost never named.

## What and why

PrGR builds a genome for a 16S sequence from the gene content of related BV-BRC genomes, by a vote. A few BV-BRC records have their genes but almost no function names: no protein family (PGFam) on any gene, and fewer than 100 different function names. Such a record votes "absent" for nearly every function, so it removed real functions from the genomes it voted in.

There were 321 such records among the BV-BRC genomes PrGR uses. 9 of them have no genes at all (7 have no genome record in BV-BRC, and 2 are fragments of 6 and 12 kb), so they are left out. The other 312 were annotated here.

## Result

| 964,133 genes of 312 genomes | BV-BRC | RASTtk here |
|---|---|---|
| Named with a function other than "hypothetical protein"¹ | 14,997 (1.6%) | 451,558 (46.8%) |
| Different function names per genome, median | 30.5 | 1,106 |

¹ BV-BRC's count includes 1,002 names on genes without a protein, which RASTtk could not see.

- RASTtk named 652,535 genes (67.7%); 200,977 of these names end in "hypothetical protein". 310,469 genes (32.2%) got no name, and 1,129 have no protein sequence in BV-BRC.
- 33,277 names (3.5% of genes) come from RASTtk's older k-mer step (`step` = `kmer_v1`), which is weaker. The rest come from the main k-mer step (`kmer_v2`).
- 1 genome still has fewer than 100 different names (2841811.3, 160 genes).

**Control.** 8 well-annotated BV-BRC genomes went through the same run. RASTtk's name equals BV-BRC's own for 96.9% of their 10,485 named genes. For 6 of the 8 this equals an earlier run of the same software exactly, and the other 2 differ by at most 0.2 points. That shows the names came back to the right genes. (`control.json`)

## Files

- `genes.tsv.gz`: one row per own PATRIC CDS of the 312 genomes.
  - `genome_id`, `patric_id`: BV-BRC's ids.
  - `aa_sequence_md5`: BV-BRC's key of the protein; BV-BRC serves the sequence by it.
  - `has_sequence`: whether BV-BRC has a protein for the gene.
  - `function`: RASTtk's name, empty where it gave none.
  - `step`: `kmer_v2` or `kmer_v1`; empty where `function` is empty.
  - `hits`: the number of k-mer hits behind the name (for `kmer_v1`, the hits of the best function minus those of the second best).
  - `bvbrc_product`: BV-BRC's own name, for comparison.
- `genomes.tsv`: counts per genome: genes (`n_rows_own`), genes without a protein, blank, named, named by each step, distinct names (`n_functions`, "hypothetical protein" included) and distinct informative names, genes with an informative BV-BRC name (`n_bvbrc_named_not_used`), and `still_near_empty` (fewer than 100 distinct names).
- `run_facts.json`: exactly how RASTtk was run.
- `control.json`: the control above.
- `list.tsv`: the 321 records with their counts in PrGR's copy of BV-BRC; `controls.txt`: the control genomes.
- `scripts/`: the three steps (below).

## How it was made

1. **Genes:** each genome's own PATRIC CDS rows and their proteins were fetched from the BV-BRC API on 2026-12-28 (`scripts/fetch_all.py`). Every protein matched its BV-BRC checksum, and every genome's gene count matched PrGR's earlier copy of the record.
2. **Annotation:** the proteins of 963,004 genes (949,451 distinct), pooled with the control genomes and each distinct protein once (974,375), went through RASTtk, from the `kbase/rast_base:1.9.1` container image, offline on 2026-12-28 (`scripts/build_input.py`). Two steps ran: the main k-mer step, then the older k-mer step on proteins still without a name. That second rule comes from a local patch of the container's annotation module; the checksums of the patched files are in `run_facts.json`.
3. **Back to genes:** names were joined back to each gene by the protein's checksum (`scripts/make_table.py`).

## Running the scripts

They record how the table was made and use paths of the original machine. They also need files elsewhere in this repository:
- `fetch_all.py` uses `funcvote_rast/scripts/rasttk/venue_pilot/bvbrc_proteins.py` and `funcvote_rast/scripts/strings/scripts/fetch_fv1.py`;
- `build_input.py` uses `function_strings.py` (branch `fv-strings`) and the pack writer in `funcvote_rast/scripts/rasttk/run/`, whose README describes the RASTtk run itself;
- `make_table.py` writes one more column, `protein_sha256`, which is left out of the published table; it is the SHA-256 of the protein sequence.

## Limits

- **Two steps only.** BV-BRC's full pipeline also searches genus-specific protein databases and assigns protein families. Without those, 2 to 3% of the genes BV-BRC would name stay blank (2.3% in a 40-genome test, 2.6% in the control here), and there are no PGFams.
- **The older k-mer step is slightly unstable.** The same input always gives the same names. But a weak name (2 or 3 hits) can turn blank, or the reverse, when the protein is annotated together with different proteins. Measured: 0 to 4 of 1,000 names with 3 hits, 2 of 286 proteins with selenocysteine, and none of 500 names with 6 or more hits. Names with 2, 4 or 5 hits were not tested; the `hits` column shows which names those are.
- **Pooled input:** every protein was sent as "Bacteria", genetic code 11, organism "Unknown". No step that ran reads these.
- **BV-BRC's own names on these genomes are kept separately,** in `bvbrc_product`, not merged with RASTtk's.

## Use in PrGR

In PrGR these genomes enter the function-name vote under their own source label, separate from BV-BRC's annotation, and only in builds that accept that source.
