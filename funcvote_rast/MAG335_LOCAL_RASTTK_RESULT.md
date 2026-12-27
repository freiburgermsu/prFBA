# New function names for the 335 self-annotated salterns MAGs

Written 2026-12-24, 2:16 AM CST. **Installed 4:04 PM CST the same day** (code `a5b5ed4`), after Andrew's yes: the 335 genomes now carry the new names, and the weaker ones are marked.

## In short

- **36,030 more genes get a name** (44.2% to 48.1% of all genes). No name is lost, and 64 change.
- **That adds about 52 reactions to the average genome** (median 703 to 762, with multi-function names split). None is lost.
- **All the new names come from one weaker step,** RASTtk's older k-mer set. Without it, the new annotation is practically the old one.

| All 929,755 genes | Old | New |
|---|---|---|
| Named | 44.2% | 48.1% |
| "Hypothetical protein" | 19.6% | 19.6% |
| Blank | 36.2% | 32.3% |
| Median reactions per genome, split names | 703 | 762 |
| Median reactions per genome, whole names | 625 | 674 |

## How far to trust the new names

- On 40 genomes that BV-BRC has annotated, this step filled 2.7% of the named genes, and about 86% of what it added was BV-BRC's own name (`funcvote_rast/VENUE_VALIDATION_RESULT.md`, routes A1 and A3).
- For these MAGs there is nothing to compare with, so the 52 reactions per genome can't be checked directly.
- 2,351 of the 14,544 distinct names appear only through this step.

## How it was done

- The same RASTtk as for the 84,741 representatives, in containers on poplar without network access, 3 minutes. The proteins carried only checksums as labels. All 762,429 came back, and the poplar copy is being deleted.
- The old names came from SEED's public server (12-06), without the k-mer step and without organism names. The step that uses the organism's genus is still missing: about 10% of the salterns MAGs have a genus that SEED covers.
- CPU only: RASTtk has no GPU version.

## What the change touches

- The name table, the 335 genome files, two counts and four sentences in the paper. No model, vote or deployment uses these names today.
- 5,151 genes were called with the wrong genetic code and have been called again. Using the new calls would change the genome files of up to 90 MAGs.

## Decision

Andrew, 2026-12-24, 2:55 PM CST: "yes, definitely use the new names for the MAGs." A recount from the rebuilt genome files gives the numbers above. The backup is `mag_pipeline/runs/novel_mag_db/pre_localrasttk_2026-12-24/`.

Still open: whether to use the corrected calls of the 5,151 genes.

Scripts and totals: `funcvote_rast/scripts/rasttk/mag335/`. The tables per genome and per protein are not in the repository, because the MAGs are unpublished.
