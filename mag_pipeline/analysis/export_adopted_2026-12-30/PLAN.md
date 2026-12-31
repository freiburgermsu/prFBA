# Export of the 1,316 adopted pool MAGs: plan (declared 2026-12-30, before the export runs)

MAG pipeline session.

## Authority

- Andrew, 2026-12-30 at 10:39 PM CST, a human turn in prfba-80's transcript, answering the cut-over plan's Q3: "3) yes".
- The question he was shown (prfba-80, 8:43 PM CST): "Should the 1,316 adopted MAGs be exported to a new shared folder
  with an md5 list? The other option is nothing".

## What is exported

- **Which MAGs:** every `source: mag` entry of `pool/manifest.json` in the 39 adopted runs (`mag_pipeline/adopted.py`).
  `adopted verify` must pass first, and the count must be 1,316, of which 514 are HQ. The 7 pooled cluster genomes are
  not MAGs and are not exported.
- **Which file:** each MAG's FASTA is its entry's `evidence_fasta`, the run's `final/bins/<mag>.fa`. It is copied byte
  for byte; nothing is hard-linked or renamed.
- **Where:** `/mnt/hot/magp_exports/salterns_adopted_mags_2026-12-30/`, a new folder outside every run folder, outside
  `mags_kept/` and `rollout/`, and off `/` (97% full).
  - `fasta/<mag>.fa`
  - `md5sums.txt`, in `md5sum -c` format
  - `manifest.tsv`, one row per MAG: mag, sample, run, hq, n_contigs, bp, md5, sha256, and the CheckM2 completeness
    and contamination labeled `_stock` (the stored numbers today; see below)
  - `README.md`

## CheckM2 values

The rescored numbers are not stored yet: storing them in place waits on Andrew's yes to the method. So the manifest's
CheckM2 columns are named `checkm2_completeness_stock` and `checkm2_contamination_stock`. If the rescored numbers are
stored, a `manifest_recipe.tsv` is added beside it. Nothing else changes: the FASTAs and the MAG list do not depend on
CheckM2's values, since no keep or HQ decision changes.

## Pass criteria

1. `adopted verify` passes before and after.
2. 1,316 FASTAs are written, 514 of them HQ; the names are unique.
3. Each copy's md5 and sha256 equal its source's, and `md5sum -c md5sums.txt` passes in the folder.
4. No file is written anywhere but the export folder and this analysis folder.

`RESULT.md` records the outcome.
