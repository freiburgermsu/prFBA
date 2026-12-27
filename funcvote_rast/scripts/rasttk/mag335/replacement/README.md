# New function names for the 335 self-annotated MAGs: install note

Prepared 2026-12-24. Andrew, 12-24: "yes, definitely use the new names for the MAGs." It was installed the same day (commit `a5b5ed4`). The table itself is not in the repository, because its keys belong to unpublished proteins.

| File | Goes to `mag_pipeline/runs/novel_mag_db/` as |
|---|---|
| `rast_functions.tsv` | `rast_functions.tsv` (same two columns, same 916,596 keys) |
| `rast_functions_stage.tsv` | new file: which step named each protein, and where its row comes from |
| `rast_service.DRAFT.json` | `rast_service.json` |

1. Keep the old `rast_functions.tsv` and `rast_service.json` under another name. SHA-256 of the old table: `61cccc1e…`; of the new one: `1f1144a7…`.
2. Copy the three files.
3. Rebuild: `python -m mag_pipeline novel-db build --stage final --include-b-self`.
4. Expected: `with_function_frac_median` 0.6736 (was 0.6387); `n_with_function` adds up to 629,676 (was 593,646); no gene loses its name.

- **Weaker names:** 36,030 genes (29,869 proteins) are named only by RASTtk's older k-mer set, `kmer_v1` in the stage file. Keep them recognizable.
- **155,050 rows** belong to earlier bins and keep their old names.
- **Not included:** the 5,151 genes read with the wrong genetic code. Re-calling them is a separate decision.
- **Name new proteins with the local RASTtk.** Since `a5b5ed4`, `novel-db annotate` refuses to send missing proteins to the public server unless told to.

`build_table.py` makes the files; `check_table.py` checks them against the pipeline's own protein files.
