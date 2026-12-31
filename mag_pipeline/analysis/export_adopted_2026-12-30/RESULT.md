# Export of the 1,316 adopted pool MAGs: result (2026-12-30)

MAG pipeline session. The plan, `PLAN.md`, was committed in d0487f9 at 10:45:43 PM CST, before the export ran at
10:46 PM.

## Verdict: PASS (all four criteria)

| Criterion | Result |
|---|---|
| 1. `adopted verify` before and after | OK both times: 39 runs; 1,316 pool MAGs, 514 HQ, 7 pooled, 0 pooled HQ |
| 2. 1,316 FASTAs, 514 HQ, unique names | 1,316 written, 514 HQ, from 39 samples, 1,316 unique names |
| 3. Copies equal their sources | md5 and sha256 of every copy equal its source's; `md5sum -c md5sums.txt` passes |
| 4. Writes only in the export folder and here | yes |

## Where

`/mnt/hot/magp_exports/salterns_adopted_mags_2026-12-30/` holds 3.4 GB (3,556,451,652 bp of sequence):
- `fasta/<mag>.fa`
- `md5sums.txt`
- `manifest.tsv`: also copied here
- `README.md`

## CheckM2 columns

The manifest's CheckM2 columns are the stored (stock) numbers. If Andrew approves storing the rescored numbers in place,
`manifest_recipe.tsv` is added beside it. The FASTAs and the MAG list stay as they are either way: no keep or HQ
decision changes (`../checkm2_rescore_2026-12-30/RESULT.md`).

## Compute

The export is file copies plus checksums, on FM's CPU, which took under a minute.
