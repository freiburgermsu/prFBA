# FF-P: multi-chunk CheckM2 parity before FF takes rescore jobs (2026-12-30)

PLAN.md declared FF-P before any rescore run: the frozen code (`runs/code_snapshots/rescore_2026-12-30`, `qc.run_checkm2` with the recipe) runs on R2_B_H2O's 594 pool bins on FM and on FF (on a copied input, the way FF's queue jobs run).
PASS means byte-equal `quality_report.tsv` and byte-equal DIAMOND output.
FF takes rescore jobs only after PASS.

## Result: PASS (8:16 PM CST)

| | FM | FF |
|---|---|---|
| CPU | Threadripper 3970X | Ryzen 9 7950X |
| L3 seen by the system | 16,777,216 | 33,554,432 |
| Input (594 files, sha256 of the sorted concatenation) | daf2c650e7601cc7 | daf2c650e7601cc7 |
| Report sha256 | a78786713a53314c | a78786713a53314c |
| DIAMOND chunk 0 / 1 / 2 | 33f19a8887b1 / 6509233db5e4 / e10693913910 | 33f19a8887b1 / 6509233db5e4 / e10693913910 |
| Protein files | 594 equal | 594 equal |

The check covers three DIAMOND chunks.
FF's L3 is twice FM's, and without the L3 pin DIAMOND would pick a different algorithm there (see `../ff_parity/diamond_ff_2026-12-29`), so this run also tests the pin.

## Attempt 1 (8:07 PM CST) never ran CheckM2 on FF

`ffp.sh` copied the code to `code/prFBA/mag_pipeline/` on FF, but rsync creates only the last folder of a destination, and `code/prFBA` did not exist.
FF's half stopped at `ModuleNotFoundError: No module named 'mag_pipeline'` before any CheckM2 step, so attempt 1 gave no parity result (log in `ffp_evidence/ff_attempt1_setup_error/`).
FM's half had finished with rc=0.

The fix: `ffp.sh` and `rescore.py` (the same copy, used when FF slots start) now create `code/prFBA/mag_pipeline` on FF first.
Attempt 2 reused FM's finished half (same frozen code, same input) and ran only FF's.
The criterion was not changed.

## After PASS

FF's dispatcher started at 8:17 PM CST: unit `magp-c2rescore-ff`, `rescore.py run --fm 0 --ff 4 --reverse`, 4 jobs of 8 threads, taking the queue from its smallest end.
FM's dispatcher (`magp-c2rescore`, 5 jobs of 8 threads) keeps the largest end.
Claims use O_EXCL claim files, so the two dispatchers never take the same job.

Evidence: `ffp_evidence/` (log, PASS record, each side's `job.json` and `checkm2_recipe.json`).
