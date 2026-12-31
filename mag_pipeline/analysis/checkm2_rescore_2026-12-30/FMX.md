# Added check FMX: FM reruns the 217 rescored reports that FF made (declared in commit f58b2d4 at 9:59:24 PM CST on 2026-12-30, before the first FMX job)

*Correction, 11:20 PM CST: this title first said "about 10:05 PM". The plan was committed in f58b2d4 at 9:59:24 PM CST, and the first FMX job started at 9:59:30 PM CST (`fmx.log`). Only the time in the title changed.*

## Why

The rescore (PLAN.md) finished at 9:47 PM CST with no decision flip (RESULT.md, to follow). FF made 217 of its 283
reports, all from iteration and step-6 inputs. FF-P, which let FF take jobs, tested a pool input (R2_B_H2O's 594 pool
bins).

PLAN.md's outcome for zero flips is to propose storing the recipe's numbers in place of the stock ones. The rule for
mixing machines says that FF output enters FM's runs only through a folder with VALIDATED. So before that proposal
reaches Andrew, FM reruns every report FF made.

This is a check added after the result. It changes no criterion of PLAN.md, and it does not touch the measurement:
- the zero flips came from the 283 reports as they are;
- FMX only decides whether FF's reports may be stored as they are.

## What runs

`fmx.py run --slots 6`: for each of the 217 FF jobs, `run_one.py` on FM with the same frozen code
(`runs/code_snapshots/rescore_2026-12-30`), the same input folder and the same stamp, 8 threads, nice 10. Outputs go to
`/mnt/hot/magp_checkm2_rescore_2026-12-30/fmx/<id>/`.
- The 45 outputs with changed rows run first.
- It runs as one `systemd-run --user` unit, which exits when the queue is empty.
- No run folder is written.

## Pass criterion (all 217)

- `quality_report.tsv` is byte-equal between FM and FF (sha256 recorded in each side's `job.json`);
- the protein files are byte-equal;
- rc is 0, and I1 passes where there is a stamp.

DIAMOND output equality is recorded but is not a criterion. Byte-equal reports are what would be stored.

## Outcomes

- **PASS:** FF's 217 reports count as validated for storing. A `VALIDATED` file is written in this folder, naming
  fmx.json.
- **Any report differs:** FF's reports are not proposed for storing. FM's reruns of all 217 are proposed in their
  place: they come from the same recipe on the machine that made the other 66, and the differing outputs are named in
  RESULT.md.

Either way, the flip counts of the rescore stay as measured. If a differing FM report gave other numbers, the harness
is run again on the FM set, and both results are reported.
