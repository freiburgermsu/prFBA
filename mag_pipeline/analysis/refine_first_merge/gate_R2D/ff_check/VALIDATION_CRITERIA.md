# FF check: when FF's lane results may enter FM's runs (declared 2026-12-28 ~10:20 AM CST, before the result)

Andrew's rule for mixing machines (~/Documents/CLAUDE.md): "first run a few finished units on the other machine and compare".

Check run: `R2_restored_D_shore.rf_ffcheck`, a fresh `rf-merge build` of the gate sample from the same plan and prep as
FM's `R2_restored_D_shore.rf_merged` (its final/ and iter*/ md5-equal to the FM run's apart from final/REPORT.md), run
through the FF part of the lane on FF (strace on) and finished on FM (spot check, poplar contig search, import).

`VALIDATED` is written only if all of these hold:

1. `compare_runs.py R2_restored_D_shore.rf_merged R2_restored_D_shore.rf_ffcheck --big`: every table equal (row
   multisets, path columns dropped), including the step-8 read map and the clearinghouse read profile; step-7 genomes:
   the same keys, every genome, genome object and taxonomy file byte-equal, provenance equal as JSON.
   One allowed exception, because FM itself showed it between production and a rebuild: a read-profile row whose
   genome differs between two databases while every statistic (ANI, abundance, containment) is identical. It is
   recorded, not ignored. Any other difference fails.
2. The lane's pinned line (code, converter and module sha256) equals FM's lane's.
3. The FF part's spot check and the finish's spot check on FM both 20/20 equal.
4. `ff_strace_gaps.sh` finds no input that FM has and FF lacks, apart from files shown not to affect results
   (`__pycache__`, `/mnt/hot/magp_s78/lane.status` (memory reserve only), FORBIDDEN_WRITE_ROOTS paths that are only
   resolved with realpath).

Otherwise `NOT_VALIDATED` is written with the reason, and FF's lane outputs stay on FF.

Scope: the result covers the rows of the same type (raw reads from run.json, production step 7 on /mnt/hot): the
driver (`tools/rf_ff.sh`) takes only those. The R1/SF2 samples (reads from the READS_ON_FM copy) and the samples with
step 7 on /mnt/cold need their own check before FF takes them.
