# FF split check of 2026-12-28: criteria, declared before any result

MAG pipeline session, written 2026-12-28 at 2:40 PM CST, before the check run was built.

Andrew's rule for mixing machines (~/Documents/CLAUDE.md): "first run a few finished units on the other machine and compare".
Andrew, 12-28 about 8:30 AM CST: "be sure that FF is given some of the work load here".

## Why a second check

The first check (`ff_2026-12-28/`, NOT_VALIDATED at 2:03 PM; `analysis/refine_first_merge/FF_CHECK_RESULT.md`) found every table equal except the two whose numbers come from CheckM2.
CheckM2 takes its input files in the file system's listing order, so FF's disk cannot reproduce FM's numbers.
It also found inputs that FF lacked (links behind `cache/genomes`, target paths under older code snapshots).
That verdict stands; this is a new check of a different split, with its own criteria.

## The split (rf_ff.sh with `SPLIT` in this folder; rf_lane.sh parts fm6, ffmid, finish8)

- On FM: step 6 (recruit and recruit-qc, whose gate runs CheckM2) and its reads on FM's GPU.
- On FF: step 7, the spot check, step 8 and greedy, in bubblewrap with CheckM2's and GUNC's environments mounted empty (a call fails the lane).
- On FM after the pull: the pool (cluster-pool, CheckM2 and GUNC), the clearinghouse, the poplar contig search, DONE.
- The pull refuses if FF has a pool or clearinghouse, if FF's `recruit/` differs from FM's, or if FF fetched or changed a file in `cache/genomes`. It copies only step 7, step 8 and greedy, the run folder's logs and records, and its links.
- Fixed before the check: FF's mirror now holds the five older code snapshots that `cache/genomes` links and the pinned target list point into, and FF's `cache/genomes` was reset to FM's (no dangling link; all 12,844 pinned target paths exist with the right sizes). Each push also sends FM's current `cache/genomes` and the sample's older production folder (`salterns_all/<S>/`).

## The check run

`R2_restored_D_shore.rf_splitcheck`: a fresh `rf-merge build` of the gate sample from the same plan and prep as FM's `R2_restored_D_shore.rf_merged`, run through the split with `FF_CHECK=1` (pull without VALIDATED) and `FF_STRACE=1` (failed file calls on FF recorded).

## VALIDATED is written only if all of these hold

1. Every table that `compare_runs.py --big` compares is equal between `R2_restored_D_shore.rf_splitcheck` and `R2_restored_D_shore.rf_merged`. That includes `recruit/contig_assignments.tsv`, `pool/cluster_qc.tsv` and `clearinghouse/contig_calls.tsv`. The step-7 genomes must be equal: linked by both runs, or byte-equal genome, genome object and taxonomy files with provenance equal as JSON (the first check's rule). The fresh build must equal `.rf_merged`'s `final/` and `iter*` (md5), as in the first check.
2. The lane's pinned line equals FM's lane's.
3. The spot check passes on FF (`spot.json`, 20 of 20) and again on FM (`spot_fm.json`, 20 of 20). The lane ends with DONE.
4. `analysis/refine_first_merge/ff_strace_gaps2.sh` (start = the FF part's start) reports no `GAP` line. That means no path that FM had before the FF part started was missing on FF, outside the run's own outputs. Only these classes are exempt, all known from the first check and none read as data:
   - `__pycache__` files;
   - `/mnt/hot/magp_s78/lane.status` (the memory reserve's probe);
   - `~/Documents/salterns/reassembly_2026` and its parent (`common.FORBIDDEN_WRITE_ROOTS`, realpath only);
   - `~/.gitconfig` and `~/.config/git/ignore` (git, from `code_provenance()`).
   
   Relative paths are counted, not resolved.
5. The lane log shows the three parts on their machines (fm6 and finish8 on FM, ffmid on FF), the pull's guards passed ("no pool or clearinghouse on FF, step 6 equal, genome cache unchanged"), and the FF part did not fail on an empty CheckM2 or GUNC environment.

Otherwise `NOT_VALIDATED` is written with the reason, and nothing of FF enters FM's runs.
The criteria are not changed after a result.

## What VALIDATED covers

Rows of the type the check covers: raw reads from run.json (no READS_ON_FM) and production's step 7 on /mnt/hot (the driver's `ff_type_ok`), run with the frozen `rf_lane.sh` and `rf_ff.sh` in this folder.
Further evidence, not a criterion: steps 7 to greedy of R2_restored_H2O and R2_B_H2O, built on FF in the first check, are kept there. They will be compared with FM's own lanes of those two samples once those pass greedy.
