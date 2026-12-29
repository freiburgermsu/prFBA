# FF widening trials of 2026-12-28: criteria, declared before any result

MAG pipeline session, written 2026-12-28 at 9:01 PM CST, before either trial lane started.

Andrew, about 8:55 PM CST: "the long-term intention is to use FF as much as FM".
The FF split is accepted for one row type (../ff_split_accepted_2026-12-28/VALIDATED): raw reads from run.json and
production's step 7 on /mnt/hot. Of the 15 unstarted rows, 12 are of two other types, whose input staging was never
traced: raw reads only in FM's READS_ON_FM copy (pushed per sample), and production's step 7 on /mnt/cold (pushed to
FF's cold mirror, pulled back next to it on /mnt/cold). One traced row of each type runs through the same frozen
scripts (byte-identical to the accepted folder's) in this folder:

- R2_C_D2: raw reads from run.json, production's step 7 on /mnt/cold.
- SF2_A_D1: raw reads only in READS_ON_FM (/mnt/hot/salterns_reads_poplar), production's step 7 on /mnt/hot.

Each lane holds before its pull until this folder has VALIDATED. VALIDATED is written only if, for both lanes:

1. The lane log shows fm6 on FM and ffmid on FF, and the FF part ended with "FF part done (LANE_PART=ffmid".
2. The spot check on FF passed (spot.json, 20 of 20).
3. analysis/refine_first_merge/ff_strace_gaps2.sh (start = the FF part's start) reports no GAP line; the exempt
   classes are those of ../ff_split_2026-12-28/VALIDATION_CRITERIA.md.

After VALIDATED, each lane pulls (its guards must pass) and finishes on FM (finish8: steps 6 to greedy recorded done,
spot check again on FM, DONE). A lane that fails any of this goes back to FM's queue and the type stays off FF.
If both pass, the FF driver is restarted with FF_ALLOW_COLD=1 and FF_ALLOW_FMREADS=1 (rows with both features count
as covered, since each feature was traced). The criteria are not changed after a result.
