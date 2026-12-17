# Old (taxfold chain) vs new (pipeline greedy stage) on the salterns production samples: pre-declaration

Written 2026-12-16 ~10:50 AM CST, before any amendment-11 stage output exists. The only new-pipeline output at
writing is R2_C_D2's stage run of 2026-12-15 (tol None), the owner's parity run.

Andrew, 2026-12-16: "yes, run the outstanding runs through the new pipeline and rerun the old runs through the new
pipeline too so that there is exclusively new pipeline content. also compare the results between the new and old
pipelines to assess value of the new pipeline".

## What is compared

- Old: the taxfold production chain (`_cpg_prod/<S>/run_chain.sh`). Its outputs are the build in
  `/mnt/hot/prfba_taxfold_runs/_cpg_prod/<S>/build/amend1_G1m_all/` and the cluster format, pool QC and clearinghouse
  in `/mnt/hot/prfba_taxfold_runs/_cpg_pool/<S>/shadow/`. 27 samples, built without a stop tolerance.
- New: the pipeline's greedy stage (`python -m mag_pipeline greedy`), then cluster-pool and clearinghouse with
  `--clusters-subdir greedy`, in the run's own `greedy/`, `pool/` and `clearinghouse/` directories. All 39 samples,
  built with amendment 11 (`--stop-tol 0.001`), which Andrew approved on 2026-12-16 (10:28 AM CST; he outlined
  the rule on 2026-12-15). [Date corrected in Revision 1.]
- Only the 27 samples with both are compared. The 12 that only the new pipeline ran are reported descriptively, with
  the same measures.

The two differ by design in one rule, amendment 11. The stage is otherwise a port of the chain: on R2_C_D2 at tol
None every output was equal (greedy_stage PLAN, Verification 2). Any difference beyond amendment 11 is a defect to
explain, not a finding.

## Measures (per sample, then pooled over the 27)

M1. Build: alive genomes, iterations, stop reason, moved share of the last round, fold outcome counts (fold genus,
    fold species, no_match), and the test-half shares the build reports (test rp, test contig).
M2. Fragment agreement: from `fragment_clusters.parquet` (same row order, checked by fragment name), each fragment's
    greedy genome (cluster -> genome_key -> greedy_genome through `greedy_map.tsv`; no cluster = unassigned).
    Agreement = share of fragments with the same greedy genome, or unassigned in both. Reported separately for read
    pairs and for contigs (count and bp), over all fragments and over fragments assigned in either.
M3. Genome sets: Jaccard of alive greedy-genome ids; for genomes in both, the share with identical reference sets;
    Jaccard of the genomes holding more than 1,000 read pairs (the set Andrew chose for objects).
M4. Pool QC: outcome counts (POOLED_MQ, FAILED_QC, NOT_ASSESSABLE and any other), the pooled set matched by greedy
    genome, median CheckM2 completeness of the scored genomes.
M5. Clearinghouse: sha256 equality of the contig queries (`contigs/queries.fa`) and of the no-hit read files; whether
    the search outputs (skani hits, sylph profile) exist for each side.
M6. Cost: build wall time and peak RSS where recorded, and rounds run.

## How it will be read (fixed now)

- "Same output" for a sample: M2 agreement >= 0.99 for read pairs and for contigs, M3 alive-genome Jaccard >= 0.95,
  the identical pooled set (M4), and identical clearinghouse queries (M5).
- Expected, from the stop-rule replay on the old trajectories (`analysis/cpg_assign/amend11_stoptol.tsv`): the new
  build stops at the replayed round in every sample (median 4, range 3-26). Where the replay cuts few moves
  (moved_after_stop_share < 0.001, 16 of 27), agreement >= 0.999 is expected. The 4 builds that ran out at 30 rounds
  without converging (R1_A_H2O, R2A_B_H2O, R2_A_D1, R2_B_H2O) and R2_A_H2O are where differences should concentrate.
  moved_after_stop_share sums moves over the rounds cut, so it bounds churn, not net change.
- A sample below the "same output" bar is attributed to amendment 11 only if its new build stopped earlier than the
  old one; otherwise it is reported as unexplained.
- The value of the new pipeline is then stated in three parts: whether the output is the same (above); what it costs
  (M6: rounds and wall time saved); and what it adds that the chain lacked (records with content keys, gates, refusals,
  restartable sub-stages), listed but not scored.
- If the new pipeline does not run the clearinghouse search, M5 says so and the clearinghouse is compared on queries only.

## Revision 1 (Wed 2026-12-16, 12:40 PM CST)

Written before any amendment-11 stage output exists: at 12:38 PM CST no salterns run directory holds a build with
`stop_tol` (R2_C_D2, R2_restored_H2O and SF2_A_H2O are tol None; the amendment-11 lane started at 12:34 PM and its first
run, R2_restored_C_black, was still building). Two things prompted it:

- an independent pre-commit check of this file and of `compare_old_new.py`, which found gaps between them;
- Andrew's decisions of 12:26 PM CST and after, which change by design what the pool and the clearinghouse receive:
  - A1: step-8 no-hit fragments that the build placed on a MAG target are credited to that MAG as a separate,
    flagged count when the alignment to it has at least 500 alignment columns (`c` in `hits.npz`, source 1); credited
    fragments leave the clearinghouse queries. Read pairs stay residual until he sets a read-pair bar.
  - B1: step-8 no-hit fragments get no greedy-genome membership; they are residual clearinghouse queries.
  - Reads: one joint sylph profile over GTDB r232 and the novel representatives, with each row flagged by database
    ("is it possible to do GTDB & the novel database combined but still flag whether a query hit GTDB or the novel
    database? that would be the best option").

What changes:

1. M1's shares are in-sample: production builds use `--half all`, so the build's "test" shares are its build shares.
2. M2 is computed from each build's own hard labels (`assignment.parquet`, the highest-weight row per fragment, ties by
   target name), not from the cluster format, so A1 and B1 cannot enter the build comparison. It is reported over all
   fragments, over fragments assigned on either side, and over fragments step 8 hit (`hits_`, the set A1 and B1 do not
   touch). The cluster-format agreement is reported separately (`fmt_`), with the step-8 no-hit fragments each side
   keeps inside greedy genomes (B1 makes the new count 0).
3. "Same output" becomes "same build": agreement over fragments step 8 hit and that are assigned on either side, at
   least 0.99 for read pairs and for contigs, and alive-genome Jaccard at least 0.95. The expectation where the replay
   cut under 0.1% (16 of 27) is at least 0.999 on the same base. The all-fragment agreement is reported beside it.
4. The pool and the clearinghouse leave the bar; their differences are designed and are reported:
   - contig queries: the step-8 no-hit set does not depend on the build, so the new queries should be a subset of the
     old, and old minus new should be exactly the contigs A1 credits;
   - read profile: joint against GTDB-only, so the shares are not comparable; reported per database;
   - pool: outcome counts, the pooled set (any `POOLED_*` outcome) and HQ/MQ label changes, and the genomes whose
     outcome changed; a change is read against B1 (the genome lost no-hit members) or amendment 11 (its members moved).
5. M3 compares reference lists three ways: as sets (the declared measure), in order, and by top reference.
6. M6, new side: `greedy/build/build.json` (`seconds`, `ru_maxrss_gib_process`, `numpy_hugepages`, `version`); old side:
   the chain's `/usr/bin/time -v` file. Wall time is confounded by machine load (FM's load differed between the runs),
   so rounds run are the load-free cost measure; wall time and peak memory are reported, not ranked.
7. A side whose pool or format does not match its own build (genome keys, reference lists or read-pair counts) is
   reported as stale, not compared.
8. Port parity: the tol-None stage runs of the 27 build the greedy stage only and are overwritten by the amendment-11
   rebuild, so port parity is the pipeline owner's own check (`compare_chain.py`, records in
   `/mnt/hot/magp_greedyB/parity/`). This script labels any tol-None new build "parity (tol None)" and expects exact
   equality there.
9. The attribution rule and the expectation checks are computed per sample (`attribution`, `stops_at_replay`,
   `expect_0999`, `meets_0999`) and summarised, with agreement pooled over samples as sums of counts.

## Revision 2 (2026-12-16, 2:20 PM CST)

Written after an independent review of Revision 1 and of `compare_old_new.py`, and after the first tol-None parity
rows. Seen at this point:

- R2_C_D2, R1_A_D1 and R1_A_D2 at tol None: exact parity.
- R2_restored_C_black and R2_restored_D_shore with amendment 11: new side only.

No amendment-11 build had an old build to compare against, so no amendment-11 comparison had been seen. Revision 2
changes the instrument, not the bars: 0.99, 0.999 and 0.95 stay.

1. Corrects Revision 1 item 8. All 29 tol-None stage builds are rebuilt with amendment 11 after the parity pass.
   That is the 26 chain-lane samples plus R2_C_D2, R2_restored_H2O and SF2_A_H2O; the pipeline owner confirmed the
   rebuild is queued at 2:15 PM CST. R2_C_D2's stage run also holds pool and clearinghouse outputs; once greedy/ is
   rebuilt they go stale and stay stale until cluster-pool and the export rerun. The owner's redo lane starts only
   after every one of the 29 has a saved row:
   - the rows are in `parity/` (`--tag parity_<S> --out parity`);
   - the two no-chain tol-None builds (R2_restored_H2O, SF2_A_H2O) are kept, with checksums, under
     `/mnt/hot/prfba_taxfold_runs/_ovn_tolnone/<S>/`. They have no old chain, so they are the only record of those
     samples at tol None.
   The 10 no-chain runs already build with amendment 11.
2. Statuses come from the builds alone:
   - `amendment 11`, `parity (tol None)`, `new only (<tolerance>)` or `pending`;
   - `stale` only when the two cluster formats list different fragments, so a fid would not name the same fragment
     on both sides;
   - `error` only for the build layer.
   The later layers each get their own status columns (`fmt_status_<side>`, `pool_status_<side>`,
   `pool_compare_status`, `ch_status`, `ch_status_<side>`). A stale or failing later layer no longer removes a
   sample's build verdict.
3. `parity_exact` requires every one of these:
   - all-fragment agreement 1.0 for read pairs and contigs, plus the `hits_` agreement 1.0;
   - alive-genome Jaccard 1.0;
   - equal genome counts with identical ordered reference lists;
   - equal iterations, alive count, stop reason, fold outcomes and no_match.
   Failures are listed per sample. The format, pool and query layers are reported apart as `parity_layers_equal`,
   because landing 2 changes them by design even at tol None.
4. M3's "more than 1,000 read pairs" set is taken from each build's own tie rule: stable sort on fid and descending
   weight, first row kept, the rule the cluster format and the objects use. It is reported as `big_build_*`. The
   format's own set is reported as `big_fmt_*` from `greedy_map.tsv`; under B1 it drops step-8 no-hit pairs by design.
   M2 keeps its declared rule (ties by target name, symmetric between the sides).
5. The guards, per layer:
   - **format against its own build:** the same genome set (alive = labelled = mapped); identical reference lists;
     member counts equal to the build's labels, over all fragments (format version 1) or over step-8 hit fragments
     only (B1, recorded as `fmt_count_basis_<side>`);
   - **pool against its format:** the same genome keys, reference lists, read-pair counts and contig counts;
   - **clearinghouse against its format:** the `export.json` stamp of `fragment_clusters.parquet` must equal the
     current file's sha256.
6. M6, old side: the numpy huge-page setting is read from each run's own `run_chain.sh` copy. The chain did not set
   `NUMPY_MADVISE_HUGEPAGE=0`, so the hint was on. Wall time, peak memory, user and system seconds come from the
   chain's `/usr/bin/time -v`. A new build without the field (R2_C_D2, built before the THP fix) reads "unrecorded".
   Wall time stays descriptive.
7. M5 additions:
   - **per-database read shares:** summed `Sequence_abundance` under `sylph -u` and genome counts, by the profile's
     `db` column if present, else by `Genome_file` (GTDB r232 path prefix, novel representatives path; anything else
     is "unclassified", never GTDB);
   - **sha256 equality** of contigs and reads from `export.json`;
   - **an independent recomputation of A1 for contigs**, from the new build's labels and `hits.npz` (step-8 no-hit
     contigs labelled to a MAG target with at least 500 alignment columns to it). It reports `a1_credited_n`,
     `a1_credited_still_queried` and `queries_gone_not_credited`, and `queries_gone_eq_a1` (old minus new queries
     equal the credited set). Before landing 2 the queries are unchanged, so `queries_gone_eq_a1` is false by
     construction and is read only for exports in format version 2.
8. M4 lists every genome whose pool outcome changed, as `old->new`. Each change is attributed to:
   - B1: the genome lost step-8 no-hit members in the format;
   - amendment 11: members on step-8 hit fragments moved between the builds;
   - both, or unexplained (listed).
9. A1 read-pair bar (Andrew, 12-16, in this session, after the placed-on-MAG table in
   `../production/placed_on_mag_evidence.json`): "i agree with your proposed 96% threshold, given the comparative
   table above". The bar is at least 80% of the pair aligned to the placed MAG at identity m/c ≥ 0.96. On the 27
   production samples it credits 186,652 of the 4,543,048 MAG-placed no-hit pairs (4.11%). Read-pair A1 lives in the
   pipeline (landing 2); this script does not recompute it.

### Note to item 7 (2026-12-17, 5:49 AM CST)

The contig A1 recomputation now takes the bar from format version 2's own record (`counts.a1` in the cluster
format's `summary.json`: `contig_min_cols`, `contig_min_identity`, `exclude_gate_reverted`) when it is present.
Without a record it uses 500 columns, no identity floor and no gate-reverted exclusion, which are landing 2's
defaults until Andrew answers the contig identity-floor question. With a floor, a contig counts only if its
summed matches m reach floor × summed columns c to the labelled MAG. With exclusion, a contig is dropped if step 6's
recruit gate reverted it from that same MAG (`recruit/contig_assignments.tsv`, status `GATE_REVERTED`, matched on
contig and MAG). New output columns: `a1_bar` (the bar used), `a1_counts_v2` (format version 2's record, verbatim),
`a1_placed`, `a1_passing_cols`, `a1_passing_floor` and `a1_gate_reverted_excluded`. The counting is this script's
own, so a mismatch with format version 2's counts is a finding, not a default. On R2_C_D2 the defaults give 1,484
contigs and a 0.95 floor gives 15, both equal to landing 2's numbers; 0 contigs are gate-reverted.
