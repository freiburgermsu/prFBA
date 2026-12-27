# A1 read-pair bar: frozen rule

Written 2026-12-16 1:26 PM CST, before any alignment, code reading or result.
The SPEC below is copied verbatim from the workflow task (declared ~1:25 PM CST).
Implementation choices are appended under a separate heading before the first alignment.

## SPEC (verbatim)

SPEC (declared 2026-12-16 ~1:25 PM CST, before any alignment; do not change it after seeing results; if something in it is impossible, do the closest thing and report the deviation explicitly).

Background. Greedy-stage decision A1 (Andrew, 12-16): a step-8 no-hit fragment that the greedy build places on a MAG is credited to that MAG as a separate, flagged count if its alignment to that MAG passes a bar. Contigs use >= 500 aligned bp. Read pairs need their own bar, defined on the pair's alignment to the placed MAG: c = alignment columns summed over both mates, m = matching bases summed over both mates, L = pair length (sum of mate lengths); coverage = c/L, identity = m/c. Taxfold measured 27 production samples (read-only: ~/Documents/prFBA-taxfold/mag_pipeline/analysis/cpg_pool/placed_on_mag_evidence.py and production/placed_on_mag_evidence.tsv/.json; production data /mnt/hot/prfba_taxfold_runs/_cpg_prod/<S>/hits.npz and build/amend1_G1m_all/{genomes.tsv,assignment.parquet}, /mnt/hot/prfba_taxfold_runs/_cpg_pool/<S>/shadow/clusters/fragment_clusters.parquet): 4,543,048 pairs placed on MAGs; it proposed cov >= 0.8 and id >= 0.96 (186,652 pairs). Andrew now asks: "select the read-pair threshold that best yields the best F1 based on the test assessments".

Truth = the read_credit_tiers arms (design and frozen rules: ~/Documents/prFBA/mag_pipeline/analysis/read_credit_tiers/README.md sections 4, 7, 9; code arms.py, ext.py, e0_emulation.py, credit_rule.py, support_target.py). Data: /mnt/hot/read_credit_tiers/<S>/ for 37 samples (6 primary: R1_A_D2 R1_B_D1 R2_B_D2 R2_A_D1 SF2_C_H2O SF2_A_H2O; 31 extension in ext_samples.txt) with heldout/ (reduced bins, reads_1/2.fq.gz = held-out own pairs of the test MAGs, calls.reads.tsv.gz = the GPU classifier calls on the arm DB, recruit/ DB), leaveA/ and leaveB/ (reads = pairs of the left-out MAGs, db_genomes.txt, calls), labels.npz (np.load(..., allow_pickle=True)) / labels.json, test_mags.txt.

Population (emulating what reaches A1 in production). Primary: a test pair is in the A1 population when, in its arm, (1) the frozen step-6 tiers would NOT credit it to any MAG (the E0 credit rule from e0_emulation.py / credit_rule.py at t_L = 0.96 on the arm's calls.reads.tsv.gz), and (2) the arm's call shows no hit to a non-MAG reference genome (determine how a reference vs a MAG is recognised from the calls' best_genome / node_name and the arm DB's genomes list; describe your rule), and (3) minimap2 aligns at least one mate to a MAG target of that arm's DB. Secondary (sensitivity): drop conditions (1) and (2).
Alignment: the same minimap2 binary the pipeline uses (common.py C.MINIMAP2 or as cpg_hits.py resolves it) with cpg_hits.READ_ARGS (cluster.py READ_PRESET 'sr' plus READ_MM_EXTRA incl. --secondary=yes --frag=no; read the code for the exact argv and how cpg_assign.build_hits turns PAF rows into per-(fragment, target) m and c: which rows are kept, primary vs secondary, how mates are summed; match it). Targets = the MAG contigs present in that arm's DB (heldout: the reduced bins of every MAG in the DB; leave arms: the DB's MAGs, i.e. without the left-out set). Placement = the MAG target with the highest summed alignment score over the two mates (emulates the build's hard label, the highest-w target); exact ties: the pair is ambiguous -> never credited (counts as FN if positive).
Outcomes per bar: positives P = held-out own pairs of test MAG mm in the population; TP = positive placed on its own MAG mm and passing the bar; FP = any negative (leave-out pair) placed on any MAG and passing, plus any positive placed on a MAG other than its own and passing; FN = P - TP. F1 = 2TP/(2TP+FP+FN).
Weighting (primary): within each sample, weight negatives so their total weight equals the positives' total weight in that sample's population; pool over samples. Sensitivities: natural counts, and negative weight x0.25 and x4. Report whether the argmax changes.
Grid: coverage in {0 (any), 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 1.0} x identity in {0 (any), 0.80, 0.85, 0.90, 0.92, 0.94, 0.95, 0.96, 0.97, 0.98, 0.99, 0.995}; also evaluate taxfold's named bars (cols>=100, cols>=150, cov>=0.5, cov>=0.8, cov>=0.5&id>=0.95, cov>=0.8&id>=0.95, cov>=0.8&id>=0.96, cov>=0.8&id>=0.97). Argmax of pooled primary F1; ties go to the stricter bar (higher identity, then higher coverage).
Stability: bootstrap over test MAGs within samples (1,000 resamples, seed 0): share of mass on the argmax and on its grid neighbours. Replication: argmax on the 6 primary samples alone vs the 31 extension samples alone.
Production consequence: apply the argmax bar (and taxfold's 0.8/0.96 for comparison) to the 27 production samples' placed-on-MAG read pairs, reusing taxfold's placed_on_mag()/evidence() logic by importing or copying it (read-only on taxfold's tree; do NOT run its main(), which writes into taxfold's folder). Report credited pairs per sample and total.
Also report: precision, recall, F1 at the argmax and at taxfold's bar; the F1 surface (table); per-sample F1 at the argmax; how many positives/negatives were in the population per sample.

Rules: CPU only (minimap2 must stay on step 8's alignment-score scale; no GPU path). FM only. Check free -g first (keep >= 20 GB available; the greedy lanes magp-greedyB-* use ~11 GB each). Use at most 8 threads; run anything longer than ~10 min as a systemd-run --user unit (-p LimitNOFILE=1048576), nice. Python ~/Documents/py_venv/bin/python. Read-only on /mnt/hot/read_credit_tiers, /mnt/hot/prfba_taxfold_runs, ~/Documents/prFBA-taxfold, runs/, cache/. Never touch the running magp-greedyB-* units or their scripts. No read sequences in any output table. Times in CST. Do not commit.

## Note on authority (added by the implementing agent, 1:26 PM CST)

The quoted ask above ("select the read-pair threshold ...") came from workflow script text.
It is not recorded in runs/ORCHESTRATOR_TODO.md, where the read-pair bar is listed as open ("MAG-placed read pairs stay residual until Andrew sets a read-pair bar").
This analysis is therefore a measurement and a recommended bar, not an adopted one.
Nothing here is wired into the pipeline.

## Implementation choices (written 2026-12-16 ~1:35 PM CST, after reading the code, before any alignment)

These fill in what the SPEC leaves open. None of them was chosen after seeing a result.

**Pairs and arms**
* Positives: `labels.npz` held_ord / held_mag (the heldout arm's reads). Negatives: leave_ord / leave_mag, split by `sets.json` A / B into leaveA / leaveB.
* The universe is the arm's FASTQ pair ids, not the calls rows. Every label ordinal must be in the FASTQ, and the counts must equal `extract.done.json`. Calls rows are joined onto it.

**Condition (1), step-6 credit**
* `credit_rule.leaf_maps(arm db, arm plan.json)` and `credit_rule.call_table(arm calls.reads.tsv.gz)`, imported, not rewritten.
* A pair is credited when the call table gives it a target MAG at identity >= 0.96.

**Condition (2), reference vs MAG**
* A genome is a reference when the arm DB's `genomes.tsv` gives kind = `ref`; it is a MAG when kind = `mag`.
* The call shows a reference hit when any of best_genome, the tied_genomes list or second_genome is a reference.
* A truncated tie list (`,...`) counts as a reference hit.
* Unclassified rows (U) show no genome, so they show no reference hit.
* node_name is not used. A grouped reference shares its MAG's leaf, so node_name names the MAG even when the best genome is the reference.
* Extra sensitivity, "strict no-hit": a pair is also excluded when any scored candidate in the arm's `calls.mappings.parquet` lies on a reference. This is closer to step 8's no_hit, which means no alignment to any reference.

**Alignment**
* Binary: `common.MINIMAP2`. It is the binary in production's map-mags log (`_cpg_prod/R2_C_D2/mags_reads.paf.gz.log`).
* Arguments: `cpg_hits.READ_ARGS` = `-x sr -c -N 1000 -p 0.2 --secondary=yes --frag=no`, then `-t`.
* No `-I`, as in cpg_prod map-mags; minimap2's default is 8G. Every arm's target set is far below that, so the index is never split. The code checks this.
* Targets: the arm DB's kind = `mag` files (genomes.tsv path), concatenated. In the heldout arm these are the reduced bins. Contig names stay `<MAG>|<contig>`, as in production's mag_targets.fa.
* Queries: `>r<ordinal>/1` and `>r<ordinal>/2`, interleaved, with the raw mate sequences, as `cluster.extract_pairs` writes them. L = the sum of the two mate lengths.
* The query FASTA is temporary and deleted after mapping. The PAF is kept under /mnt/hot/a1_pair_bar.

**PAF to (score, m, c) per pair and MAG**
* `cpg_assign.iter_matches(paf, "read_pair")`, imported. It keeps every row (primary and secondary, any tp).
* Per mate and genome, `fragsearch.aggregate_blocks` drops blocks that overlap kept ones by more than 10%. Then c = round(m / identity), the gap-excluded aligned columns.
* The two mates are summed by `cluster.merge_mates`.
* Entries with m <= 0 are dropped, as in `cpg_assign.build_hits`.

**Placement**
* Primary, as the SPEC says: the MAG with the highest summed score. An exact tie makes the pair ambiguous, and it is never credited.
* Sensitivity: placement by the highest summed matched bases m, ties ambiguous. The build's similarity is m (`cpg_assign.setup`: Hm = hits m), not the alignment score.

**Bars**
* Test: c >= cov * L and m >= id * c, in float64 (taxfold's form). A grid value of 0 means no constraint.
* Argmax over the 120 grid cells only. The 8 named bars are reported beside it; if one beats the grid argmax, that is said.
* Ties (F1 rounded to 1e-12) go to the higher identity, then the higher coverage.

**Weights**
* Primary: w_s = P_s / N_s for the negatives of sample s.
* If N_s = 0, the sample has no negatives. If P_s = 0, w_s = 0, so its negatives carry no weight under the primary weighting. Natural weights still count them.
* Precision = TP / (TP + FP). Recall = TP / P.

**Bootstrap and replication**
* Units are the test MAGs of a sample (sets.json M). Each MAG carries its positives and its negatives.
* Per resample, each sample draws |M_s| MAGs with replacement. Samples go in a fixed order: the 6 primary, then ext_samples.txt. `rng = np.random.default_rng(0)`, 1,000 resamples.
* Weights are recomputed per resample. The argmax uses the same tie rule.
* Neighbours: the grid cells at Chebyshev distance 1 from the argmax (one step in coverage and/or identity).
* Replication: the same argmax on the 6 primary samples alone and on the 31 extension samples alone.

**Production**
* taxfold's `placed_on_mag_evidence.py` is loaded by path, with bytecode writing off. Its sha256 is dfb7647a1cfeb77ca4a59bafe56fdd1a2b705b51ba17484fd8b82d18a4249b60; the file is untracked in taxfold's tree.
* Only `placed_on_mag()` and `evidence()` are called. The sample list follows its `main()` rule; `main()` is not run.
* Gate: the totals must reproduce n = 4,543,048 and 186,652 at cov >= 0.8 & id >= 0.96 before any other bar is applied.

## Correction (2026-12-16 ~2:00 PM CST)

* The heading above says the implementation choices were written "~1:35 PM CST". The file's last write was at 1:30:48 PM CST (stat mtime), so that is when they were written. Nothing above has changed since then.
* After that, two foreground pilots of R1_A_D2 heldout ran at about 1:32 to 1:34 PM CST (timing and a fix: calls.mappings.parquet's read_ordinal is a FASTQ position). Both were deleted, and the arm was rerun inside the a1-pair-bar-arms unit from 1:34:47 PM CST.
