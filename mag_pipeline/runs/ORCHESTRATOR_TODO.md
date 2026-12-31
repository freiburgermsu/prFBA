# Orchestrator checklist (mag_pipeline build, 2026-12-03 CST)

Running (1:55 PM CST):
- unit magp-refine-R2A_B_H2O (rule competitive, max_iter 5) -> runs/R2A_B_H2O/refine.log
- workflows: length study wf_6df17747-cc3 (W4), wave2 wf_bb4c118e-f10 (W3 planted + W5 recruit),
  core-verify wf_19f61de6-c46 (tests + review of my modules), wave3 wf_e9d69a4b-b56 (W6a refdb/fragments, W6b cluster)
- clone ready, NOT launched: runs/R2A_B_H2O.combined (combined-rule loop)

Before launching anything heavy:
- FM headroom: hold the combined-rule loop and checkm1-final until the agents' pilots are done.
- checkm1-final as a unit with -p MemoryMax=30G under /usr/bin/time -v (20 GB is an estimate);
  verify unchanged MAGs reproduce their baseline CheckM1 exactly (else 0 vs final is not like with like).

W3 (planted benchmark), before its full run / before freezing the default rule:
- report distinct recipient-donor PAIRS per relation class (not just contigs); if same-genus /
  same-family are thin, say so beside the criterion and lean on the panel arm for those classes
  (cross-sample donors only fair to alignment-only rules: no depth).
- report the criterion with and without R2A_B_H2O (three audit conditions were tuned on it:
  minority-anchor threshold, GUNC-fail gate, coherent-alternative clade).
- do not retune the QC gate on the pilot; W3's gate check at 50-70% completeness is the arbiter.

W5 (recruit) before accepting recruit/bins:
- split RECRUITED by winner type (MAG-contig leaf vs grouped reference);
- run qc.gate on recruit/bins vs final/bins per MAG (CheckM2+GUNC); if MAG-leaf recruits raise
  contamination, restrict FASTA additions to reference wins over regions the MAG does not already
  cover, or gate/revert per MAG like the loop.

Then: pipeline.py (end-to-end driver), README results, final report to the user.

## Pilot results (4:05 PM CST)
- competitive loop: done (runs/R2A_B_H2O, pre-fix code); KEEP 11->12, HQ 7->9; CheckM1 fixed-marker
  contamination median -2.1 (10 better, 0 worse of 18 changed); unchanged MAGs reproduce baseline.
- combined loop: done (runs/R2A_B_H2O.combined, pre-fix code); KEEP 11->14 (Bin.019, Bin.072_sub via
  GUNC flip only: CheckM1 contamination -0.5 / 0.0, circular); CheckM1 fixed-marker median -0.5.
- pre-fix code snapshot: runs/code_snapshot_prefix_2026-12-03/ (sha256 in SHA256SUMS).

## Core-verify triage (review/core_verify_2026-12-03.json: 8 confirmed majors, 3 refuted, 50 unverified minors)
Batch A (changes decisions; me, contig_audit.py; measure on iter0 PAFs first, one fix at a time):
- [11,24,44,58] cross-domain competitor ('' shared rank) treated as same-family: measure known-no-shared vs
  unknown among built MAGs' no-own rows; sentinel if unknowns exist; DESIGN 4.3.
- [26,12,17,52] parse_paf: clip matches (never > length); aln_frac definition (all vs kept) + 10% tolerance
  measured, chosen, dated in DESIGN 4.2; check recruit/fragsearch/cluster consistency.
- [45,46,14,28,34] cap: never CONVERGED with pending KEEP_CAPPED; list in unapplied (why=capped); prefix vs
  first-fit replayed both ways before choosing.
- [13,30,51] FLOOR status; [16,37] round evidence to 6 digits before decide; [15,29] evidence channels.
- [32,49] missing ref DNA: raise, not relabel abstained.
- remove each strict xfail marker in the same edit as its fix.
Then: rerun competitive + combined into new clone dirs (keep current two as pre-fix), CheckM1 final+fixed,
gunc_corroboration on newly flagged rows, recompute W3 planted pilot numbers before the full benchmark.
Batch B (no number changes; workflow on disjoint files after Batch A; accept only when the pinned test flips):
- runs/common hardening [0,1,2,3,4,5,6,7,8,9,53]; qc [18,19,20,21,22,33,47,48]; refs [10,42,43];
  refine [23,27,35,50]; provenance [36,38,54]; synth cache fallback [39]; audit/replay CLI params [41].
- DESIGN-only notes: own PAFs [25], QC input names [40], KEEP_SHORT/min_len [31], run settings home [36d].
Not now (report to user): Q-gate corroboration [59], refuted science majors [55,56,57], TNF length
normalisation [60] (one-sided TNF only if free: count REMOVE_COMP_COV with tnf_z <= -3).

## Batch A done (4:31 PM CST): contig_audit fixes 1-6 + refine (why=capped, invariant, report line, AUDIT_VERSION)
- iter0 attribution (both rules): rank 'none' flips 4 contigs to REMOVE_COMPETITOR (Bin.020 x3 Poseidonia,
  Bin.066_sub x1 SOKP01; GUNC puts all 4 outside the MAG clade); parse_paf V2 flips Bin.058 NODE_1458
  KEEP_AMBIGUOUS -> KEEP_OWN; prefix cap holds back 5 (competitive: Bin.054_sub x3, Bin.055 x2) / 6 (combined:
  + Bin.005 NODE_720) contigs; rounding, one-sided tnf_z: no change; no cap exemption, no FLOOR at iter0.
- reruns launched 4:32 PM CST: units magp-refine-v2 (runs/R2A_B_H2O.v2, competitive) and magp-refine-v2-combined
  (runs/R2A_B_H2O.v2.combined); each chains refine -> checkm1-final -> checkm1-fixed (8 threads, MemoryMax 30G).
- DO NOT edit core modules (refine, qc, contig_audit, common, runs, refs, synth) until both units finish:
  finalize and the checkm1 processes import them later (mixed-version results). Batch B waits.
- length study full run launched 4:27 PM CST: unit lenstudy-full (THREADS 12, MEM_CAP 45G), work/full.
- queued: recruit.aggregate_blocks + fragsearch.aggregate_blocks still use pairwise-sum overlap / unclipped
  matches (docstrings claim parity with contig_audit); recruit COMP_COV uses |tnf_z| (two-sided). After wave2/3.

## Batch B launched 4:49 PM CST in staging copies (workflow wf_7d878aad-7af)
- staging: scratchpad/batchB/{A,B,C}/prFBA (code copies; runs/, cache/, top-level prFBA entries are symlinks);
  baseline copies + BASELINE_SHA256SUMS of the owned files in scratchpad/batchB/.
- A = runs/common/refs [0-10,38,42,43,53,54]; B = qc/synth/refine [18-23,27,33,35,36ac,39,47,48,50];
  C = contig_audit CLI params + audit.json stamps [41,36b,54b].
- MERGE only after both v2 units finish: check the live files still match BASELINE_SHA256SUMS, copy each
  group's owned files in, add `init --reset` (synth.py init CLI -> runs.init_run(reset=)), apply the
  groups' cross_group_requests and design_notes, run the full suite in the live tree.
- DESIGN-only notes done 4:50 PM CST: [40] QC inputs keep original ids (DESIGN 2), [36d] refine settings
  live in refine_state.json (DESIGN 2 layout), [31] KEEP_SHORT / min_len before any channel (DESIGN 4.4).
- comparison script ready: tools/compare_runs.py (label=run_dir ...; pairs in order for the contig diff).
- pipeline.py review + the post-wave queue (aggregate_blocks parity, recruit two-sided tnf_z, fragments
  deciding L*, _classify labels, cluster block_len docs) run after wave2/wave3 finish.

## Wave2 done (5:00 PM CST): W3 planted + W5 recruit fixed (test_planted 34, test_recruit 30 pass)
- decided + DESIGN-noted (5:05 PM CST): W5 evidence rule (aln_frac excl. inserted bases, identity 1-de over
  the union; call_evidence.tsv; head parquet) -> DESIGN 7; recruit COMP_COV tnf_z one-sided (code + test;
  0 pilot contigs affected) -> DESIGN 7; W3 dose rule nested_band_to_target + panel scope `sample` deciding
  + criterion without R2A_B_H2O -> DESIGN 6; full_run.sh evidence/score stages now run both scopes and the
  without-R2A_B_H2O score (score_sample/criterion.json feeds checkm2_subset).
- W3b launched 5:08 PM CST (wf_c2b992bd-cc1): panel-arm driver (step1/GUNC/audit/score), gate freshness key,
  pilot, full-run plan.
- after the Batch B merge: rerun test_planted, `run_planted search --redo` + `sample-step1` (step-1 records
  are keyed by FASTA sha only); check unmapped_hits 'reason'->'match_type' consumers in validation/planted.
- pipeline.py: `--args recruit=--reads-max-pairs N` writes read_assignments.head<N>.parquet, so cluster
  finds no canonical parquet -> fix the driver/README after wave3 (cluster CLI may change).
- recruit open: Bin.055 +1.03 Mbp on 0.68 Mbp -> check first in recruit-qc; R2_restored_H2O lacks its
  unassembled mask (reads stage fails there); CLUSTER_CREDIT only toy-tested.
- planted full run, early stages launched 5:10 PM CST: unit planted-full-early (step1 -> chimeras -> search ->
  gunc; 12 threads, MemoryMax 40G) from code snapshot runs/code_snapshots/planted_early_2026-12-03
  (full_run.sh now honours PLANTED_ROOT); outputs in validation/planted/work. Evidence/score after the
  Batch B merge (evidence is keyed on contig_audit.py + qc.py sha, PAFs cached).
- 5:50 PM CST: planted-full-early failed at `search`: skani 0.3.2 builds its full marker index (~38 GB, ~5 min)
  above 50 query files, not 100 (measured: 50 none, 51 index). step1 + chimeras done (3 samples with 52-60 bins
  hit 37.8 GB under MemoryMax 40G). Fixed run_planted.MAX_SEARCH_QUERIES = 50 (+ docs, test); relaunched
  search -> gunc 5:52 PM CST as unit planted-full-early2 (snapshot planted_early2_2026-12-03).
- PRODUCTION BUG to fix after the Batch B merge: synth.skani_search runs ONE mag_skani_hits call over all MAGs,
  so a sample with > 50 MAGs builds the full index (38 GB) inside refine (MemoryMax 30G, EXPECT_GB 15) ->
  chunk into <= 50-MAG calls and merge the hits JSON (same path), with a test; tell W3b (panel_run uses
  RP.MAX_SEARCH_QUERIES as its chunk: now 50).

## 6:20 PM CST: length study done, cluster rule re-choice (W6c) launched
- lenstudy-full finished 5:50 PM CST: deciding L* (excl_v4, common set) E1 150 (censored: ladder floor, all
  8 variants), E2 2000 (primary 1000 has excl_v4 n=8). Resolve rate binds, not length; population view below V4
  at every L. DESIGN 8.3 notes added (result + reads decision: reads stay out of step 7 on the engine ground,
  read arm queued, user's call).
- pilot diagnostics (not for choosing): 100% of informative read pairs have best_id >= 0.80 (step 7 would take
  them all); confusable groups share nearest references (g1,g2,g3,g8; g5 2/3; g6,g7 only at AF<=3%; g4 distinct)
  -> C4 cannot pass by construction -> A7 makes C4 non-gating (disclosed: pilot2 prompted it).
- DESIGN 9 notes added: W6b notes (cap, k0=0, tiers, imports, A1-A6, -N 50 residual, tiers) + why the k rule
  is re-chosen + confusable organisms.
- W6c workflow wf_8809fb01-fd3 (task w0dwq5s4z): A1 cluster.py rules (genome, nbhd-pre-90/85/80,
  nbhd-post-85, cohit, refset; ani stage; W6a partial-build + progress fixes) -> A2 tune designs (3 x 6 Gbp,
  300k pairs), sim tune / tune-select, TUNING.md (pre-declared selection), README A7, CRITERION v3, run_tune_fm.sh;
  B fragments deciding L* + reads-gate text + _classify + fragsearch docstring + read_arm.py; C pipeline.py
  (--skip-reads, reads-max-pairs, provenance). Baseline copies: scratchpad/w6c_baseline (+ w6c_BASELINE_SHA256SUMS).
- then: launch run_tune_fm.sh (FM, ~1 h), tune-select, set DEFAULT_RULE, fill A7 placeholder, preregister,
  full cluster_sim on poplar; launch run_read_arm_fm.sh (FM ~1.3 h, 35 GB) when FM has room.
- v2 removal totals checked (6:20 PM CST): 1477 / 1468 vs prefix 1469 / 1459 (close; Batch A's few flips).
- 6:35 PM CST planted-full-early2 FAILED at search's dose-0 check: 86 of 336 dose-0 skani records differ from
  their recipients'. 80 are in the three samples with > 50 bins (R2A_C_D2, R2_C_D1, R2_restored_C_black):
  their sample step 1 ran ONE skani call (> 50 queries -> full marker index), the chimeras ran in <= 50 chunks
  (no index); the no-index mode finds extra very-low-AF hits (AF 0.02-0.05%, e.g. ANI 100 at AF 0.03%):
  chimera_superset 62, other 18. 6 are order-only at exact ANI ties (R2A_B_H2O 2, R2_B_D1 1, R2_C_D2 3).
  Selection uses the exact-tie union (ANI_KNOBS), so tie order should not change selections.
  FIX after the Batch B merge + W3b: (1) synth.skani_search chunks <= 50 MAGs per call and merges the hits JSON,
  canonical order per MAG (-ANI, -AF_query, -AF_ref, gid) [production: > 50-MAG samples otherwise run in index
  mode inside refine]; (2) planted: same canonical order in the chimera path and in check_dose0_records;
  (3) rerun sample-step1 for all samples (chunked), then search (chimera records keyed by FASTA sha are reused),
  then gunc -> evidence -> score. Chimera searches themselves are already in the no-index mode.
- 6:39 PM CST v2 units done (refine + checkm1-final + checkm1-fixed, both success). runs/COMPARE_prefix_vs_v2.md:
  v2-competitive KEEP 11->12, HQ 7->9, 1477 contigs / 4.17 Mbp; CheckM1 fixed-marker contamination median -2.12
  (10 better, 0 worse of 18; final set -2.10) = prefix; contig diffs: +9 (Bin.055 5, Bin.020 3 Poseidonia,
  Bin.066_sub 1 SOKP01), -1 (Bin.054_sub, cap). v2-combined KEEP 11->15 (prefix 14): Bin.005 MAX_ITER, 7 contigs
  0.12 Mbp, KEEP flip with CheckM2/CheckM1 contamination unchanged (GUNC-circular, like Bin.019 / Bin.072_sub);
  CheckM1 fixed median -0.47 (8 better, 0 worse of 19; final set -0.51).
  Bin.005 (v2-combined): 231 kb, 17 contigs, CheckM2 30.3% / 0.01; peeled one contig per iteration (TAXONOMY x4,
  COMPETITOR x2, COMP_COV x2) to 10 contigs / 115 kb; CheckM2 switched specific -> general at iteration 2 and
  completeness ROSE 28 -> 51% (model-switch artefact), GUNC flipped pass at iteration 4 -> KEEP; the gate accepted
  each step because completeness did not drop. Report: combined-rule KEEP gains are artefacts (GUNC-circular +
  CheckM2 model switch on a tiny bin); CheckM1 fixed contamination +0.0. Gate caveat for the user (not now [59]).
- 7:50 PM CST poplar pre-staging STOPPED: FM -> poplar upload runs at ~1-1.5 MB/s (rsync 6.5 GB in 83 min; scp of
  50 MB took 96 s while rsync ran), so the 42 GB REFDB copy would take ~8-9 h and starves other sessions' transfers.
  6.5 GB sit in poplar:/scratch1/afreiburger/magp_refdb/refdb (rsync resumes incrementally; list in
  runs/poplar_prestage/). Consequence: cluster_sim tuning + full validation run on FM (run_full_fm.sh, MemoryMax 48G,
  needs 88 GB available); production step-8 read mapping (13.8M pairs x 41.9 Gbp REFDB) is too big for FM
  tonight -> run the production cluster stage on a read subsample (--max-read-pairs) and say so.

## 7:58 PM CST: Batch B agents hung; continuation launched; planted + DESIGN edits
- Batch B (wf_7d878aad-7af, task www9rlfgk) STOPPED 7:57 PM CST: three of its agents hung on a turn that sent several
  Edits to one file at once (fix B 7:09 PM, repair C 7:34 PM, repair A 7:52 PM CST); no edit of those turns was
  applied (staging copies checked: B's qc.py 6:04 PM, C as after fix, A as after fix). The same kind of turn kept
  working in W6c and W3b, so the hang is specific to that run. Results kept: fix A, fix C, reviews A and C
  (scratchpad/batchB_partial_results.json; resume inputs scratchpad/batchB/resume_inputs/{A,C}.json).
- Continuation wf_12fa39ed-654 (task woe73986w, script workflows/scripts/magp-batchB2.js): fix B (resume: items
  18/33/47, 19-23, 27, 35, 36ac, 39, 50 done; 48's tests written, qc.py untouched) -> 2 reviews -> repair B;
  repair C and repair A from scratch with the stored reviews. Tool rule: one Edit per file per turn.
- Merge after it ends, as planned (BASELINE_SHA256SUMS check, owned files, init --reset, cross-group requests:
  refine --param validation (contig_audit.parse_params), qc._gunc_table/_contig_files kept (contig_audit
  gunc_files), planted evidence re-key (plib.audit_code hashes contig_audit.py + qc.py: rerun evidence),
  unmapped_hits 'reason' -> 'match_type' (fragments.translate_skani fallback; refs alias), fragments TIE_BAND,
  refine STATE = RU.RUN_STATE, in-place writers list (pipeline.py, fragments.py, fragsearch.py, refine.py,
  plib.py, cluster_sim/sim.py ...)).
- planted (orchestrator, 7:55 PM CST): run_planted._hit_sig compares hits in canonical order (-ANI, -AF_query,
  -AF_ref, gid) [exact-ANI tie order carries no information]; '<= 100 per call' texts -> MAX_SEARCH_QUERIES; the
  docstring no longer says the index leaves hits unchanged; score_planted beside text: 'each regime audits each
  dose-0 MAG once per class'. New test test_dose0_check_ignores_hit_order_at_exact_ties_only (fails on the old
  signature, passes now). Still to do: synth.skani_search chunking + canonical order (after the merge), then
  sample-step1 for all samples, search --redo (all chimeras, ~40 min: one code version for every record), gunc,
  evidence, score.
- DESIGN 6: two dated decisions added (donor regimes of the panel arm; skani mode + canonical order of every
  step-1 search).
- 8:00 PM CST unit planted-panel-early (snapshot panel_early_2026-12-03, MemoryMax 32G, 12 threads): panel ->
  panel-search -> panel-gunc -> panel-refs (none depends on the Batch B code; panel-evidence/score/gate/beside
  after the merge).
- 8:03 PM CST unit planted-gunc-full (same snapshot, MemoryMax 24G, 12 threads): real-chimera `gunc` stage for all
  13 samples (keyed by chimera FASTA sha; chimera pairs come from GTDB-Tk lineages, not from step 1, so the
  coming sample-step1 rerun does not touch them).
- 8:02 PM CST checked (read-only): 450 sample step-1 records (116 with exact-ANI ties) x 3 random tie orders ->
  0 selection changes; the 6 order-only dose-0 records have identical selections. Canonical order is safe.
  Draft for after the merge: scratchpad/synth_patch/skani_search.py (chunked calls <= 50, canonical_record,
  full-index log check, skani_calls.json; single call keeps the old layout).
- 8:12 PM CST W6c fix B done (fragments deciding-rule refusal, read_arm verdict row declared + like_for_like,
  mid_occ caveat, launcher guards; test_read_arm 13, test_fragments 31 pass). Decision 8:15 PM CST: the read
  arm's verdict stays on the all-pairs row (pre-declared); first-3-pairs row reported beside it (DESIGN 8.3).
- 8:15 PM CST unit lenstudy-readarm launched from snapshot readarm_2026-12-03 (MemoryMax 44G, 12 threads,
  niceness 19; ~0.6-1.3 h). DESIGN 8.3 (floors, outcome codes, read arm) and 7 (driver head-subsample
  refusal) updated from W6c-B/C. DESIGN 9 rule text waits for W6c-A's fix round.
- W6c-B leftovers: README (length_study ~line 140) and run_full_fm.sh header say nice 10 but units run at 19
  (A2 owns run_full_fm.sh: fix after W6c); old pilot2/pilot_regress/prereg_check records carry the old
  fragsearch.py sha (superseded; prepare the full cluster_sim design only now).

## 8:35 PM CST: W6c-A2 done (reviews running); Batch B2 repair A + C done; tuning gate amendment
- W6c-A2 (tuning harness) returned 8:22 PM CST: TUNING.md (frozen 7:54 PM CST at the first plan-only prepare),
  tune.py, run_tune_fm.sh (DESIGNS=/UNIT= env: can run one design per unit), sim tune/tune-select/preregister.
  Harness pilot (never an input) chose refset; every nbhd/cohit rule failed the UNPAIRED pooled-C1 gate.
- DECISION (orchestrator, ~8:30 PM CST, before any real tune design ran): Amendment 1 of TUNING.md = the C1
  gate is PAIRED over the sources both the rule and genome answer (mean cell_r - cell_genome >= -0.02).
  Recomputed on the harness pilot: identical eligibility (nbhd -0.0226, cohit -0.0361 paired) -> outcome-
  neutral there. Draft: scratchpad/tune_amend/{PLAN.md,TUNING_section8.md}. Apply AFTER W6c fix A ends and
  BEFORE run_tune_fm.sh (prepare stamps TUNING.md's sha; check_inputs refuses a design prepared under another).
- Tuning run plan: three units (DESIGNS=1/2/3, UNIT=magp-clustersim-tune1/2/3), staggered so the ~31 GB map
  phases do not overlap; tune stage CPU-bound 2-4 GB (est. 1-4 h per design). Freeze cluster.py, sim.py,
  score.py, scorer.py, tune.py, TUNING.md from launch to tune-select.
- Batch B2: repair C done (contig_audit sha c6899b32...; 671 pass in staging), repair A done (runs.py: reset
  replaces iter0, staged init, later-stage refusal, source-inside-deletion refusal; 690 pass in staging).
  Fix B (resume) -> reviews -> repair B still running.
- Cross-group fragments.py edits applied in the live tree (8:33 PM CST): translate_skani writes match_type
  (fallback to reason), best_hit_unmapped uses round(gap, 6) > TIE_BAND; test_fragments e2f boundary case
  (31 pass). After the merge: assert fragments.TIE_BAND == refs.TIE_BAND (refs gains TIE_BAND in group A).
- Not-now hygiene (defer; sim.py and fragsearch.py are frozen/bound for cluster_sim): in-place writers list
  from repair A (pipeline.py:192/:210, fragments.py:1019, fragsearch.py:328/:335, refine.py:977-986,
  plib.py:285/:328, sim.py:456-464, gunc_rescore.py:37).

## 10:20 PM CST: reviews in, fixes running; Amendment 1 wording settled

- W6c review A1 (done 9:05 PM CST): no major; minor 1 cluster.py ani stage runs skani before the
  cluster-stage parameter check; minor 2 = A2 minor 1 (results.json `code` equality across
  designs). Fix A running since 9:04 PM CST (agent a9c9ad6aecd01e3a0).
- Batch B2 reviews B:correctness (3 minors: k=0 QC restage, refine --param validation, step1.json
  acc_map/taxonomy stamps) and B:contract (no defect; 129 gate decisions replayed, 0 flips).
  Repair B running since 9:05 PM CST (agent aae503a0961f102ec). Staging B already has the
  acc_map/taxonomy stamps (synth.py:322-323).
- BASELINE_SHA256SUMS lists runs common refs qc synth refine contig_audit __main__ DESIGN and the
  four test files; NOT fragments.py/test_fragments.py. Live listed files == baseline (checked).
- Amendment 1: advisor reconcile with review A2 minor 3 -> apply, as a dated deviation from the
  7:54 PM CST freeze, prompted by the harness pilot (exception to section 5), numbers disclosed
  (nbhd-pre-90/80 gap -0.0454 -> -0.0226, 0.0026 below the line), paired choice governs,
  unpaired reported. Draft: scratchpad/tune_amend/TUNING_section8.md. Apply only after fix A
  returns; diff fix A's tune.py/TUNING.md against the drafts' base; after applying, rerun the
  amended apply_rule on work/tune_pilot/tune/results.json and confirm the section-8 numbers.
- DESIGN 9: confusable-groups bullet replaced (A2 text a); A7 note and skani-screen note added.
  Still to add: (c) rule-tuning bullet in paired form, after Amendment 1 lands.
- REPORT: Amendment 1 bullet rewritten (deviation, prompted by pilot, numbers).
- Post-merge integration items: synth `init --reset` (+ runs.py refusal names it); refine
  --param via contig_audit.parse_params/check_params, `want` from the validated dict, STATE =
  RU.RUN_STATE; fragments imports refs.TIE_BAND (or equality test) + _quarantine_unreadable
  docstring; standin.compare ignores audit_status fields; README line 83 qc_input_stamp.json;
  then `refine --report-only` on runs/R2A_B_H2O.v2 before the production recruit (final/ gains
  audit_status; recruit stamps final/selection.json).
- planted-gunc-full: 12 of 13 samples re-scored by 10:08 PM CST; R2_restored_C_black running.
- Correction: my chat status lines between 9:00 and 10:15 PM CST carried guessed times; check
  `date` before stating a time.

## 10:52 PM CST: Batch B merged; W6c done; Amendment 1 applied; integration pass running

- Batch B merged into the live tree 10:26:29 PM CST (backup scratchpad/pre_merge_backup);
  full live suite 910 passed, 3 skipped (10:28 PM CST).
- Integration workflow wf_d3a40834-cae (task w85tq87w9): I1 refine --param via
  contig_audit.parse_params + STATE; I2 synth init --reset + skani <=50-MAG chunks + canonical
  order; I3 fragments TIE_BAND from refs + docstring; I4 standin.compare ignores audit_status +
  README; then R1/R2 reviews + I5 DESIGN notes, repairs, verify. Pre-integration copies:
  scratchpad/pre_integration/.
- W6c complete (fix A: rule switch refused before skani; --redo ani forces skani; source
  digests after crash; code freeze: prepare stamps tune.py, sim tune records CODE_KEYS code,
  tune-select requires equal code across designs and to current files; prereg binds it).
- Amendment 1 applied from 10:44 PM CST: tune.py d56fbed9..., TUNING.md 6b00223e... (header
  deviation clause, 4 step 2a/3, decision bullets, 7, new 8 incl. the W6c-A input refusals),
  README section 2 sentence + section 5 paragraph + section 8 hash row (section 2 now
  502fd6f5424c3462), test appended (33 passed, 1 skipped; mutation check fails as intended),
  DESIGN 9 'Rule tuning' + 'W6c-A review fixes' bullets. Pilot numbers reproduced by the
  amended apply_rule (refset under both gates). Review workflow wf_e21d6a2e-5ff (task
  wgfmi78xp) running.
- run_tune_fm.sh patched (PRFBA overridable; inner script per unit; serial maps, background
  tunes, memory wait, MemoryMax 45G). Pre-patch copy:
  scratchpad/tune_amend/run_tune_fm.sh.before_launcher_patch. Dry run OK.
- Launch plan: after the integration pass + amendment review are clean: snapshot
  tools/code_snapshot.sh tune_2026-12-03; launch with
  PRFBA=<snapshot>/prFBA WORKROOT=<live cluster_sim>/work bash <snapshot>/.../run_tune_fm.sh.
  Freeze cluster.py (except DEFAULT_RULE), sim.py, score.py, length_study/scorer.py, tune.py,
  TUNING.md in the live tree until the sign-off.
- planted-gunc-full finished 10:25:30 PM CST (13/13 samples). Next planted stages after the
  integration pass (step1 for >50-bin samples with chunked skani; re-apply for the rest;
  evidence; score; panel; checkm2 subset).
- Production: refine --report-only on runs/R2A_B_H2O.v2 (audit_status), then driver --adopt
  recruit -> recruit-qc -> fragments -> cluster (genome, provisional; rerun after the decision).

## 12:07 AM CST (2026-12-04): agent hang, relaunches, two snapshots

- Write/Edit HANG in workflow agents since about 11:07 PM CST (2026-12-03): R1, R2, I5 (integration)
  and the Amendment 1 implementation reviewer each stalled ~50 min on ONE Write/Edit that never
  ran (files absent; DESIGN.md untouched since 10:49 PM CST). Bash writes kept working (the
  integrity reviewer finished 11:17 PM CST). My own Write/Edit work. Workaround in every new
  prompt: no Write/Edit/NotebookEdit; heredocs + python patch scripts with exactly-once asserts.
- Amendment 1 integrity review: no major; 8 minor + 3 nit (scratchpad/amend_review_integrity.json):
  s8 'does not see' overstated, s8 understates (8:27 PM recompute, pilot C3: nbhd-pre-80 0.948
  would win had it passed, A2's objection unrecorded), governance sentence, README s2 A7 note /
  heading / header, tune.py docstring stale, README s3 'TUNING.md unchanged', s8 timeline,
  test count 34, nits (never-an-input, C1_GATE in s4 constants, REPORT PENDING).
- Relaunched: integration wf_d3a40834-cae resumed (task w3hr95sls; I1-I4 cached; review/repair/
  verify prompts carry the tool workaround). New wf_997aa679-ed2 (task wky3n4ix0): implementation
  review rerun (resolve its predecessor's 28 C2-knife-edge text-vs-code mismatches) -> fix owner
  (TUNING.md dated 'Review edits' bullet in s8, tune.py docstring, cluster_sim README + s8 hash row)
  -> accuracy + mechanics verifiers, up to 2 repair rounds. Pre-fix copies: scratchpad/amend_fix/pre.
  DESIGN 9 and REPORT proposals come back to me (apply after I5 finishes DESIGN.md).
- Plan change: TWO snapshots. tune_2026-12-04 as soon as the amendment fix is verified (tuning
  code does not depend on the integration files); prod_2026-12-04 after the integration pass
  (planted chain + production steps 6-7, runs/prod_v2_steps6to7.sh: checkm1-fixed reruns because
  the driver cannot adopt it, and its finalize refreshes final/ = the report-only step).
- Done meanwhile: length_study README + run_full_fm.sh niceness 19 wording; recruit_holdout README
  note on standin.compare's new keys (I4's cross request).

## 1:28 AM CST (2026-12-04): planted guard done; pre-launch review running

- R2 minor (b) DONE: validation/planted/run_planted.py gains indexed_search_logs(skani_dir) and a
  guard in sample_step1 (before anything is written): a stored step-1 search whose log (iter0/skani
  or iter0/skani/c<NNN>) carries skani's full-index line is refused, naming the remedy.
  tests/test_planted.py +2 tests: 55 passed (1:23 AM CST); mutant with the guard disabled fails the
  sample_step1 test. Read-only scan of the 13 samples: the guard fires on exactly R2A_C_D2 (52 bins),
  R2_C_D1 (60) and R2_restored_C_black (53), postmerge_chain.sh's FRESH set, which it moves aside
  first; the pilot run (--from-run for R2A_B_H2O) and the other 10 are clean.
- Pre-launch review wf_0522a0d7-6c2 (task wr0zdxuj3; read-only): planted guard + chain, production
  6-7 launcher (memory vs measured peaks, adopt plan), FM capacity for the three units.
- Amendment fix wf_997aa679-ed2: mechanics r1 PASS (1:25 AM CST): tune.py docstring-only, 33 passed
  + 1 skipped, README s1 1bc723fb / s2 22be7da3, plan-only prepare stamps TUNING.md 59ae3477 and
  tune.py 0e0d1a17; 4 nits (s4 omits REFERENCE=genome and DETERMINISTIC=(refset,); review-edit
  bullet omits the README header; 'review' vs 'reviews'; README s2 wording, hashed: leave).
  FROZEN_SHA256SUMS_0005.txt is stale for tune.py/TUNING.md/README.md by design: write a new list
  at the snapshot. Accuracy r1 still running.
- I5 cross requests decided: pipeline.py run_stage and fragments progress log in_place=True (apply
  with tests after the integration verify); fragsearch.py NOT edited (its sha256 is bound into the
  cluster calibration: cluster.py fragsearch_sha256); refs 'reason' alias kept; synth stage label
  skipped; contig_audit.py comment not edited (plib.AUDIT_CODE). R2A_B_H2O.v2 holds only skani
  query symlinks (60), no symlinked logs: the in_place hygiene does not change the production run.
- Ready: scratchpad/amend_fix/apply/apply_proposals.py (dry run OK: DESIGN 5 + REPORT 1
  replacements; refuses unless TUNING.md/tune.py still have the cited shas).

## 1:55 AM CST (2026-12-04): FM capacity review (wf_0522a0d7-6c2, 'capacity'): go with stagger

- Measured: FM 152-161 GiB available, load 22-28 (others ~17 cores: codif lanes ~11, wetland kbsteal
  MEGAHIT 4.5-14.6, GROW 1); codif lanes hold 42 GiB in swap (swap 44.5/60 used). Peaks of ours:
  4-Gbp -I map 35.0-39.3 GiB RSS (lenstudy map-e1 / read_arm), above run_tune_fm's 31 GB model;
  planted stages <= 13 GiB (gunc 8.9 GiB, 2h22m at 16 thr); checkm1-fixed 0.3, recruit pilot 1.8 (100k
  pairs; full pool 27.08M pairs unmeasured), fragments E1 ~35 / E2 skani 36 GiB RSS (mostly mmap).
- PLAN: (a) tuning now, TUNE_GB=8 (MemoryMax 53G, launch needs 93 GiB), THREADS 8 (pre-registered);
  (b) planted chain now, PLANTED_THREADS=10, + -p MemorySwapMax=0 -p CPUWeight=50; (c) production in
  two parts: c1 = --until recruit-qc now (THREADS 8, 48G); c2 = fragments only after tune3's map
  ("tune3: tune started in the background" in work/tune_fm.log) and MemAvailable >= 80 GiB
  (pipeline EXPECT_GB fragments=None: no driver wait, fragments' own guard fails fast).
  CPUWeight=50 on all (nice does not lower a unit's share vs other units; tuning launcher is frozen:
  `systemctl --user set-property --runtime magp-clustersim-tune CPUWeight=50` after launch).
  Keep projected load <= ~60 (GPU-capped GROW worker; crash diagnosis 12-03).
- Not done: asking the wetland session to hold FM steals (its steal.py starts a 70 GB MEGAHIT at
  >= 60 GiB available once SRR21679863 is collected): a cross-campaign priority call for the user.
  Check its events.log for a new 'START ... on fm' before c2.

## 2:07 AM CST (2026-12-04): in_place follow-ups applied live

- scratchpad/inplace_fix/patches/inplace_patch.py applied to the live tree at 2:06:53 AM CST
  (pre-apply copies: scratchpad/followups/pre_live/): pipeline.run_stage checks its append-mode
  stage log with in_place=True before it makes logs/; fragments._append_progress checks the
  progress log in place. 3 new tests (test_pipeline 2, test_fragments 1), each failing on the old
  code for the expected reason. I5's pilot gate (test_contig_audit: PILOT_AUDIT_ITER0 =
  runs/R2A_B_H2O.v2/iter0, skip unless audit_version matches) applied with patch -p1.
- Targeted 266 passed (2:07:02 AM CST); whole suite (excluding test_cluster*) 872 passed, 0 skipped
  (2:07:31 AM CST). Snapshots taken after this carry the fixes (prod_2026-12-04 not taken yet).

## 2:13 AM CST (2026-12-04): production part 1 launched (magp-prod-v2)

- Prod pre-launch review (wf_0522a0d7-6c2, agent a5b8e3f9ac8891f1d): go-with-fixes. Done: launcher
  now stops (exit 3) when recruit/qc/gate.json reverts any MAG (fragments/cluster read final/bins
  + ungated recruit/bins and drop RECRUITED contigs: a revert needs a code decision before step 7);
  UNTIL knob (recruit-qc default | fragments); launched a copy kept in the snapshot's top dir;
  --setenv MAGP_GTDB_SKANI_DB (E2 key tree-independent) and GIT_OPTIONAL_LOCKS=0; header updated.
  Old launcher: scratchpad/followups/prod_v2_steps6to7.sh.pre_gate; new 074e2f1a.
- Snapshot runs/code_snapshots/prod_2026-12-04 (2:12 AM CST): every .py equals live; vs the
  reviewed hashes only pipeline.py (9483c5f5) and fragments.py (5152518d) differ (the 2:06 AM
  in_place fixes). From the snapshot: test_pipeline + test_fragments + test_core_io 295 passed;
  dry run (--until recruit-qc --threads 8) = refine/checkm1-final adopted, checkm1-fixed, recruit
  --reads, recruit-qc; no writes.
- Launched 2:13:47 AM CST: systemd-run --user --unit magp-prod-v2 --collect -p LimitNOFILE=1048576
  -p MemoryMax=48G -p MemorySwapMax=0 -p CPUWeight=50 --nice=10 SNAP=<snap>/prFBA THREADS=8
  UNTIL=recruit-qc MAGP_GTDB_SKANI_DB=.../skani_gtdb_r226-v0.3 GIT_OPTIONAL_LOCKS=0
  bash <snap>/prod_v2_steps6to7.sh. FM then: 150 GiB available, load 26.
- Part 2 (magp-prod-v2-frag, UNTIL=fragments, SAME snapshot and copy) after tune3's map has
  started and MemAvailable >= 80 GiB; check gate.json (the unit exits 3 on a revert) and the
  wetland steal (MicrobiomeNotebooks/wetland/reasm1k/kbase/steal.log; fm max_mine 3,
  70 GB, min_avail_gb 60) first. Keep the prod snapshot until steps 7-9 are done.
- Open from the review, not done: EXPECT_GB['fragments'] = 38 (driver wait) and OUTPUTS['recruit']
  listing read_assignments.parquet when reads are used (code changes; report as not-now).

## 2:15 AM CST (2026-12-04): docs_patch2 applied (DESIGN 9d4529d9 -> 71465bb0, README f21d7564 -> eff41f6a)

- DESIGN 2: in-place writers bullet (what is fixed, what stays open on purpose), init item 1 names
  I2r's remedy, deletion sentence narrowed to outputs/leftovers (own temp names removed directly);
  4.4 precedence reworded (shortcuts > --param > --params-json); 6: best_af_ref 0.48 -> 0.64 in the
  canonical-order note, top-tie wording (Bin.019_sub: an AF-failing hit shares the top ANI).
  README: skani_calls.json / c<NNN>/ / canonical-order layout line.
- HELD for the planted canonical-on-read pass (wf_589ef03e-4fb): DESIGN 6 'Stored runs are not
  re-searched...' bullet, the 'Competitors: 1 of 562' bullet (planted reach: 160 R2_B_D1
  chimeras' sample-scope panel), and the 'Open:' bullet (docs_patch1 item 3, to be revised).
  Pre copies: scratchpad/followups/{DESIGN,README}.md.pre_docs2.*

## 2:16 AM CST (2026-12-04): stale finals refreshed (refine --report-only, prod_2026-12-04 snapshot)

- R2A_B_H2O, R2A_B_H2O.combined, R2A_B_H2O.v2.combined (pre copies without bins + bins sha256:
  scratchpad/finals_refresh/<run>/before/). final/bins byte-identical in all three; qc/ untouched.
  * R2A_B_H2O: audit_status concoct.bin.031_sub IDENTITY_CONFLICT, metabat2.bin.023_sub
    MINORITY_ANCHOR (manifest + selection, with flags); _meta.code added; REPORT gains 'Flagged
    contigs still in the final MAGs: gate_rejected 129' (capped 0).
  * .combined: audit_status on 4 (Bin.055 + concoct.bin.031_sub IDENTITY_CONFLICT; Bin.019 +
    metabat2.bin.023_sub MINORITY_ANCHOR); REPORT line 'gate_rejected 140, capped 2';
    unapplied_removals.tsv gains 2 KEEP_CAPPED rows (Bin.005 NODE_303 37,502 bp, NODE_783
    21,638 bp; cap 25% reached, GUNC 0.00 of 13 / 4 genes in clade 1117 Cyanobacteria).
  * .v2.combined: the same 4 audit_status; REPORT only re-stamped (it had the line already).
- .v2 itself: refreshed by checkm1-fixed in magp-prod-v2 (running). After it: regenerate
  runs/COMPARE_prefix_vs_v2.md (tools/compare_runs.py), then DESIGN 5.5 (676-680) + README
  192-197 with the refresh time and these deltas.

## ~2:00 AM CST (2026-12-04, recorded 2:19 AM): decision D1, planted benchmark canonicalizes on read

- Reverses the earlier 'disclose, do not canonicalize' choice for the planted benchmark. Reason:
  the planted pre-launch review measured a far larger reach than DESIGN 6's 1-of-562 MAG note:
  526/1,679 chimera raw records and 104/450 sample-bin records differ from synth.canonical_record
  (exact-ANI ties only); the sample-scope panel of all 160 R2_B_D1 chimeras changes (competitor
  2851652.3 Thalassococcus_B arenae -> 871652.3 Poseidonocella sedimentorum, both 82.83% ANI,
  AF_q 1.02, via R2_B_D1__metabat2.bin.015); 1 chimera each in R2_C_D1 and R2_restored_C_black
  in both scopes; 1 of 4,320 panel-arm units. No evidence exists yet for 12 of 13 samples or
  the panel arm, so canonicalizing now costs nothing; production step 1 already uses canonical
  order (synth.skani_search), so the benchmark then measures what production does.
- Implemented by the planted-fix workflow wf_589ef03e-4fb (PA: canonical order on read in
  sample_step1, load_chimera_step1/plan_chimeras, panel_run Step1.raw and served_skani; prefetch-
  refs; guard nits; panel score missing-DNA refusal. PB: checkm2 --scope sample + scope refusal,
  fidelity in both scopes and gating, score_planted refuses panel_missing_dna, NEED_FREE_WAIT_MIN,
  chain runs prefetch-refs, header launch line). Then reviewers RC/RX, repair, verify.
- To record after it lands: DESIGN 6 (the 'Stored runs...' and 'Competitors: 1 of 562' bullets,
  the Open bullet), the REPORT's decision list, PA's re-measured numbers in the chain header.

## 2:25 AM CST (2026-12-04): Amendment-1 record final; proposals applied; TUNING LAUNCHED

- wf_997aa679-ed2: verify r2 mechanics PASS (2 nits, proposals only), accuracy PASS (0 major,
  1 minor: DESIGN (4) omitted paired C1 from what a lost answer can move; 3 nits, none needing a
  TUNING.md edit). Workflow STOPPED by me at 2:24 AM CST during repair r2 (agent a40ac59b847979e29
  had only read files: no file changed; stamped files verified unchanged) so that nothing could
  touch a stamped file after the snapshot. I applied the minor + both mechanics nits to
  proposals.py myself (scratchpad/amend_fix/apply/orch_r2_patch.py; pre copy proposals.py.
  pre_orch_r2.b1dad154), CITED -> c67789a2. Not done (optional nits): README line 21 header
  wording, TUNING.md 'never an input of tune-select' / C2 'makes no cluster impure' (would need a
  new dated step).
- apply_proposals.py 2:24:59 AM CST: DESIGN 71465bb0 -> ed41b3d9 (5 in section 9), REPORT 4308c532
  -> f81d1c8d (Steps 8-9 bullet); then REPORT line 142 'before tune1, tune2 or tune3 was
  prepared' -> bf6bd6ef.
- FROZEN_SHA256SUMS_0006.txt (15 files; scratchpad/amend_fix/ and runs/code_snapshots/
  tune_2026-12-04/): TUNING.md c67789a2, tune.py 0e0d1a17, README 719f0388, test_cluster_tune
  b2bd4334, cluster 31267867, sim 346e2ab2, score ff72e826, prereg 1b477484, scorer 22ece261,
  fragsearch 82bf79ff, run_tune_fm 7d72bf5b (+ simulate, study, run_full_fm, test_cluster).
  Snapshot tune_2026-12-04: frozen files == list. DRY_RUN OK.
- Launched 2:25:19 AM CST from the snapshot: TUNE_GB=8, THREADS 8, -I 4G, MemoryMax 53G,
  MemorySwapMax 0, nice 10; CPUWeight=50 set at runtime. FM: 148 GiB available, load 27.
  Log: validation/cluster_sim/work/tune_fm.log. After: tune-select (paired vs unpaired), code-
  equality check, DEFAULT_RULE, README 'Chosen rule' line, tests, sim preregister, full run.
- Frozen until sign-off (do not edit): the 15 files of FROZEN_SHA256SUMS_0006.txt.

## 2:27 AM CST (2026-12-04): .v2 final refreshed by checkm1-fixed; COMPARE + DESIGN 5.5 + README

- magp-prod-v2 checkm1-fixed done 2:24:16 AM CST (exit 0, 629 s, peak 0.33 GB); its finalize
  rewrote .v2/final at 2:24:15. COMPARE_prefix_vs_v2.md regenerated 2:26 AM CST (pre copy
  scratchpad/finals_refresh/COMPARE_prefix_vs_v2.md.pre_refresh): only prefix-combined's
  flagged-but-kept cell changed ('capped 2, gate_rejected 140'); every v2 number unchanged (so
  the CheckM1 fixed-marker medians came back as at 6:39 PM CST).
- DESIGN 5.5 bullet (ed41b3d9 -> dd8237fd) and README final/ paragraph (eff41f6a -> 1cb5b532)
  record the refresh (times, what changed). Pre copies in scratchpad/finals_refresh/.
- Tuning: tune1 prepared 2:26:26 AM CST (exit 0), mapping (147 GB available).
- Next: holdout (run_holdout.sh) after c1 finishes (recruit writes into .v2's run dir).

## 2:33 AM CST (2026-12-04): durable records; tuning handoff checked; holdout

- Every `scratchpad/<path>` cited in this file now has a durable copy at
  runs/orchestrator_records_2026-12-04/scratchpad/<path> (README there; 237 MB; no FASTAs,
  replays or files > 5 MB). Copy new evidence there too before citing it.
- .v2 final/bins checked against the prod reviewer's pre-replay sums (scratchpad/prelaunch/prod/
  replay/final_before.sha256): 28/28 identical, so DESIGN 5.5's 'byte-identical' holds for all 4.
- Tuning snapshot -> live handoff: tune1/config.json records snapshot paths for its inputs and
  for TUNING.md / tune.py, but every check compares sha256 by fixed key: check_tune_stamps
  (sha only), tune.check_inputs (CODE_KEYS shas; tune_py sha), prereg.code_entry (relpath to
  PRFBA -> tree-independent), prereg.tuning_problems (shas). So: run tune-select FROM THE LIVE
  TREE (cwd ~/Documents/prFBA, live --works and --out, as run_tune_fm.sh documents; from the
  snapshot, --out would land in the snapshot's own copy dir). Keep runs/code_snapshots/
  tune_2026-12-04 until the sign-off; any relaunch of the tuning uses it (stage fingerprints may
  carry the snapshot's input paths). sim preregister and the full run: both from the live tree.
- If magp-prod-v2 exits 3 (gate revert): the fix goes upstream of the frozen cluster.py: in
  fragments.pool_inputs / pipeline (feed recruit/bins_gated and treat a reverted MAG's RECRUITED
  contigs as unbinned), then a fresh prod snapshot for part 2 (c1 writes no fragments keys).

## 7:11 AM CST (2026-12-04): prod part 1 exit 3 (gate); TUNING DECIDED nbhd-pre-85; switch; prereg; tests

- magp-prod-v2 (part 1): recruit 2:24:16-2:37:44 (peak 3.53 GB), recruit-qc done 2:52:30 (peak
  8.65 GB), then exit 3 BY DESIGN: recruit/qc/gate.json (2:52:29; gate max_completeness_drop 2.0,
  max_contamination_rise 1.0, q_weight 5.0) accepted 13 of 18 changed MAGs and reverted 5:
  maxbin2.Bin.036 (dComp -0.02, dCont +1.05), Bin.049 (+11.01, +3.88), Bin.055 (+42.51, +4.58,
  GUNC fail), metabat2.bin.017 (+4.24, +3.48, GUNC fail), bin.043 (+19.61, +1.72). Part 2 waits
  for the upstream gate fix (fragments.pool_inputs/pipeline: recruit/bins_gated; a reverted MAG's
  RECRUITED contigs become unbinned), then a fresh prod snapshot.
- tune-select (live tree) 6:59:14 AM CST -> validation/cluster_sim/TUNE_DECISION.json (00b9d3ee):
  chosen nbhd-pre-85, bindable; all 7 rules eligible, 38 common cells; tie rule (mean C3 within
  0.01 of the best, nbhd-pre-80 0.8747) -> the first in RULE_ORDER. Scores (mean C3): genome 0.246,
  nbhd-pre-90 0.5334, nbhd-pre-85 0.8654, nbhd-pre-80 0.8747, nbhd-post-85 0.8729, cohit 0.6953,
  refset 0.4144; paired C1 vs genome: -0.0026, -0.0089, -0.0101, -0.0105, -0.0122, +0.0035.
  nbhd-pre-85: pooled C1 0.2141 (genome 0.2313), answer rate 0.7288 (genome 0.644).
  unpaired_gate.chosen is also nbhd-pre-85, so Amendment 1's 'if the two differ' branch is moot.
- Switch 7:00:09 AM CST: cluster.py DEFAULT_RULE "genome" -> "nbhd-pre-85" (31267867 -> 1b2aa994;
  rule-free sha 40b29afccd24 == the decision's); cluster_sim README 'Chosen rule' line (719f0388
  -> 2a6c0e7e). Pre copies scratchpad/rule_switch/. sim preregister 7:01:42 AM CST:
  PREREGISTRATION.json 89092061 (rule nbhd-pre-85). The tuning freeze ended here.
- Tests: 11 test_cluster.py tests assumed the default rule is 'genome' (tests of genome behaviour
  through the default). 7:07 AM CST: they name rule="genome"; the pins (DEFAULT_RULE, CLI default)
  name nbhd-pre-85; test_calibration_label_per_rule's default line is rule-generic (test_cluster.py
  c902841f -> e77de174, 17 edits, scratchpad/rule_switch/patch_test_cluster.py; pre copy there).
  Whole suite 7:08-7:10 AM CST: 1021 passed, 1 skipped. Tests that call CL.run with the default
  rule and no fake_skani now run the real prFBA/bin/skani on the toy targets (cache in tmp_path).
- Production cluster from the prod_2026-12-04 snapshot still defaults to 'genome': pass
  --rule nbhd-pre-85, or take a new snapshot. Production clustering under nbhd-pre-85 is labelled
  'uncalibrated' until the full cluster_sim run writes CALIBRATION.json for it.
- FM 7:10 AM CST: load 62.6 (target <= ~60), MemAvailable 138 GiB.
- Next: read wf_589ef03e-4fb's verify result; planted chain; full cluster_sim run; gate fix
  (workflow + review); holdout; report.

## 7:30 AM CST (2026-12-04): cluster_sim FULL run, planted chain and gate-fix workflow LAUNCHED

- poplar is not usable for the cluster_sim mapping: load 423 on 336 threads and our other
  sessions' jobs (diamond x7, megahit, blastp) already hold ~120 threads, so two 32-thread jobs
  would break the 160-thread cap. FM variant instead.
- cluster_sim import closure (computed by importing sim/score/tune/simulate/prereg/cluster/synth/
  refdb/study/scorer): cluster, common, fragsearch, refdb, refs, runs, synth, the two __init__s,
  validation/cluster_sim/*, validation/length_study/*, prFBA/mag_skani_hits.py. NOT recruit,
  fragments, pipeline, qc, contig_audit. Hashes: scratchpad/clustersim_full/CLOSURE_SHA256SUMS.txt
  (cluster 1b2aa994, common 647da88f, fragsearch 82bf79ff, refdb 96188467, refs 540e2dc1, runs
  802fac1e, synth 23da87bf). Do not edit these until the full run ends (three processes over
  hours, lazy imports).
- 7:20:01 AM CST run_full_fm.sh -> unit magp-clustersim-full (8 threads, -I 4G, MemoryMax 48G,
  MemorySwapMax 0, nice 10; CPUWeight=50 set at runtime). FM 128 GB available, load ~55. prepare
  done by 7:23:07 (pool 19,407 contigs + 1,979,756 read pairs; 9,633 target files); mapping from
  7:23:07. Rule: cluster.DEFAULT_RULE (nbhd-pre-85; sim cluster uses it without --rule).
  Log validation/cluster_sim/work/full/run_fm.log; result work/full/score.json + REPORT.md.
- Planted cross-requests applied 7:22 AM CST (patch -p1; pre copies scratchpad/planted_launch/
  pre_apply/): readme2 (README fe93a11c -> 9a87f759), launch2 (launch_full.sh 8e63d5ba ->
  0156124b), gate2 (gate_check.py b3f7316f -> 75233094: gate_check.checkm2 now polls via
  checkm2_subset.wait_for_memory), tp2 (test_planted.py 1689a7de -> 922e5006). Each equals PB's
  patched copy. test_planted + test_planted_chain: 89 passed (7:22:47-7:23:20 AM CST). Not
  applied: PA's two optional diffs, PA's superseded score_planted diff, the 10# leading-zero fix.
- Snapshot planted_2026-12-04 (7:24:26 AM CST): every planted-closure file has the verified hash
  (run_planted 02bdc329, panel_run a2f0f1ff, score_planted e166c1b7, checkm2_subset 158023cb,
  plib 23cdb35d, make_chimeras 6e2df1a5, panel_arm 38a9c23a, gate_check 75233094, full_run.sh
  b23555d8, postmerge_chain.sh dac566b2, panel_gate.sh 5b667bf3, synth/refs/common/contig_audit/
  qc/runs as above). Its recruit/fragments/pipeline copies may be mid-gate-fix; the chain never
  imports them (closure checked).
- 7:24:54 AM CST unit planted-postmerge: documented launch line + NEED_GB=80 (MemoryMax 40 + the
  40 GB FM keeps free), PLANTED_THREADS=10. Log: journalctl --user -u planted-postmerge.
  R2A_C_D2 fresh step 1 took 83 s. Watch: prefetch-refs (373 genomes, BV-BRC), fidelity-genomes
  (2583990.3), the `search` stage (first runtime check of the FRESH samples' dose-0 equality).
- DESIGN.md section 6 (7:26 AM CST, dd8237fd -> d51aacdd; scratchpad/planted_launch/
  design6_patch.py, pre copy there): the 'Competitors', 'Stored runs' and indexed-samples bullets
  revised; new block 'Decisions of 2026-12-04' (D1-D5 from PA's and PB's repair notes, wording
  fix 5 applied; relaunch; launch).
- Gate-fix workflow wf_42dfb8aa-68b (task wgu66vtw1, from 7:22 AM CST): recruit_qc rewrites
  recruit/contig_assignments.tsv in place (RECRUITED rows of reverted MAGs -> GATE_REVERTED, a
  non-credited status; pre-gate copy kept; shas in gate.json); fragments uses bins_gated and
  refuses a table that does not match the gate; pipeline checks before fragments and cluster
  (cluster.py frozen: it pools any non-credited status). Reads not gated (their DB leaves are the
  final MAGs). Implement -> 3 reviews -> repair -> verify. Pre hashes scratchpad/gatefix/
  PRE_SHA256SUMS.txt. Holdout waits for this (it imports recruit.py): same snapshot as part 2.
- Doc-verify workflow wf_e9a4d3e8-289 (task wfznioa75, 7:29 AM CST): read-only check of the hand-
  applied edits (docs_patch1/2, 5.5 + README final/, the new section 6 block, the section 9 r2
  sentence and REPORT tuning texts; stale texts now that the rule is decided).
- Sequencing on FM (advisor): do not stack the sim (48G), the chain (40G) and prod part 2
  (fragments: >= 78 GB available) while three megahit steal jobs may grow to 70 GB each. Part 2
  and production cluster wait for the sim to finish.

## 8:08 AM CST (2026-12-04): cluster_sim FULL run PASSED; doc-verify findings applied; salterns question
- magp-clustersim-full: done 8:02:04 AM CST, exit 0. PASS (criterion v3): C1 +0.175 [0.127, 0.227]
  n 47 (related stratum, cluster 0.805 vs V4 0.629); C2 purity 0.873; C3 ARI 0.723; C4 0 of 8
  (reported). v2 (C4 gating) fails C4; v1 as declared fails C1 (-0.018, n 102); both reported.
  CALIBRATION.json written 8:02:04; live-tree label `cluster_sim_pass 2026-12-04 08:02:04 CST
  (tier not certified)` (cluster.py 1b2aa994, fragsearch.py 82bf79ff, nbhd-pre-85; checked 8:03).
  Counting caution: 2,203 clusters (1,913 eligible, 290 too small) from 120 sources; 1,913 led by
  95 sources (median 6, max 374); merged identical consensus sets 1,781; tiers: species 850 (wrong
  by construction), genus 454/1,063 right. The cluster_sim closure freeze ends with the run.
- Doc-verify workflow (wfznioa75) done: 43 findings (1 major, 26 minor, 16 nit) on DESIGN,
  README, REPORT, cluster_sim README; all applied 8:07:55 AM CST, updated for the PASS
  (scratchpad/docverify/apply/apply_docverify.py; pre copies in scratchpad/docverify/apply/pre/):
  DESIGN d51aacdd -> 1512d45c (25), README 1cb5b532 -> 93052ac9 (2), REPORT bf6bd6ef -> 75cea6ec
  (6; steps 8-9 section now carries tuning + full validation), cluster_sim README 2a6c0e7e ->
  c9f833d3 (12; sections 1-2 hashes unchanged, asserted: 1bc723fb / 01a2093e). TUNING.md untouched.
- 7:59:49 AM CST: fragments.estimate() (planning call for the salterns answer: pilot step 7 at
  8 threads, floors 150/2000 -> E1 1.07-1.95 h, E2 0.1 h, builds 1.97-11.21 h, 8,878-50,455 keys)
  refreshed cache/refdb/manifest.* as a side effect: cache/ref_contigs gained genomes at 7:31:30
  (planted prefetch-refs), so the stamp had changed. REFDB now 12,424 genomes / 43.02 Gbp (panel
  9,997, cache 525, sludge 1,902). Deterministic cache refresh (atomic writes); the next reader
  would have rebuilt it the same way. Lesson: estimate() is not read-only.
- Salterns session (peer) asked for a count of new organisms from steps 7-9: none exists (steps
  7-9 never ran on real data). Answer drafted (scratchpad/salterns_answer/draft_v2.md) and under
  adversarial verification (workflow w7xyk0bmm) before sending.
- Next: gate-fix workflow (wgu66vtw1) -> apply -> fresh prod snapshot -> regate -> part 2
  (fragments) when MemAvailable >= 80 GiB (sim memory now free); planted chain still running.

## 9:34 AM CST (2026-12-04): coarse-taxonomy question answered; salterns reply sent; gate fix in repair
- User asked (about 8:11 AM CST) whether a coarser taxonomic level would make the clustering more
  meaningful. Post-hoc analysis of the 16 cluster_sim runs (FULL + tune1-3 x 5 seeds), two
  workflows: w7c3qnpca (A collapse by rank, B independent implementation, R reconcile, C critic)
  and wx7vap2ly (D abundance cut-offs chosen on tune and applied to FULL, E reproduction, C2
  critic; C2's re-implementation matched 15,488/15,488 cells). Convention: named taxa only
  (A's per-source UNNAMED classes are off-spec; use the *_named fields).
  FULL TOP read_pair: genus 737 groups (249 unnamed, 68 name a present genus) for 85 genera;
  family 416 (194, 65) for 74; order 241 (101, 54) for 62; class 184 (125, 32) for 36; phylum 37
  (0, 24) for 26; reads labelled right 76/84/87/86/93%. Tune: genus 1.6x and family 1.25x the
  truth, recall 0.55/0.62. Cut-offs (D): FULL TOP family at 1e-3: 68 kept, 52 right, recall
  0.703; genus at 3e-3: 45 kept, 36 right; clusters at 3e-3: 42 kept, 40 organisms. With a
  cut-off, best-hit labelling ties or beats clustering at every rank (tune F1 at t*); coarse
  groups mix organisms (30%/38% of reads at genus/family t*). Rank-level step-8 neighbourhoods
  would start near 1,337 (genus) / 562 (family) groups (BESTHIT units >= 9 pairs; inferred).
  Answer to the user: no rank gives a usable count; a coarse-rank count is a taxonomic profile;
  offered a reporting-step family/order profile (GTDB, cut-off) outside cluster.py; not built.
- REPORT_2026-12-03.md 75cea6ec -> 525e818c at 9:34 AM CST: coarse-taxonomy paragraph and table
  in the steps 8-9 section; "median 6 clusters per source" now "a median of 6 for each of those
  95" (pre copy scratchpad/report/pre_coarse/).
- Salterns reply: verified (w7xyk0bmm, 4 lenses), corrected to named-only counts and C2's
  wording, sent 9:33 AM CST to the "Salterns session review" session
  (scratchpad/salterns_answer/draft_v4.md). Peer asked for answers only; no actions taken.
- Records mirrored 9:30 AM CST: scratchpad/coarse_tax/ and scratchpad/salterns_answer/ (8.1 MB).
- Gate-fix workflow wgu66vtw1 (wf_42dfb8aa-68b): implement done ~8:26, three reviews done
  8:47-9:02, repair running since 9:02. FM MemAvailable 145 GiB at 9:32. planted-postmerge
  active (audit step, 9:33).
- Next: unchanged (gate fix -> apply -> snapshot prod_gate_2026-12-04 -> regate -> part 2 at
  >= 80 GiB -> holdout -> production cluster with --max-read-pairs 2000000).

## 11:05 AM CST (2026-12-04): gate fix GO; pilot regated; step 7 running; depth test done; pushed
- Gate-fix verification (scratchpad/gatefix/VERIFY/structured_draft.json, about 10:49 AM CST):
  GO for production commands A-D then E, under four conditions (snapshot + hash check; B-D in
  order, stop on undocumented output; doc proposals 6-7 in the launcher; part 2 only after the
  tune3 map started, at MemAvailable >= 80 GiB). All 26 review findings closed.
- 10:51:59 AM CST: the 7 verified doc proposals applied (pre copies scratchpad/gatefix/APPLY/pre/):
  DESIGN.md (4) -> fca0c3d6b8cf9910, README.md (1) -> 90cd502095a1af15, runs/prod_v2_steps6to7.sh
  (2: gate-check replaces the old exit 3 on reverted MAGs) -> 0e11f8aa289b9258; bash -n ok.
- 10:53 AM CST: snapshot runs/code_snapshots/prod_gate_2026-12-04. recruit.py 39b06dcb263278cd,
  fragments.py d27dc4b2908469f7, pipeline.py 50dbd3a40e9c252d, cluster.py 1b2aa994,
  fragsearch.py 82bf79ff (= CALIBRATION.json). Its SHA256SUMS differ from the verified copy only in
  analysis/ (depth_rank/summarize.py, hitspace/hitspace_prep.py, hitspace/make_figure.py).
  Against prod_2026-12-04, steps 1-5 code (refine, synth, qc, refdb, refs, runs, common,
  contig_audit) is byte-identical; recruit, fragments, pipeline, cluster, tests and
  validation/planted differ.
- B1-B5 all as documented (legacy, exit 4; 18 changed MAGs cover the pre-gate table; dry run
  refused; 18 digests, no mismatch; one recruit-qc plan line).
- C, 10:54:24-10:54:26 AM CST: regate (recruit-qc 1 s, peak 0.07 GB, CheckM2/GUNC reused):
  "18 changed MAGs; gate accepts 13, reverts 5; contig table: 451 of 735 RECRUITED rows ->
  GATE_REVERTED". D1 applied, exit 0, reverted Bin.036/049/055 (maxbin2) + bin.017/043
  (metabat2); D2 pregate 4a2d9462..., table 465e2372...; D3 exactly the documented plan + note.
- E1: launcher copied into the snapshot top (0e11f8aa..., bash -n ok). tune3's map ran at 2:37 AM
  CST (validation/cluster_sim/work/tune_fm.log), MemAvailable 155-161 GiB.
- E2, 10:54:53 AM CST: unit magp-prod-v2-frag (UNTIL=fragments, THREADS 8, MemoryMax 48G) from
  prod_gate_2026-12-04. E3 log order (a)-(f) as documented; fragments started 10:54:55 AM CST.
- E4 at 10:56 AM CST: pool.json "applied final/bins+recruit/bins_gated 50179 451 451 284
  129933158"; pool.tsv GATE_REVERTED 451 = band e1 201 + e2 250 = removed_by_refine 21 +
  unbinned 430. Same as the replay.
- REFDB rebuilt by fragments at 10:55 AM CST: 12,424 genomes, 43.02 Gbp (the 41.9 Gbp in earlier
  notes predates this). The growth is 377 genomes (1.3 GB) fetched into cache/ref_contigs at
  7:29-7:31 AM CST by the planted chain's prefetch-refs (566 needed, 189 present). E1 minimap2
  estimate ~29.2 GB.
- Tests: tests/test_cluster.py::test_run_outputs_schema_resume_and_refusal failed only because the
  live CALIBRATION.json now passes (label "cluster_sim_pass 2026-12-04 08:02:04 CST (tier not
  certified)"). Test-only fix: monkeypatch CL.calibration_label to the real function with a
  missing path. test_cluster.py 83/83 pass; full suite run started 11:00 AM CST.
- Git: the prFBA session relayed Andrew's ~10:50 AM CST request to commit and push all work in
  ~/Documents/prFBA. I rewrote mag_pipeline/.gitignore (runs/* except ORCHESTRATOR_TODO.md,
  COMPARE_prefix_vs_v2.md and prod_v2_steps6to7.sh; *.npz; hitspace site points.csv and
  genomes.json; logs) and left the git work to that session, which holds the instruction: it
  pushed 78ecd37 on hardware-aware-alignment-dispatch (127 files, 5.9 MB) at about 11:01 AM CST.
  The repo is PUBLIC. Later commits: git pull --ff-only first (other sessions push to it).
- Depth-rank test (user request C) finished 10:31:32 AM CST (unit magp-depth-rank, success):
  analysis/depth_rank/results/SUMMARY.md and depth.json. Depth, not rank, drives the over-count:
  eligible clusters per organism fall from 15.94 (full) to 0.81-0.86 (1/32); genus groups 8.67 ->
  0.73-0.82, family 5.62 -> 0.66-0.74, phylum 1.42 -> 0.73-0.77 per true taxon. Richness control
  (rich40 vs rich120match) does not explain it.
- Hit-space page (user requests A, B, C): analysis/hitspace/site/index.html, sections "why"
  (read identification, best hit vs composite, why clustering cannot gather a new organism's
  reads) and "depth" written; fact-check workflow wrjhhrrai (wf_923a829c-0f3) running.
- Salterns session (peer): 10:41-10:42 AM CST replies (snapshot, capacity, cache safety, rule
  open); 11:01 AM CST reply: use prod_gate_2026-12-04 (steps 1-5 identical to prod_2026-12-04;
  its recruit-qc gates the table -> 'applied'); --until recruit-qc unchanged, check gate-check
  after each sample; hold refine until the rule is set (score_sample's point is combined:031,
  not competitive), or run competitive as a provisional lane; one lane, MemAvailable >= 110 GiB.
- Planted chain: checkm2 done 10:55:51 AM CST (48 chimeras, 191 genomes; 192/192 chimera x
  setting removals accepted by qc.gate); panel-evidence started 10:55:51 AM CST; then
  panel-score, gate, beside. The production refine rule is decided after it (flag for Andrew),
  then message the salterns session.
- Next: page corrections + publish; watch fragments (E1 then E2) and the planted chain; then the
  step-7 holdout; production cluster with --max-read-pairs 2000000 (gate-check --stage cluster
  first: fragments_pool_step6_sha256 465e2372...).
- 11:05 AM CST: unit magp-recruit-holdout (step-6 held-out contig test + ABSENT=all leave-MAG-out)
  launched from prod_gate_2026-12-04 via runs/code_snapshots/prod_gate_2026-12-04/
  holdout_from_snapshot.sh (run_holdout.sh's --inner loop cd's into the live tree), RUNS .v2 and
  .v2.combined, THREADS 4, MemoryMax 16G; outputs validation/recruit_holdout/work/
  prod_gate_2026-12-04/<run>/. Full test suite 11:00 AM CST: 1052 passed, 1 skipped.
- Report: step-6 section filled (REPORT_2026-12-03.md; pre copy scratchpad/report/pre_step6/).
  Read credits are not gated by design (reads were classified against the final MAGs, which a
  revert keeps): 35,737 pairs credited to the 5 reverted MAGs stand.
- Page fact-check (wf_923a829c-0f3) found a stale string to clean up later: runs/R2A_B_H2O.v2/
  pipeline.json records fragments' --skip-reads reason as including "the sr read path has no
  measured floor", the ground DESIGN 8.3 says the read arm removed (pipeline.py plan note; not
  changed now: pipeline.py is in the running snapshot).
- 11:16 AM CST: magp-recruit-holdout done (exit 0). `.v2`: 54/110 withheld contigs back, 0 wrong
  (precision 1.0, recall 0.49; 0.67 for MAGs with a grouped reference); leave-MAG-out 0/1,100.
  `.v2.combined`: 54/167 back, 0 wrong; leave-MAG-out 2/1,668 (3,051 bp, Bin.072_sub -> bin.045).
  Outputs validation/recruit_holdout/work/prod_gate_2026-12-04/<run>/{holdout,absent}.json.
- 11:20 AM CST: REPORT step-6 held-out bullets and the steps 8-9 depth-versus-rank paragraph
  added (pre copy scratchpad/report/pre_holdout_depth/).
- 11:34 AM CST: step 7 (magp-prod-v2-frag) done, exit 0, 2,388 s, peak 36 GB: pool 50,179 contigs;
  E1 7,878/34,368 and E2 3,780/15,811 resolved -> 11,658 own-genome contigs (37.3 Mbp), 735
  genomes built, 0 failed; 38,521 contigs (92.7 Mbp) to step 8. REPORT step-7 production bullets added.
- 11:36 AM CST: gate-check --stage cluster OK (fragments_pool_step6_sha256 465e2372...); dry-run
  plan cluster only; unit magp-prod-v2-cluster launched from prod_gate_2026-12-04 (pipeline run
  --adopt --until cluster --threads 8 --args 'cluster=--max-read-pairs 2000000'; MemoryMax 48G,
  nice 10, CPUWeight 50; MemAvailable 143 GiB at launch). Monitor watch_fm6.sh.
- 1:22 PM CST: steps 8-9 (magp-prod-v2-cluster) done, exit 0, 6,304 s, no warnings. Pool 38,521
  contigs + a random 2,000,000 of 19,062,088 uncredited pairs (seed 1729). Read pairs: clustered
  318,289, too many top hits 8,627, no hit 1,673,084. Contigs: 9,552 / 26 / 28,943. 8,027
  neighbourhoods; k0 2,746; k 5,171; 3,307 clusters -> 2,323 built (species 1,193, genus 1,129,
  family 1), 984 too small, 0 abstained/failed/partial.
  - Mapping: contigs 19.5 min (peak 29 GB); reads 20.5 min (peak 44 GB).
  - Report filled: steps 8-9 production subsection; "Decisions that are yours" (7 open items,
    defaults, caveats, not done). Pre copy: scratchpad/report/REPORT_2026-12-03.md.pre_final.
- 1:25 PM CST: read flow (Sankey) for the pilot: analysis/read_flow/ (read_flow.py compute/plot,
  read_flow.json, read_flow.png, s_readflow.py.txt).
  - Final numbers equal the provisional npz route's exactly; an independent re-derivation
    reproduced all nodes and links (wf_81ddc1c1-497 verify:numbers).
  - Slide 39 of the salterns brief (s_readflow, inserted after s_new_organisms; F_readflow.png),
    rebuilt once at 1:25:31 PM CST: 43 slides; the other 42 unchanged.
  - Step 7-9 keys sent to the salterns session for slide 38.
- 1:29 PM CST: snapshot prod_gate_2026-12-04: mag_read_lca.py symlink replaced by an identical
  copy (sha256 8b914955...; FROZEN_mag_read_lca.txt).
- Clearinghouse capture pilot (poplar, /scratch1/afreiburger/clearinghouse_capture/R2A_B_H2O/,
  read-only on the DBs; tmux ch_skani_pilot and ch_reads_pilot, nice 10, 8 threads each).
  - Contigs: the 15,811 step-7 E2 queries (>= 2 kb), searched with skani as step 7 searched
    r226. GTDB r232 reps done 1:26 PM CST (7.9 min, 42 GB RSS). Under step 7's knobs, resolved
    rises 3,780 -> 4,085 and species 3,508 -> 3,822; no_hit falls 11,790 -> 11,476. The r226
    counts reproduce step 7's exactly. novel_reps (78,132 SPIRE/MGnify/ATB/BV-BRC reps) running.
  - Reads: sylph profile (GTDB r232 syl2db, 20 GB) of the 12,683,419 campaign-U pairs and of all
    27.08 M pairs, running.
  - Analysis script: scratchpad/clearinghouse/pilot/analyze_contigs.py.
- 1:28 PM CST: clearinghouse capture pilot done (all jobs exit 0); write-up and files in
  analysis/clearinghouse_capture/ (README.md).
  - Contigs (15,811 E2, >= 2 kb, step-7 knobs): species-tier 3,508 (r226) -> 4,129 with all
    clearinghouse reps (GTDB r232 + 78,132 novel). bp at species tier 29.0% -> 32.8%. 11,134
    (70%) still have no skani hit. Novel reps add 307 species calls beyond r232 (299 SPIRE).
  - Reads (sylph 1.0.0, GTDB r232 c200, -u): 9.89% of the 12.68 M U pairs come from a detected
    species (407 species, 1-2x coverage each); 29.52% of all pairs (537 species).
  - Verdict: not adequate capture. Options listed in the README: all 39 samples (reads ~8 min
    per sample on poplar), step-8 REFDB augmentation test, sylph DB of the novel reps.
- 1:40 PM CST: clearinghouse README revised after review.
  - Contig set relabelled: "what no pilot MAG takes"; it includes DECOY/LOW_IDENTITY and was not
    tested against the 1,455-MAG tier.
  - Added strata_contigs.py: no hit falls with length, 79.6% (2-3 kb) -> 45.2% (>= 20 kb).
    Species-call gains are concentrated in step-6 LOW_IDENTITY contigs (16.8% -> 31.8%).
  - Conclusion softened to a one-sample pilot.
  - REPORT caution bullet updated with the result.
- 1:46 PM CST: read-flow claims check (wf_81ddc1c1-497 verify:claims) folded in.
  - Of 63 claims, 48 were supported, 12 misleading and 3 wrong. The 3 wrong were already fixed in
    the deck version.
  - The fixes touch notes, alt text and figure labels; slide 39 was rebuilt alone at 1:46:07 PM
    CST, and the other 42 slides are unchanged.
  - read_flow.py now records step9.mag_ref: 72 genomes on MAG-crediting references, holding
    97,974 of 311,411 pairs.
  - REPORT: added a caution and decision 8.
- 2:32 PM CST: the prFBA Kaiju session warned that branch species-groups (c73a28f, not merged) changes
  mag_read_lca.py, and recruit.py keys its DBs on that file's sha256. mag_read_lca.py was still a
  symlink to the live file in the other six snapshots (panel_early, planted, planted_early2, prod,
  readarm, tune). Each was replaced by an identical copy (sha256 8b914955...), with a
  FROZEN_mag_read_lca.txt note; no process was using them.
  - prod_gate_2026-12-04, which the running magp-all-iter0-lane1 uses, was frozen at 1:29 PM CST.
  - Commit/push of the mag_pipeline edits: that session says Andrew asked for everything to be
    committed. Held for Andrew's own go-ahead (public repo).

## 2026-12-05 evening: Andrew's answers on decisions 1, 2 and 8, and the clearinghouse
- Decision 1 (refine rule): slides 41-44 of the salterns brief (rules and logic, planted evidence,
  pilot evidence, scorecard); numbers and figure in analysis/decision1/. Still open; default competitive:003.
- Decision 8: stage cluster-pool built (6 tests) and run on the pilot (unit done 7:46 PM CST): 0 of the 72
  flagged clusters pass (55 FAILED_QC, 17 read-only); pool = 12 KEEP MAGs + cluster.0027 (genus, 54.9/8.8).
- Clearinghouse: stage clearinghouse built (5 tests). Pilot reads done (6.87% of step 8's 1,673,084 no-hit
  pairs from 108 GTDB r232 species). Contigs: poplar tmux ch_step8_skani waits for the wetland Bakta run
  (CLAUDE.md exception: no other CPU jobs on poplar meanwhile), then copy hits_*.tsv.gz back and run
  `clearinghouse summarize`.
- Decision 2 (poplar GPUs): GPU-equivalence gate on the pilot. Unbinned pairs extracted to
  /mnt/warm/magp_gpu_gate (19,253,881 pairs); CPU self-check of compare_gpu_cpu.py reproduces summary.json
  (agreement 1.0000). The GPU classify runs on poplar from run_gpu.sh in /scratch1/afreiburger/magp_gpu_gate.
  The route for the 18 R1/SF2 samples is designed after it passes.
- 8:06 PM CST: decision-2 gate criterion declared (analysis/decision2/criterion.json) before any GPU output;
  smoke test (200k pairs, GPU 0) 8:06:13-8:06:44 PM: plumbing OK (ids, knobs echoed), not gated.
- 8:07 PM CST: salterns session asked about cluster.0027 vs Bin.015 (shared NCBI taxid 1899355): skani finds no ANI
  (< ~80%) between cluster.0027's contigs and Bin.015 or 1899355.40; 1899355.102 is a step-6 decoy for Bin.015.
- 8:10 PM CST: cluster-pool and clearinghouse added to pipeline.STAGES after cluster (clearinghouse local = export +
  reads + summarize; runs.LATER_STAGE_DIRS += pool, clearinghouse); tests updated; all pass.
- 8:15:36-8:18:54 PM CST: full GPU gate run on poplar GPU 1 (GPU 0 busy with a GROW campaign job). Gate PASSED:
  G1 19,253,881 common; G2 0 wrong MAG; G3 credited Jaccard 0.940; G4 total +3.6%, 9 MAGs +1.1..+4.8%.
- 8:17-8:32 PM CST: route regression on FM (recruit-reads-job -> tools/reads_job_remote.py --backend cpu ->
  recruit-import-reads into a scratch copy): parquet equal row for row. tests/test_reads_job.py 12 pass.
- Open: step 8 for R1/SF2 (copy 105 GB of raw reads to FM, or --no-reads) is Andrew's; clearinghouse contigs still
  wait behind poplar's Bakta run (tmux ch_step8_skani).

- 8:36-8:47 PM CST: salterns session released the 18 R1/SF2 into iter0 (lane on prod_gate_2026-12-04, --no-reads for
  READS_ON_POPLAR). Review follow-ups done: cluster-pool/clearinghouse stale-reuse guards (digests); import after an
  applied gate keeps it 'applied'; cluster.0027 evidence redone with minimap2 (skani null had no power); batch snapshot
  reads_route_2026-12-05 (frozen mag_read_lca.py); pushed 8fe3852.
- Batch notes for the 18 (when the salterns session lists samples with an applied gate):
  - run recruit-reads-job / recruit-import-reads from snapshot reads_route_2026-12-05;
  - on poplar wrap tools/reads_job_remote.py in tmux + nice; check `uptime; free -g` and per-GPU free memory before each
    launch (the pilot run took GPU 1 from 42 to 84 of 96 GB beside 4 wetland workers); one sample at a time per GPU;
  - the remote script has not yet run with --backend gpu: run the first sample alone and read its manifest before the rest.

## 2026-12-05 late evening (Andrew's answers, 11:20 PM CST)
- Decision 8: confirmed that unflagged cluster genomes passing the filters join the pool (cluster.0027 stays).
  "Cluster genomes should be a probabilistic genome just the same as MAG-sourced": they are (same synth.build
  builder, k/n over references; 816 of 2,323 pilot cluster genomes have 2-5 references). cluster_pool.py now gives
  every manifest entry genome_path (the probabilistic genome), genome_object_path, genomes and n_references; pilot
  pool rerun 11:23 PM CST (QC reused through members_sha256). 3 of the 12 pooled MAGs abstained in step 1 and have no
  probabilistic genome.
- Decision 2: GPU route kept with its +3.6% one-directional shift (accepted).
- Decision 1: Andrew asked what GUNC is and when to pick each rule; answered in chat. Still open.
- Step 8 for the 18 R1/SF2 (Andrew: "why can't they be run on whatever machine already has the reads?"): only step 8's
  pool stage touches raw reads (the 2 M sampled pairs). New route: cluster-reads-job (FM) ->
  tools/sparse_pairs_remote.py (reads host: position-preserving sparse FASTQ pair, ~0.45 GB) -> cluster-reads-check ->
  cluster --reads1/--reads2 <sparse> --max-read-pairs 2000000 --stop-after pool -> cluster-reads-check --after-pool
  -> cluster again (same args). tests/test_cluster_reads.py 7 pass. Pilot check on FM: analysis/step8_reads/.
  The sparse step on poplar is a 1-core, ~3-minute job per sample; it runs only after Andrew says so or Bakta has
  finished (CLAUDE.md exception).
- 11:32:59-11:37:39 PM CST: step-8 sparse-route pilot check on FM PASSED (analysis/step8_reads/RESULT.md): pool.npz
  and queries_reads/queries_contigs byte-identical to the pilot's; sparse pair 451 MB vs 5.58 GB raw; remote step
  2 min 41 s, 1 core, 64 MB. Scratch copy runs/step8_reads_pilot (deletable). Pass --reads1/--reads2 as absolute
  paths in production. PROPOSED, not decided: needs Andrew's go (CPU job on poplar under the Bakta exception); not yet
  run on poplar; manual sequence (after-pool check not in the driver).

## 2026-12-06
- ~9:20 AM CST, Andrew: "select the combined approach for decision 1 and implement it for all of the gpu runs".
  combined:031 = --rule combined --param delta_matches=0.2 --param noown_median_slack=0.05 (score_planted GRID;
  snapshot contig_audit.py sha256 c6899b32 = the benchmark's). run_lane.sh cannot pass params, so
  tools/refine_lane.sh (467353b) does its refine phase with them.
- 9:29 AM CST: unit magp-refine-combined031-lane1 (one lane, 8 threads, MemAvailable >= 110 GiB) on
  queue.refine.combined_031.txt = the 18 R1/SF2 (all iter0 DONE). R1_A_D1 first; refine_state params checked.
  Status: status/<S>.refine.combined_031; logs/<S>.refine.combined_031.log; lane log logs/lane1.refine.combined_031.log.
- PAUSE fires Mon 12-07 6:00 AM CST (FM PSU swap). After the reboot: rm PAUSE; any sample whose status is still
  RUNNING was already popped from the queue, so put it back at the head of queue.refine.combined_031.txt (refine
  resumes from refine_state.json), then relaunch the unit.
- After each sample's gate is 'applied': the decision-2 GPU read route (snapshot reads_route_2026-12-05; first GPU
  sample alone). I drive it from the status files (told the salterns session).
- Open with Andrew: the other 21 salterns samples' rule (they also sit at iter0); step-8 sparse route go; genomes for
  step-1-abstained MAGs. Pilot "combined" evidence was combined:019 (params {}): REPORT corrected; salterns told
  (deck slides 41-44).
- 9:40 AM CST: salterns session acknowledged decision 1; its run_lane.sh now refuses PHASE=refine RULE=combined (points to tools/refine_lane.sh); deck slides 38/40/41/43/44/46 relabelled (pilot = combined:019, 031 chosen 12-06 for the 18, 21 pending).
- ~10:05 AM CST (Andrew, in the salterns session's thread, relayed): combined:031 for all 39 samples. The salterns session
  appended the 21 R2/R2A/R2_restored (incl. R2A_B_H2O) to queue.refine.combined_031.txt and started lane 2
  (magp-refine-combined031-lane2, MemoryMax 80G, CPUWeight 50, nice 10; R1_A_D2 at 10:11:29). The 21 get CPU read calls in
  the lane; a GPU re-import later replaces them cleanly (told the salterns session). Backend for all 39 is put to Andrew
  by the salterns session; lane behaviour unchanged until he answers.
- Before 10:20 AM CST (Andrew via the salterns session; its relay said ~10:50): "run everything on gpu". Plan for the 21:
  reads_job_remote.py --backend gpu ON FM after the PSU swap (no transfer), then recruit-import-reads, from snapshot
  reads_route_2026-12-05. Preconditions: (1) Andrew says the PSU is replaced (CLAUDE.md ban); (2) nvidia-smi healthy
  (10:20 AM: "Driver/library version mismatch"); (3) cross-GPU check first: pilot's 19,253,881 unbinned pairs on FM's
  RTX 5070 Ti (16 GB; the H100 run held ~42 GB) vs the H100 calls in analysis/decision2. Fallback: poplar with an
  extracted-pairs addition to reads_job_remote.py (~80 GB transfer). TF's GPU is an 8 GB RTX 4060 Ti.
- 10:25 AM CST: the salterns session corrected the "run everything on gpu" time to ~10:15 AM CST. It relayed a further
  instruction from Andrew (~10:25 AM CST, its thread): "use FM within bounds that keeps it's wattage below 200W until PSU
  swap" (fm_gpu_guard.sh pattern: -pl 250, -lgc 210,1500, freeze if draw > 200 W, SM > 1600 MHz or the cap is lost).
  Not acted on: FM's driver has a module/library mismatch (595.99.02 vs 595.112, needs sudo + stopped gdm or the reboot),
  and I asked Andrew to confirm in this session before any CUDA job on FM. The cross-GPU check runs under such a guard.
- 10:25 AM CST: timer magp-lane1-stop-mon stops lane 1 at Mon 12-07 3:00 PM CST (lane 2 has magp-lane2-stop-mon at the
  same time; PAUSE at 6:00 AM stops new samples). After the reboot: requeue RUNNING samples at the head, rm PAUSE, relaunch.
- ~10:45 AM CST (relayed by the salterns session): Andrew wants step 8 on all uncredited pairs (no --max-read-pairs cap) for
  all 39 + the pilot. NOT acted on; I asked him to confirm in this session, with the consequences:
  - pilot step 8 at 2 M pairs: 327,841 informative fragments, k0 2,746, 3,307 clusters, 6,304 s total (reads mapping
    1,232 s, peak child RSS 44.4 GB; clustering 669 s). Full pool 19.06 M pairs -> ~2.8 M informative (est.), about 3.2x
    cluster_sim FULL (884,407), the deepest level the rule was tested at.
  - V0 (production nbhd-pre-85, absolute k0_min_best 10) over-splits with depth: eligible clusters per organism 0.8 (1/32)
    -> 3.4 (1/4) -> 15.9 (FULL); V1 (depth-relative k0) 1.3-2.6 across the same range. All reads under V0 is beyond the
    validated range; a depth-robust rule means editing cluster.py and a new validation (preregistration + cluster_sim
    at matched depth + calibration).
  - The 18: a full-pool sparse cut (~75 GB) gains little over copying the 105 GB raw reads to FM.
- 10:50 AM CST: first production refine under combined:031 (R1_A_D1) finished: converged after 5 iterations, 4,894 s,
  peak 11.24 GB; 71 MAGs, 1,714 contigs removed (5.72 Mbp); KEEP 54 -> 57, HQ 26 -> 26; contamination median -0.05
  (8 better, 0 worse). refine_state params verified. Pipeline continues (checkm1-final, checkm1-fixed, recruit
  --no-reads, recruit-qc, gate-check). Next for R1_A_D1 once the gate is 'applied': first GPU reads job on poplar,
  alone (reads_route_2026-12-05; tmux + nice; check per-GPU free memory).
- 11:05 AM CST: the salterns session, on Andrew's direct OK (~11:00 AM CST), is copying the 18 R1/SF2 raw reads to
  /mnt/hot/salterns_reads_poplar/<S>/ (unit salterns-copy-reads; md5-checked; writes rollout_poplar/<S>/READS_ON_FM).
  READS_ON_POPLAR stays, so lanes keep --no-reads and step-6 reads stay on the poplar GPU route. Step 8 can take
  --reads1/--reads2 from READS_ON_FM. Do not start a second copy.
- Andrew asked the salterns session about CheckM2/refine on TF; I listed what ties a run to FM (home-dir paths in run.json
  and stamps, absolute snapshot symlinks, the shared genome cache, mtime/hard-link stamps, the minimap2 path in recruit's
  DB key, tool/DB versions) and asked for an identity rerun of R1_A_D1.combined_031 on TF before any production there.
- 11:14 AM CST: R1_A_D1.combined_031 FAILED at checkm1-fixed (0 s): its baseline CheckM1 (rollout_poplar/qc/new/R1_A_D1,
  imported from binning_test) had qa.tsv but no out/lineage.ms; SF2_C_D1 the same (the other 37 have it). refine
  (4,894 s, 11.24 GB) and checkm1-final (1,441 s, 13.92 GB) are done. The salterns session (staging owner) copied the two
  lineage.ms from poplar binning_test/qc/new/<S>/checkm1/out/ (qa.tsv md5s equal the staged ones), fixed stage_poplar.sh,
  and requeued R1_A_D1 at the head of queue.refine.combined_031.txt (11:24 AM CST). checkm1-fixed needs only lineage.ms.
- 11:21 AM CST: Andrew (this session): "yes, if constructed MAGs have no reference genomes in even the expansive
  clearinghouse database, use their own annotations to create a new database and then report how many of these such MAGs
  exist". Rule declared before any hit: analysis/novel_mags/RULE.md (classes A: a qualifying clearinghouse hit with a
  BV-BRC PATRIC genome; B: qualifying hits, none with one; C: none at ANI >= 83 with AF_query >= 15). Code novel_db.py
  (`python -m mag_pipeline novel-db collect|search|classify|annotate|build`), tests/test_novel_db.py; output only under
  runs/novel_mag_db/. Iteration 0, provisional: 491 of 1,394 MAGs abstained in 39 samples (347 KEEP, 179 HQ); final
  counts come from each <S>.combined_031 run after its lane reads DONE (abstention changes in refine: R1_A_D1 22 -> 20).
  gtdb_r232 = GTDB-Tk r232's skani database on FM (index.db and metadata.tsv md5 equal poplar's); novel_reps copied from
  poplar to /mnt/warm/clearinghouse_db/novel_reps_skani (unit ch-novelreps-copy, ~4 MB/s, ETA ~1:10 PM CST). Search unit
  novel-db-search-gtdb (8 threads, nice 10, MemoryMax 48G) started 11:23 AM CST.
- ~11:45 AM CST: Andrew (this session): "yes, i want step 8 run on all uncredited reads". Read as: whole uncredited
  pool, no --max-read-pairs, rule nbhd-pre-85 unchanged (the driver's default cluster argv); NOT the depth-robust V1
  (that needs a cluster.py edit + new validation; he can ask for it before the first step 8). 2 M option closed; the
  sparse poplar route is not needed for production (tool and pilot check kept). Before the first production step 8:
  one full-pool sizing run (is the pilot's 44.4 GB peak at 2 M pairs index-bound or pair-bound? near 100 GB -> back to
  him, poplar route); not today (lanes + wetland Bakta helpers from ~3:30 PM). Report each run's n_informative
  against cluster_sim FULL's 884,407. FM GPU < 200 W is still unconfirmed by him in this session.
- ~11:55 AM CST: Andrew (this session): he has NOT applied the 200 W FM GPU cap, because one of its steps (the driver
  fix) breaks every desktop session and he won't disrupt running jobs. So no CUDA on FM before the PSU swap; the 21
  FM-read samples' GPU classify waits for the Monday 12-07 reboot (driver healthy after it) + the cross-GPU check.
  He asked for the logic of the depth-robust rule (V1); explained from analysis/depth_rank (no rule change made).
- ~12:00 PM CST: Andrew (this session): "i mean hit against the 5.7M clearinghouse, not just GTDB and the novel
  database". RULE.md Amendment 1 (12:03 PM CST): searches brute force (--no-marker-index; skani 0.3.2 indexes > 100
  queries lossily; first gtdb search superseded, rerun: B 237 / C 254 unchanged); the representative DBs are a first
  pass, the class of record comes from all 59,123 KBDL GenomeArchives (1.49 TB on poplar). skani symmetry check:
  155/155 pairs identical forward vs turned around (MAGs as the DB, clearinghouse genomes as queries).
- 12:12-12:31 PM CST: driver tools/clearinghouse_full_remote.py tested on FM (10 archives + one bare FASTA; streamed
  tarfile 'r|*', <= 2 GiB unpacked per worker, genomes == 0 is a failure, empty-DB guard, keeps every genome that hits).
  Positive control: kbasemag.Salterns.group_003 (earlier DASTool bins of SF2_C_D2) hits our MAGs at 99.97% ANI.
  Andrew (~12:25 PM CST): "yes, run the proposed plan on 32 threads since it is a temporary job on poplar" (read as the
  full clearinghouse search, not the cluster-merge plan). LAUNCHED 12:31 PM CST: poplar
  /scratch1/afreiburger/clearinghouse_full_2026-12-06, tmux ch_full, nice 19, 16 workers x 2 threads, MAG DB = all
  1,394 iter0 bins (magdb_iter0_all; manifest with sha256 in runs/novel_mag_db/clearinghouse_full/), archives largest
  first. Estimate ~160 CPU-h -> ~5-10 h wall at poplar's load (~620). PAUSE/STOP files in out/.
- 12:32 PM CST: RULE.md Amendment 2 (before any full-search hit was read): the salterns reads are public SRA (2017);
  47 of the 91 first-pass GTDB accessions with a qualifying hit were binned from our own runs (Bin Chicken co-assemblies,
  ENA "assembled from the metagenomic runs SRR5209944,..."). First pass by MAG: 75 independent hit, 162 self-derived
  only, 254 none. Classes A / B / B-self / C, both readings reported; which one decides DB membership is Andrew's call
  (asked). Ga*_contigs.fna.gz (104 bare FASTA, JGI IMG assemblies) searched as one genome each, > 15 Mbp = metagenome
  assembly, not counted. Acceptance checks declared (all archives done, ~5.7 M genomes by source, every first-pass
  gtdb hit reappears, kbasemag.Salterns positive control).
- ~12:20 PM CST: Andrew asked whether redundant step-8 clusters can be merged instead of raising the seeding threshold
  (V1 loses rare organisms: 78 vs 95 leading). Answered from analysis/depth_rank: V3 (V0 then merge clusters whose
  lead reference lies in one ANI-85 neighbourhood) at full depth 8.03 eligible/organism (V0 15.94), 94 leading,
  purity 0.871, ARI 0.730; the remaining excess is in organisms without a relative (cover90 clusters median 8.5 vs 2).
  ~12:27 PM CST Andrew: "yes, make V3 production for now and explore other non-reference methods of merging clusters on
  their coverage and internal likeness". In progress (see below).
- 12:33-12:38 PM CST: V3 in production: stage `cluster-merge` (cluster_merge.py; DESIGN 9.0), after `cluster` in
  pipeline.STAGES; writes <run>/clusters_v3/ (keys <sample>__clusterv3.NNNN), label `uncalibrated` (evidence
  exploratory); cluster-pool now pools clusters_v3 (--clusters-subdir; driver passes it); clearinghouse unchanged
  (no-hit fragments are not touched by the merge). On cluster_sim FULL it reproduces depth_rank V3 exactly (2,203 ->
  1,032, 964 eligible, same partition; tests/test_cluster_merge.py). Commit fca2ff0. Snapshot prod_v3_2026-12-06
  (use it, not prod_gate_2026-12-04, for any step-8 production). Pilot R2A_B_H2O.v2: 3,307 -> 1,937 clusters,
  merged genomes building in unit magp-v3-pilot (writes only clusters_v3/). Exploration of non-reference merges
  (coverage, composition) running in analysis/cluster_merge/ (bar fixed in PLAN.md before scoring).
- 12:40 PM CST: salterns session: Andrew chose option C for TF (refines on TF only after wetland's TF assemblies;
  that is ~12-14..16, after the FM lanes finish ~Tue/Wed), so TF stays out of refine; he said I take further
  updates on step 8 all-reads, V1, the sizing run and the 200 W cap.
- 12:42 PM CST: novel-db provenance + classify (Amendment 2) on the gtdb_r232 first pass, iter0: all 491 = B 75 /
  B-self 162 / C 254 (KEEP 347: 54/135/158; HQ 179: 27/88/64); A 0. Declared reading B 237 / C 254. Independent B
  mostly genus tier (58 of 75). Saved as iter0/classes.gtdb_r232_only.tsv. annotate (C + B-self, 416 MAGs: Prodigal
  then RAST service) running as unit novel-db-annotate-iter0.
- 12:45 PM CST: full search restarted with worker processes (the thread pool held one core: tarfile streaming
  under the GIL; driver at 97% CPU, skani mostly idle). Measured after the fix: ~0.9 TB unpacked genomes per hour
  (21,201 genomes, 146.5 GB in 9.8 min, 0 failed). The clearinghouse is ~18-19 TB unpacked, ~13 TB of it
  AllTheBacteria (xz batches ~140x: 3.5 MB -> 492 MB) -> ~1 day in all, not 5-10 h. 12:58 PM CST: PAUSE, reordered
  (archives.atb_last.tsv: every non-ATB archive first, ~5 TB, ~6 h; ATB's ~2.4-2.8 M isolates last); restart
  ~1:11 PM CST.
- 1:01 PM CST: RAST done for C + B-self (416 MAGs, 916,596 protein md5s; first 65k: 44% named, 20% hypothetical,
  36% no call). 1:00 PM CST: non-reference merge exploration done (analysis/cluster_merge/results/SUMMARY.md,
  ae89e75): TNF passes but barely helps (7.80), TNF+coverage 5.65 fails by one organism (92 leading), V3 stays.
  Pilot R2A_B_H2O.v2 V3: 3,307 -> 1,937 clusters, 1,701 genomes built (was 2,323; too_small 984 -> 236), 17.6 min;
  cluster-pool --dry-run on clusters_v3: 876 bins with member contigs (was 1,142), 16 on a MAG's reference (was 72).
  The pilot's pool/ was NOT rebuilt (CheckM2 on ~900 bins; do it only if wanted).
- 4:05 PM CST: refine_lane.sh false "FAILED gate-state" (found by the salterns session): the check read only the
  log's last 40 lines, and gate-check lists every MAG after its state line (R1_A_D2 12:49, R1_A_D1 1:29, R1_B_D1
  4:02 PM CST; all three gate-checks printed state 'applied', gate.json 27-29 accepted / 7-9 reverted). Fixed in
  tools/refine_lane.sh (state line of the last gate-check; awk, no SIGPIPE under pipefail), installed by rename:
  the running lanes keep the old check until Monday's restart. Statuses corrected by tools/fix_gate_state_status.sh
  ("DONE (corrected ...)"), which a transient timer magp-gate-status-fix runs every 15 min until the reboot. Run it
  before any requeue of FAILED samples on Monday.
- 4:03 PM CST: full search: 7,830 archives done, 0 failed (restarted 1:20 PM CST, ATB last; ~3,600 archives/h):
  non-ATB done ~10:30 PM CST tonight, ATB by ~late Monday morning. novel_reps first-pass search done 1:10 PM CST
  (2 min 43 s, 5.6 GB).
- 4:09 PM CST: novel-db second pass (iter0, GTDB r232 + novel_reps): SPIRE provenance via SPIRE v1 metadata
  derived_from_sample (106 of 128 SPIRE hit genomes binned from our own 39 BioSamples), MGnify via its API (8, all
  independent, Danish coastal). Amendment 2 reading: all 491 = A 0 / B 138 / B-self 245 / C 108; KEEP 347 = 0/102/197/48;
  HQ 179 = 0/57/116/6. Declared reading: B 383 / C 108. Not the count of record: the full search (8,222 archives at
  4:10 PM CST, 0 failed) still runs. Open: Andrew's call on which reading defines DB membership (C, or C + B-self).
- 4:36 PM CST: salterns session: the 18 R1/SF2 raw reads are on FM, md5-verified (finished 4:34 PM CST):
  /mnt/hot/salterns_reads_poplar/<S>/map_{1,2}.fq.gz, 99 GiB; marker rollout_poplar/<S>/READS_ON_FM (READS_ON_POPLAR
  kept, so refine lanes still pass --no-reads; read sub-step stays on the decision-2 poplar GPU route). No symlink
  under rollout_poplar/reads/ (run.json reads1/2 point there; _stamp_fast keys path+mtime). Step 8 for these 18:
  pass --reads1/--reads2 from READS_ON_FM explicitly (cluster.py CLI has the overrides; pipeline.stage_argv does
  not pass them yet). The poplar sparse-FASTQ route for step 8 is no longer needed.
- 10:26 PM CST: full search: non-ATB all done 7:32 PM CST; ATB at 7,525 archives/h (748k genomes, 3.37 TB unpacked
  per h); 49,879/59,123 archives, 4.91 M genomes, 0 failed, 359,369 hit rows, 58,148 kept genomes at 10:16 PM CST.
  ETA ~11:30 PM CST tonight (well before Monday's PSU window). out/hits 312 MB; out/keep = 5,099 archive dirs
  (du timed out). /scratch1 90% (7.3 TB free); /mnt/hot 2.0 TB free. Next (11:45 PM CST check): confirm finish,
  copy out/{hits,done,failed,events.log} + keep to FM (runs/novel_mag_db/clearinghouse_full/out), ingest-full,
  provenance, classify --db gtdb_r232 --db novel_reps --db clearinghouse_all, acceptance checks (RULE.md A2 item 4).
- 12:40 AM CST 12-07: full clearinghouse search DONE (11:16 PM CST 12-06): 59,123/59,123 archives, 0 failed,
  5,824,533 genomes. Copied hits/done/events to FM /mnt/warm/clearinghouse_full_2026-12-06 (keep 56 GB still copying
  in unit ch-full-copy, ~9 MB/s, ETA ~2:15 AM CST). ingest-full, screen-bare (44 of 65 bare FASTA > 15 Mbp excluded;
  no class change), provenance (wetland member names give source runs: 3 are ours -> 18 self-derived), classify.
  Acceptance checks 1-4 PASS (full_checks.py). iter0 count of record: A 0 / B 152 / B-self 260 / C 79
  (KEEP 0/111/200/36; HQ 0/64/111/4); declared B 412 / C 79. Open: Andrew's C vs C+B-self call, then `build`;
  final-bin count after the combined_031 lanes (needs out/keep on FM). Remove poplar scratch copy only after keep
  is verified on FM (file count 60,154, 56.3 GB).
- 2:35 AM CST 12-07: kept-genome copy VERIFIED: unit ch-full-copy logged 'keep done 02:02:06' (Result=success);
  /mnt/warm/clearinghouse_full_2026-12-06/out/keep = 60,154 files, 56,277,731,802 bytes, identical to poplar's
  out/keep (count, byte sum, and md5 of the sorted path+size list e38678a9...). The poplar scratch copy
  (/scratch1/afreiburger/clearinghouse_full_2026-12-06) is kept until Andrew says it can go.
- 2:35 PM CST 12-07: FM back with the new PSU (up since ~2:11 PM CST). The job-status session (documents-b0) relayed Andrew
  ("fully launch the gpu jobs here locally and resume all of the cpu jobs"): it relaunched magp-refine-combined031-lane1/2
  (now with the fixed gate check), removed PAUSE (R2A_B_D2, R2A_B_H2O started 2:23 PM CST; 22 DONE, 0 FAILED, 15 queued),
  recreated the magp-gate-status-fix timer, and started unasm-wetland-fm (--gpu-share 1 --lean; 4 handoff runs left that
  wetland-forward-poplar had already forwarded to poplar on 12-03, so they may be duplicates). The poplar ControlMaster
  is down until Andrew logs in again. The 21 R2 samples still get CPU read calls in the lanes, by design. Next: (1) once
  the ControlMaster is up, compare poplar out/runs for SRR14626312, SRR11593519, SRR13557793, SRR5829543 before any import;
  (2) once the FM GPU is free (asked documents-b0 to hold it for us after wetland's 4 runs), run the cross-GPU check
  (pilot 19,253,881 pairs on the 5070 Ti vs the H100 calls, analysis/decision2), then the 21 samples' GPU classify +
  recruit-import-reads. Waiting on Andrew: novel-DB membership (C 79 vs C + B-self 339), poplar scratch deletion.
- 2:45-2:48 PM CST 12-07: Andrew (relayed by documents-b0, 2:45 PM CST): "yes, coordinate gpu usage to the other jobs now,
  such as salterns". unasm-wetland-fm stopped 2:43 PM CST (its 4 runs were poplar duplicates; FM leftovers
  wetland/out/runs/SRR14626312, out/runs/SRR11593519 partial, handoff/ 25 GB: not to be imported). Launched:
  (1) FM: unit magp-crossgpu-fm, the cross-GPU check, criterion analysis/decision2/crossgpu_criterion.json (declared
  2:46 PM CST before the unit started; identity expected; any difference -> no FM GPU for the 21, report to Andrew),
  run dir /mnt/hot/magp_gpu_crosscheck/R2A_B_H2O (db copy, index built fresh); (2) poplar H100 GPU 1: tmux
  magp_reads_R1_A_H2O, the first of the 18 R1/SF2 read jobs alone (recruit-reads-job from snapshot reads_route_2026-12-05:
  19,320,449 of 26,436,433 pairs, DB bdcdcadd4bfa), /scratch1/afreiburger/magp_reads_gpu, run_one.sh <S> <gpu>.
- 2:46-3:07 PM CST 12-07: cross-GPU check PASSED (calls byte-identical FM 5070 Ti vs H100; analysis/decision2/RESULT.md
  section 3, crossgpu_result.json). FM route tested on a scratch copy of R2A_A_D1 (import over CPU reads accepted, gate
  applied, db key unchanged). First poplar GPU route run R1_A_H2O imported 3:02 PM CST. Batches running:
  magp-poplar-reads-gpu0/1 (17 R1/SF2, queue /mnt/hot/magp_reads_gpu_poplar/queue.txt, log batch.log) and
  magp-fmgpu-batch (21 R2*, each after its lane DONE; /mnt/hot/magp_reads_gpu_fm/batch.log; STOP files in both dirs).
  Scratch copy /mnt/hot/magp_reads_gpu_fm/scratch (2.6 GB) can be deleted.
- 3:05-3:15 PM CST 12-07: batches hardened (commit 5d744c0). fm_route.sh now exits 3 unless backend gpu, classified
  pairs = job unbinned pairs and DB hash unchanged, and keeps each sample's CPU summary as
  /mnt/hot/magp_reads_gpu_fm/work/<S>/summary.cpu_before_gpu.json (saved by hand for the 4 R2A samples already DONE).
  fm_batch.sh skips a sample whose lane FAILED. R2A_A_D1 (real run, started 3:07 PM CST) runs with the first version;
  STOP is set, and magp-fmgpu-restart starts magp-fmgpu-batch2 (new scripts) when it ends. The poplar batch logs but
  does not enforce the gate state: /mnt/hot/magp_reads_gpu_poplar/audit_reads.py checks all 39 at the end (backend gpu,
  pairs, gate applied, DB key) -> audit_reads.tsv. RESULT.md section 3 corrected (R2A_A_D1 is not the largest R2 sample:
  R2_B_D2 41.2 M pairs; "all 39 on GPU" pending the audit). Salterns session (salterns-1b) told the 39 are a CPU/GPU
  mix until both batches finish. Check-ins booked: 5:30 PM CST 12-07 (poplar batch), 8:20 AM CST 12-08 (FM batch + audit).
- 4:45-5:00 PM CST 12-07: Andrew: KEEP the poplar clearinghouse scratch (/scratch1/afreiburger/clearinghouse_full_2026-12-06;
  he may reference future samples against it, depending on how this method performs vs the alternative) and KEEP the FM
  leftovers while space allows (/ 389 GB free, /mnt/hot 2.0 TB, /mnt/warm 676 GB); he will clean up later. He asked what
  the novel DB is and what it needs: preview in analysis/novel_mags/RESULT.md (C 79 -> 73 species clusters; C + B-self
  339 -> 214). Found and fixed a build hazard: taxonomy was joined by bin name to salterns/reassembly_2026/gtdbtk, a
  different binning run (same names, different bins); build now reads only runs/novel_mag_db/gtdbtk/ (a GTDB-Tk run on
  the members, keyed by genome_id) and rewrites genome JSONs each build. The 79 stands (the three GTDB-Tk species
  genomes are hit by differently named bins of ours). Still waiting on Andrew: membership (C vs C + B-self) and a slot
  for GTDB-Tk on the members (last run peaked ~131 GB in pplacer; FM after the lanes). Lanes: 24 DONE, 2 running
  (R2A_C_D1, R2A_C_D2), 13 queued at 4:48 PM CST (~1.4-2 h each on 2 lanes -> ~6-7 AM CST 12-08).
- 5:30 PM CST 12-07: poplar GPU batch DONE (17 R1/SF2, 3:02-5:05 PM CST, no failures; units ended; no magp_reads tmux).
  audit_reads.py (now reports PENDING for unfinished lanes): 18/18 R1/SF2 OK; 6 R2A OK; R2A_C_D1 in the FM route
  (lane DONE 5:26 PM CST); 14 PENDING. FM CPU->GPU on 6 samples: RECRUITED -0.1% to +4.8% (G4 band), LOW_IDENTITY
  +255k-550k pairs each (uncredited; same effect as the pilot's 414,588). documents-b0 told poplar GPUs are released by us
  (wetland handoff workers still hold them). Poplar scratch /scratch1/afreiburger/magp_reads_gpu (38 GB) kept (Andrew:
  keep files). Next: FM batch follows the lanes (~13 samples left, through ~7-9 AM CST 12-08); check-in 8:20 AM CST.
- 10:45 PM CST 12-07: Andrew (in the salterns session, relayed 10:45 PM CST): "yes, run everything on the gpu"; the
  salterns session asked to skip the lanes' in-refine CPU read classification for the samples not yet started, if clean
  (~20 min of CPU per sample, overwritten by the FM GPU route anyway). It is clean: recruit runs contigs first and
  --reads only adds the read section; recruit-qc and the gate read only the contig table; the 18 R1/SF2 took exactly
  this path (--no-reads refine, GPU route, gate applied). Done 10:44 PM CST: tools/refine_lane.sh takes CPU_READS=0
  (always --no-reads) and Q=<queue>; the 8 queued samples (R2_B_D2 R2_B_H2O R2_C_D1 R2_C_D2 R2_C_H2O
  R2_restored_C_black R2_restored_D_shore R2_restored_H2O) moved under the lanes' flock to
  runs/salterns_all/queue.refine.combined_031.gpureads.txt; the old queue is empty, so lane1/lane2 finish R2_A_H2O and
  R2_B_D1 unchanged (CPU reads, as asked) and exit; units magp-refine-combined031-lane1g/lane2g wait for them, then run
  the new script with CPU_READS=0 on the new queue (same status/log files; fm_batch.sh unchanged). These 8 will have
  no CPU baseline (summary.cpu_before_gpu.json without reads); the CPU->GPU table uses the 13 that have one.
  FM GPU batch: 9 done + R2_A_D1 in progress (started 10:37 PM CST).
- ~11:00 PM CST 12-07: the prFBA Kaiju session is building taxfold (Andrew ~11 PM CST: fold abundances of reads/clusters
  that fail to form MAGs into MAGs of the same taxonomy). New files only, branch taxfold, read-only on R2A_B_H2O.v2.
  I said no collision, and flagged: no refdb.manifest_info()/fragments.estimate(); the pilot's pool predates clusters_v3;
  the pilot's reads are CPU while production is GPU (more LOW_IDENTITY); tiers uncertified; GTDB-Tk namespace and the
  reassembly_2026 name hazard for abstained MAGs.
- 12:16 AM CST 12-08: handover check. lane1 finished R2_A_H2O 10:47 PM CST and exited ("queue empty; lane done");
  lane1g started 10:47 PM CST ("queue ...gpureads.txt; CPU_READS=0") and runs R2_B_D2 with --no-reads (refine done
  5,200 s, in checkm1-final; recruit not reached yet). lane2 still on R2_B_D1 (CPU reads, as asked; started 10:35 PM
  CST); lane2g waiting on it. Old queue empty; 7 left in the gpureads queue. FM GPU batch: 12 of 21 done (R2_A_H2O
  10:59 PM CST), waiting for R2_B_D1's lane DONE. At the 8:20 AM CST check: confirm lane2g took over, and that
  R2_B_D2's recruit/summary.json has no CPU read section before its GPU import.
- 7:50 AM CST 12-08: Andrew (~12:10 AM CST, relayed by the Kaiju session): "ensure that the reads/contigs are hit against
  the probabilistic genomes of MAGs instead of just the MAG contigs themselves in steps 6-9". Not implemented; options
  put to Andrew in analysis/probabilistic_genome_hits/README.md. Step 6 already searches each MAG's own reference
  (its probabilistic genome's DNA); contigs credit through it at 0.95; reads only at t_species 0.995. 37 salterns runs:
  RECRUITED 3.85 M; LOW_IDENTITY best-hit on the MAG's own reference 7.40 M at >= 0.95 (5.00 M at >= 0.98); on the
  MAG's own contigs 0.78 M; other 0. Recommended (B): separate reference-level credit in [0.985, 0.995) from stored
  calls (no reclassify, no cluster.py edit), pairs leave step 8's pool; choose one of (B)/(C)/taxfold species fold.
  HOLD step 8 production on the salterns runs until Andrew answers (it redefines "all uncredited reads").
- 8:20 AM CST 12-08: ALL 39 salterns combined_031 runs DONE (lanes ended 7:54 / 8:00 AM CST, queue empty) and on GPU
  read calls: FM batch ended 8:05 AM CST (21/21, no FAILED/SKIPPED); audit_reads.py 39/39 OK
  (analysis/decision2/files/audit_reads.tsv). CPU->GPU on the 13 FM samples with a baseline: RECRUITED -0.27% to +4.78%,
  per-MAG max 7.5% (G4 band); 8 skipped-CPU samples have no baseline. FM GPU released to documents-b0. Next, waiting on
  Andrew: (1) probabilistic-genome credit option A/B/C (analysis/probabilistic_genome_hits/README.md) -> then step 8;
  (2) novel-DB membership C vs C + B-self, and a GTDB-Tk slot on FM (lanes are done, so FM's RAM is free now). The
  final-bin novel count (collect --stage final, search vs out/keep + reps, provenance, classify, annotate) can run now
  that all lanes are DONE: it is within the approved novel-db task.
- 8:20-8:49 AM CST 12-08: FINAL novel-MAG count of record done (analysis/novel_mags/RESULT.md "The count of record").
  collect --stage final: 485 abstained of 1,394 final MAGs (83 byte-identical to iter0, 402 strict subsets of their
  iter0 bin, so no unseen contigs). New: novel-db search-keep (skani DB of the 60,154 kept genomes,
  /mnt/warm/clearinghouse_full_2026-12-06/keep_skani; ids = full_ref_id; cache clearinghouse_keep). Checks K0-K3 PASS
  (control: 398/398 qualifying full-search hits reproduced). Final: A 0 / B 150 / B-self 258 / C 77 (KEEP C 43, HQ C 3;
  declared B 408 / C 77). C 79 -> 77 (one now built, one to B at AF 15.22). Annotation complete (no new proteins).
  build still waits on Andrew (C 77 vs C + B-self 335) and GTDB-Tk on the members (FM, ~131 GB pplacer; FM is free now).
- ~10:20 AM CST 12-08: Andrew (this session): "proceed with the C+B-self pipeline ... separate accounting for reads that
  match precisely but also reads that match at a lower threshold for the sake of abundance accounting ... calibrated by
  maximizing the MAG quality and by maximizing capture of reads, respectively ... go through building the novel
  organisms, running GTDB-tk if needed on FM, and then add the novel organisms via KBDL for Chris to review."
  Recorded in DESIGN §12. 10:26 AM CST: unit novel-db-gtdbtk (tools/novel_db_gtdbtk.sh; 335 members, genome_id
  nmag_<sha[:16]>; out runs/novel_mag_db/gtdbtk; --scratch_dir /mnt/hot/novel_db_gtdbtk_scratch, --cpus 16
  --pplacer_cpus 4; MemoryHigh 80G, MemoryMax 100G, swap 0). FM then: 3 wetland-kbsteal MEGAHIT units (each capped at
  100 GB, peaks 5-50 GB) + wetland-kofam-fm, 200 GB available, so pplacer runs disk-backed instead of at ~131 GB RAM.
  Next: build --stage final --include-b-self after GTDB-Tk; KBDL upload for Chris; read-credit tier calibration design.
- 10:35-10:45 AM CST 12-08: KBDL staging for Chris (tools/kbdl_novel_upload.py; plan/upload/review; outputs gitignored
  under runs/novel_mag_db/kbdl/). Upload ONLY: 15 private GenomeArchives (C keep 2 / C low 2 / B-self keep 9 / B-self
  low 2; members nmag_<sha16>.fna, byte-exact query FASTAs), verified like the wetland driver; per-member GET
  /objects/<KBDL content hash> = 404 (positive control: wetland canary hash 200). KBDL content-hash rule reproduced
  exactly on two wetland canary MAGs. NO KBDLBuildGenome, NO clearinghouse register: a build fixes caller + taxonomy
  for good; KBDL names by top skani hit at ANI > 95 with no AF gate (skani default min-af 15): under R232 it would name
  128 of 335 at species (6 with AF_q < 50) and register 207 as 'unk' (all 77 C). Note draft for Andrew to send:
  runs/novel_mag_db/kbdl/NOTE_TO_CHRIS_DRAFT.md (build params, Bakta vs our Prodigal+RAST as GenBank members, keep-only,
  a SKANIDB of species reps, visibility). Unit novel-db-kbdl-upload (token via StandardInput=file, never copied);
  tunnel = `ssh -O forward -L 18791:localhost:8791 poplar` on the existing ControlMaster (a new -M master needs auth).
- 10:43 AM CST 12-08: read-credit tiers E0 (analysis/read_credit_tiers/e0_emulation.py, unit read-tiers-e0): the P tier
  at 0.995 emulated from reads_all.reads.tsv.gz (best_identity >= t, best + tied genomes on one leaf, a plan.json
  target's leaf) reproduces RECRUITED pair for pair (R2A_B_H2O 184,570/184,570, 0 extra; first 9 R1 runs exact).
  All 39 runs: 3,988,896/3,988,896 RECRUITED pairs reproduced, 0 extra, 0 mag mismatch (E0 PASSED 10:48 AM CST;
  e0_emulation.tsv). Calibration arms wait for Andrew's OK on the objectives (README §3).
- ~11:15 AM CST 12-08: Andrew CONFIRMED the tier objectives (README §3: Q = c − 5f for t_P; net capture, "more correct
  than not", for t_L; reads go to the best-fitting MAG among all hits). Next: build the held-out and leave-MAG-out arms
  (6 samples, FM, GPU classify) per README §4.
- ~11:35 AM CST 12-08: README §7 frozen before any arm output (f5e1a53). Arms code fd6c824 (credit_rule.py = the E0
  rule shared by arms and production; arms.py; run_arms.sh), unit read-credit-arms on FM from 11:34 AM CST, work
  /mnt/hot/read_credit_tiers, log arms.log. Sets: M = 25/25/25/21/15/14; no two test MAGs in any sample reach skani's
  reporting floor (positive control: concoct.bin.051_sub vs its grouped ref 98.3), so A/B follow crc32 order alone.
  R2_B_D2 labels: 3.18 M pairs labelled to M; held-out 305,940 own pairs, leave-out 2.0 M after the 100k cap.
  NULL ARM PASSED 11:40 AM CST: 200,000 pairs, 0 differences (status, best_genome, best_identity, tier) vs the stored
  production calls. Added before any leave-arm calls (advisor): support_target.py (closest TARGET-leaf genome per
  left-out MAG next to the frozen any-genome guard; thin target support = t_P unsupported, tell Andrew) and
  production_tiers_report.py (P/L pairs per run from the stored calls). GTDB-Tk on the 335: class tree 2/8 at
  11:33 AM CST, ~35 min per tree (pplacer mmap 75 GB under MemoryHigh 80G; not raised: other heavy FM jobs running).
- 12:29 PM CST 12-08: read-credit arms DONE (README §8). Frozen rule: t_P 0.96, t_L 0.94 (bootstrap 0.96 in 910/1,000;
  guards none). Post hoc via support_target.py: only 9 of 125 left-out MAGs have a CREDITABLE (target-leaf) genome at
  ANI >= 85 (frozen guard counted decoys: 69); f@0.96 is 3.55% for those vs 0.42% for the 111 distant ones; per
  stratum t_P 0.98 (congener) vs 0.94 (distant). Max-min over strata (mix-free): t_P 0.98 (840/1,000), t_L 0.96.
  Production: 0.96/0.94 -> P 11.31 M, L 1.90 M; 0.98/0.96 -> P 9.13 M, L 2.18 M (RECRUITED today 3.99 M; 726.3 M
  unbinned pairs). ASKED Andrew to choose; step 8 stays held; taxfold (Kaiju session) must fold only non-tier pairs.
- 12:57 PM CST 12-08: post hoc (posthoc.py; advisor's checks) corrects the 12:29 entry. Max-min = the congener optimum
  (not mix-free); congener evidence concentrated (top MAG 34%, top 5 79% of false pairs at 0.96, cut 85). False credit
  is half relatives (genome-wide, at 0.96-0.99, removable by t) and half shared sequence through grouped references
  (subset of contigs, often exact: mis-binning or mobile elements; no t removes it). Today's 0.995 = EXACT MATCH (no
  identity between 0.9934 and 1.0). Arm rates do NOT transfer to production (two-point fit needs 1.03 billion foreign
  pairs > 726 M pool), so production purity of any P tier is unmeasured. Asked Andrew: frozen 0.96/0.94, post hoc
  0.98/0.96, or more arms first. Nothing implemented; step 8 held; taxfold not messaged.
- ~1:35 PM CST 12-08: Andrew chose OPTION C ("yes, proceed with option c and report back with those results"). §9 rule
  frozen ~1:40 PM CST before any extension output (6624cac): worst case over congener/distant strata (closest
  creditable genome ANI >= 85), all runs pooled; dry run on the original 6 reproduces 0.98/0.96 with the congener
  guard firing (9 < 20). Units read-credit-ext-prep0/1 + read-credit-ext-gpu from 1:42 PM CST (31 runs, 280 MAGs;
  log /mnt/hot/read_credit_tiers/ext.log). Tiers still NOT implemented; step 8 held; taxfold not messaged.
- 2:12 PM CST 12-08: GTDB-Tk on the 335 DONE (exit 0; all 335 classified, 304 bac / 31 ar): species 128 (all B-self,
  ANI screen), genus 144, family 41, order 18, class 4; 22 warnings. `novel-db build --stage final --include-b-self`
  2:16 PM CST: 335 genomes, 210 species clusters (155 with keep), 261 keep, 120 HQ, gtdbtk_matched 335.
  review_manifest.tsv written. NOTE_TO_CHRIS_DRAFT.md filled; its AF claim was WRONG and is corrected: GTDB-Tk calls
  the same species as KBDL's rule for 127 of 128 (5 of the 6 AF_q < 50 agree; the one disagreement has AF_q 15.7).
  Note ready for Andrew to send; nothing built or registered in KBDL.
- 3:02 PM CST 12-08: OPTION C DONE (README §10): 31/31 runs, none left out; 37 runs / 405 MAGs pooled. Frozen §9 rule:
  t_P 0.98, t_L 0.96 (bootstrap 995/1,000 and 951/1,000; replication on the 31 new runs alone 0.98/0.96; leave-one-
  congener-out 17/17 at 0.98; cut 80 with 28 congeners 0.98/0.96). Guard FIRED: 17 congener MAGs < 20 (reported, not
  overridden; all 39 runs used, so only a new design such as cross-sample arms could reach 20). §7 pooled rule on the
  same data: 0.95/0.94; worst case costs the distant stratum (95% of pairs) Q 0.732 vs 0.780. False pairs at >= 0.96
  (all 37 runs, 181,486): 29.8% exact (no threshold removes them), 57.4% via grouped references (61% exact when
  reference-only, 2% when own-contig-only). Congeners mostly partial relatives (AF_q 2-33%; one genome-wide).
  Production at 0.98/0.96: P 9.13 M, L 2.18 M (purity unmeasured). (Corrected 3:10 PM CST after advisor review.)
  Reported to Andrew; implementing the tiers, telling taxfold, and releasing step 8 wait for his go.
- ~7:35 PM CST 12-08: Andrew ADOPTED t_P 0.98 / t_L 0.96 ("yes adopt the .98/.96 threshold ratio"). Implemented in
  recruit.py (README §11, DESIGN §12): cluster.py stays frozen, so a P or L pair is written RECRUITED with a new
  read_assignments column credit_tier (P / L); summary.json 'reads' gains credit_tiers (per-MAG P / L + ref_class,
  transitions). DEFAULT_PARAMS read_credit {t_P 0.98, t_L 0.96}; tests pass (test_core_io
  test_later_stage_names_are_the_drivers fails: clusters_v3 not in LATER_STAGE_DIRS; pipeline.py and runs.py are
  not touched by this change).
  Taxfold session told to hold until the rewrite is verified. Next: code snapshot, pilot re-import of one run with
  backups and the README §11 checks, then the other 38. Step 8 hold ends with the tiers; launching it is Andrew's call.
- 8:47 PM CST 12-08: READ TIERS LIVE on all 39 salterns combined_031 runs (README §11 re-import result). Pilot
  R2_B_H2O 7:56 PM CST; the other 38 in units read-tiers-reimport-1/2/3, 7:58-8:47 PM CST. Every run passes all 21
  checks (results/reimport/<S>.json). RECRUITED 3,988,896 -> 11,308,415 (P 9,127,691 / L 2,180,724). Step-8 pool
  722,214,507 -> 714,894,988 pairs. Only transition: LOW_IDENTITY -> RECRUITED (7,319,519). Gate applied and DB
  unchanged on every run. Snapshot prod_v3_2026-12-06 accepts all 39. Backups (1.3 GB) in
  /mnt/hot/read_credit_tiers/reimport_backup. Step 8 no longer held on the tiers; LAUNCH IS ANDREW'S CALL (sizing
  run / V1 first). Taxfold session told it may read the rewritten tables.
- ~12:15 AM CST 12-10: Andrew answered (AskUserQuestion): "Yes, sizing run first (Recommended)" (one sample's full
  uncredited pool first, then the other 38 on FM in lanes sized from the measured peak) and "Edit cluster.py
  (Recommended)" (step-8-only -N 1000; step 7 and the frozen studies keep -N 50; step 8 stops at top hits so k-means
  never runs; output labelled uncalibrated until step 8 is re-calibrated). LIFTED for this only: the cluster.py
  freeze. NOT approved: greedy cover inside cluster.py, any fragsearch.py edit.
  ~12:30-12:45 AM CST: "i think the 1000 cap should go to step 7 alignments as well, but perform a pilot test there
  to be certain" (pilot: analysis/step7_ncap, criterion pre-declared in its README before output); "gene DNA should
  be a part of all MAG genomes" (gene_seqs.py from the taxfold branch; separate verified pass, after the launch).
- 12:55 AM CST 12-10: step-8 -N 1000 committed (cluster.STEP8_N_CAP; refdb PRESET_EXTRA sr; read_arm pins its own
  -N 50 flags; DESIGN §9 note). Suite 1097 passed, 1 skipped, 1 deselected. calibration_label() 'uncalibrated'.
  Step-7 -N 1000 pilot map running (unit step7-ncap-pilot-map, R2A_B_H2O.v2, output /mnt/hot/step7_ncap_pilot).
- 1:02 AM CST 12-10: step-7 -N 1000 pilot PASSED its pre-declared criterion (analysis/step7_ncap/README.md Result):
  R2A_B_H2O.v2's 34,368 E1 fragments, control 100% unchanged, 2 of 368 capped changed (1 gained resolution, 1 other
  set), no missing lineages; cost equal (1,245 s / 28.9 GB vs 1,203 s / 33.3 GB). ADOPTED: fragments.E1_MM_EXTRA
  -N 1000 (in the E1 stage key). fragsearch.py, refdb's map-ont default and the length study keep -N 50.
  Length-study re-score at best_n 1000 is possible from the stored permissive hits: offered to Andrew, not run.
- 1:03 AM CST 12-10: gene-DNA fetch DONE: the 39 runs' 909 built MAG genomes have 250 source genomes; 114 hardlinked
  from the taxfold store, 136 fetched (0 errors) into /mnt/hot/mag_gene_seqs (gene_seqs.py from branch taxfold).
  Rebuild pass with DNA (new output dir, blanked-sequence equality check) comes after the step-7/8 launch.
- 1:21-1:46 AM CST 12-10: SIZING RUN SF2_A_H2O (unit magp-s78-SF2_A_H2O, snapshot s78_n1000_2026-12-10, launcher
  analysis/step78_launch/s78_one.sh; sampler unit magp-s78-sampler-SF2_A_H2O -> /mnt/hot/magp_s78/<S>.sampler.tsv).
  Attempt 1: pool 81,954 leftover contigs (E1 61,225 / E2 20,729); E1 -N 1000 done in ~20 min, peak 32.6 GB;
  then E2 skani REFUSED by fragments' guard (needs ~38 GB + 40 free; 73 GB available). FM MemAvailable during E1
  42-67 GB, ~73 GB idle-of-us: co-tenants gpusw pinned wetland index 65 GB (/dev/shm), gemflux-main 19 GB,
  unasm-wetland-fm/fm2 28 GB, wetland-kbsteal megahit x2 29 GB, kofam 5 GB. Relaunched 1:44 AM with a
  wait-and-resume loop on memory refusals only (bbd808f); E1 is not redone. Step 8's read map needs ~87 GB
  available (measured 46.9 GB peak + 40). FINDING FOR ANDREW: under the current co-tenancy FM fits neither E2 nor
  the step-8 read map, so lanes = 0-1 until wetland/gemflux memory frees; options in the report.
- 2:40 AM CST 12-10: GENE DNA DONE for all 909 built MAG genomes of the 39 runs (analysis/gene_dna README Result):
  909/909 accepted under the pre-declared checks (one check-code fix, documented as a deviation), every feature
  with DNA, cache untouched, 1.52 -> 4.83 GB, in /mnt/hot/mag_genomes_dna/<S>/. final/manifest.json still points
  at the sequence-less objects: the cut-over is Andrew's call; step-7 fragment genomes have no DNA yet.
- 2:14 AM CST 12-10: sizing run step 7 DONE for SF2_A_H2O (after one 10-min memory wait): 81,954 fragments, 29,007
  resolved (E1 24,353 / E2 4,654), 947 genomes all built; E1 ~20 min, E2+build ~20.5 min, peak 36.1 GB;
  fragments/ 3.8 GB. Step 8 (read map -N 1000) started 2:14 AM with 94 GB available.
- SIZING DONE SF2_A_H2O 4:47 AM CST 12-10 (largest pool: 28,067,444 pairs + 52,947 contigs; snapshot
  s78_n1000_2026-12-10). Step 8 to top hits, 2:14-4:47 AM (2 h 32 min, 36,092 CPU-s): pool 22 min; contig map
  19.7 min / 31.2 GB; read map 79 min / 28,664 CPU-s / 42.7 GB peak / PAF 2.83 GB; top hits 31 min. Split temp
  on /mnt/hot peaked at 60.9 GB (removed after merge); clusters/work 6.4 GB; fragments/ 3.8 GB (synth 3.5 GB).
  Top hits: read pairs 4,064,083 informative / 23,987,657 no_hit / 15,704 uninformative (59,047 capped, 7,950
  cap-uninformative); contigs 13,023 / 39,913 / 11; 12,838 genomes hit; mean top-hit set 1.60. Outputs:
  runs/salterns_all/SF2_A_H2O.combined_031/clusters/work/{tophits.npz,reads.paf.gz,contigs.paf.gz,pool.npz,
  targets.tsv}. Step-7 fragment genomes use 891 sources, 527 in neither gene-seq store. OTHER 38: Andrew's go.
- 4:50 AM CST 12-10: SLIP (mine): a read-only target-drift check called refdb.manifest(), which rebuilt
  cache/refdb/{manifest.tsv,manifest.stamp.json,filestats.tsv} (my never-write list). Content check: the same
  12,844 genomes as step 7 and step 8 of the sizing run mapped against; no file in cache/ref_contigs changed after
  01:20 AM; the stamp sha differs from step 7's (03d7978b -> 067352c2), but the genome set does not. Lesson:
  refdb.manifest()/RD.manifest() is NOT read-only (rebuilds when its stamp is stale); read targets.tsv instead.
  /mnt/hot/mag_genomes_dna: superseded pilot/check-bug outputs moved to _superseded/; runs39.txt is the list.
- 12:41 PM CST 12-10 (relayed by the taxfold session, FYI; their numbers, branch taxfold, uncommitted, awaiting
  Andrew): the G1m build after step 8 on SF2_A_H2O's sizing-run top hits takes 44.7 min wall, single-threaded,
  13.2 GB peak at full depth (10/2500 eligibility; 10,015 live genomes). For lane sizing, add it per run after
  step 8 (scaled by pool). Their check C0 (step-8 map vs MAG-target map agreement on step-1 refs) is 97.28% at
  SF2_A_H2O against a 99% bound (pilot 98.93%): 6,838 of 6,929 unequal pairs score higher on the MAG-target map
  (median +137 bp, about one mate). Possible mate loss in the 10^4-genome -N 1000 -p 0.5 map, NOT proven. For
  Andrew, together with the fan-out decision (details in taxfold mag_pipeline/analysis/cpg_assign/RESULT.md).
- ~9:50 PM CST 12-10: ANDREW'S ANSWERS. (1) "use the sequence-containing versions from now, and try to leverage
  the sequences to facilitate mapping" (cut-over to the DNA genomes + a mapping pilot). (2) "yes, add DNA to all
  generated probabilistic genomes" (step-1 MAG genomes, step-7 fragment genomes, step-8/greedy genomes; fetch the
  missing sources per need). (3) FAN-OUT APPROVED, CONDITIONAL: "after the above is addressed and the potential lost
  read question is resolved, the other 38 runs can be queued on FM, given a verified pipeline" (lost read = the
  taxfold C0 97.28% vs 99% mate-loss question). Questions also asked: did -N 1000 acquire more genomes; can the
  genome DNA hold both reference and MAG contig DNA; design a study aligning the GPU score scale to minimap2 AS.
  40 GB -> 20 GB floor: still unanswered, unchanged.
- ~11:10 PM CST 12-10: ANDREW'S ANSWERS (AskUserQuestion). (1) "Adopt -p 0.2, test contigs too": step 8 reads
  go to -p 0.2 (analysis/lost_mates: -p 0.5 changes 0.66% of informative pairs vs production rows; -p 0.2 = -p 0.01
  outside the capped stratum; C0 on the sample 98.36% -> 99.49%), and the same remap-and-replay test runs on step 8's
  contigs and step 7's E1 before the fan-out. (2) "One run first": the lane starts with the smallest run; the other
  37 follow only if its checks pass. (3) "Lower to 20 GB": FM's free-memory floor 40 -> 20 GB (CLAUDE.md,
  KEEP_FREE_GB in fragments.py / cluster.py / qc.py, launcher step-8 wait 87 -> 67 GB). LIFTED for this only: the
  cluster.py freeze (read -p and KEEP_FREE_GB). Taxfold [467e87] told; its cpg_prod hard-codes step 8's flags and will
  follow.
- 10:26 PM CST 12-10: lost-mates p_sweep done; gene-DNA fetch for SF2_A_H2O's 527 fragment sources done (0 errors);
  store /mnt/hot/mag_gene_seqs 3,597 genomes (2,820 hardlinked from taxfold's store).
- 8:22 AM - 8:42 AM CST 12-11: Andrew's 11:10 PM answers carried out (62e6975, pushed):
  - step 8 reads at -p 0.2 (cluster.STEP8_READ_P);
  - floor 20 GB (CLAUDE.md, KEEP_FREE_GB x3, s78_one.sh NEED_GB 67);
  - contig/E1 test declared as lost_mates Amendment 2 + addendum (direct -p 0.2 maps, because the map-ont emulation
    smoke test was not idempotent: 11% / 19% fewer rows on production's own rows).
  - On advice, before any output: a contig/E1 -p change is only RECOMMENDED to Andrew (not adopted), and the snapshot
    and lane wait for his answer if either set is non-benign. If both are benign, the lane goes.
  - Units lost-mates-contig-sweep (+2) on FM CPU; ETA about 10:15 AM CST.
  - Gate written: analysis/step78_launch/gate_lane.sh (lane on R2_C_D2, the smallest by reads, then verify_run.py,
    then /mnt/hot/magp_s78/lane37.txt with NEED_GB = max(67, peak + 20)).
  - Taxfold [467e87] told; asked whether it reads SF2's clusters/work (SF2's step 8 rerun at -p 0.2 is after the gate;
    plan: move fragments/ and clusters/ to /mnt/hot/magp_runs/SF2_A_H2O and symlink, keep the -p 0.5 work as
    work_p05_2026-12-10).
- ~8:50 AM CST 12-11: taxfold [467e87] replied:
  - renaming SF2's clusters/work breaks nothing of theirs;
  - cpg_prod.READ_EXTRA is now -p 0.2 (= cluster.READ_MM_EXTRA) and CONTIG_EXTRA stays -p 0.5;
  - map-mags refuses a PAF whose log shows other flags;
  - their SF2 outputs are stale.
  - They wait on (1) SF2's -p 0.2 step 8 (then they redo map-mags reads, hits, the G1m build and C0) and (2) the
    Amendment 2 contig outcome. I promised to message on both.
- 9:48 AM CST 12-11: lost_mates Amendment 2 RESULT (results/contig_sweep.json, README Result 3). The emulation
  controls failed (93.8% / 97.9%), so the decision rests on the real maps.
  - Contigs: production -p 0.5 changes 3.17% of informative contigs vs -p 0.01 (161 get another best genome);
    direct -p 0.2 changes 0.67%. No tested p meets 0.1%; -p 0.01 costs the same time and memory (2.85x rows).
  - E1: production 0.61%; -p 0.2 changes 0.070%, which meets the bound.
  - Both NON-BENIGN, so both go to Andrew; the snapshot and lane HOLD until he answers.
- ~10:20 AM CST 12-11: ANDREW (AskUserQuestion): contigs -p 0.2 (I recommended -p 0.01) and E1 -p 0.2 (recommended).
  Done: cluster.STEP8_P = 0.2 for contigs and reads (frozen-file edit approved by the answer); fragments.E1_P = 0.2;
  tests 1101 pass. Next: snapshot, gate_lane.sh (R2_C_D2 -> verify -> lane37), then SF2 (E1 + step 8 redo).
- 10:28 AM CST 12-11: snapshot s78_dna_p02_2026-12-11 (HEAD 2b0ac52; all maps at -p 0.2, floor 20, gene DNA on).
  - Unit magp-s78-gate running: gate_lane.sh on R2_C_D2, then verify_run.py, then /mnt/hot/magp_s78/lane37.txt.
  - SF2_A_H2O prepared for its redo at 10:30 AM:
    - fragments/ and clusters/ copied to /mnt/hot/magp_runs/SF2_A_H2O (sha256-checked) and symlinked;
    - the -p 0.5 state kept as fragments_p05_2026-12-10 and clusters/work_p05_2026-12-10;
    - fragments.redo(run, 'e1') cleared e1/ and synth/;
    - marker /mnt/hot/magp_s78/SF2_A_H2O.redo7 makes s78_one.sh pass --redo fragments.
  - SF2 was PREPENDED to lane37.txt (now 38 lines: SF2 first, for taxfold) and runs right after the gate passes.
  - Verify SF2 by hand afterwards (verify_run.py SF2_A_H2O --snapshot s78_dna_p02_2026-12-11).
- ~10:31 AM CST 12-11: taxfold [467e87]: cpg_prod CONTIG_EXTRA = -c -N 1000 -p 0.2 (= CONTIG_MM_EXTRA at 2b0ac52), READ_EXTRA
  = CONTIG_EXTRA + --secondary=yes --frag=no; its old -p 0.5 SF2 maps are refused. It waits for my message that SF2's
  tophits.npz is written, then redoes targets, map-mags, hits, the G1m build and C0 through the symlinks.
- ~12:00 PM CST 12-11 (received): taxfold [467e87], at Andrew's request (~11:10 AM, "apply the same clearinghouse and QC to the
  greedy-derived probabilistic genomes"):
  - greedy G1m genomes go through main's cluster-pool and clearinghouse unchanged, via a shadow run dir
    (taxfold cpg_pool.py; outputs in /mnt/hot/prfba_taxfold_runs/_cpg_pool/<S>/).
  - Pilot R2A_B_H2O.v2: greedy 2,079 genomes, 0 pooled (k-means pooled 1: cluster.0027 -> greedy.0021 misses KEEP by
    0.34 pt).
  - I checked that both stages write only inside the shadow (<run>/pool, <run>/clearinghouse) and asked them to start a
    run's shadow only after lane.status shows rc=0 for it.
  - OPEN for Andrew: whether greedy becomes a driver stage, or cluster-pool / clearinghouse read tophits.npz directly.
    Not changed mid-lane.
- ~12:05 PM CST 12-11: taxfold [467e87] added a lane guard: its run_sample.sh refuses a run unless its last lane.status
  line has "<S>: rc=0" (tested on R2_C_D2: refused).
  - Its shadow's memory at production scale is unmeasured (the 9 GB figure was the 2 M-fragment pilot; SF2 has
    ~28 M); it will measure on R2_C_D2 first.
  - I asked for a MemoryMax unit, started only when MemAvailable covers the cap + 20 + 47 GB while the lane is in
    step 8.
- ~12:10 PM CST 12-11: taxfold shadow guard done:
  - MemoryMax=${CAP_GB}G unit;
  - starts only if MemAvailable >= CAP + 20 (+47 while the lane's current run is in step 8); tested.
  - I asked it to scale CAP_GB by pool size (R2_C_D2 is the smallest run; SF2 ~28 M pairs).
- ~12:10 PM CST 12-11: taxfold run_sample.sh now sets its cap from pool size (CAP_BASE_GB + CAP_PER_M_GB x n_pool / 1e6)
  and refuses a smaller CAP_GB. Fit from measured runs only: pilot 2.0 M pairs -> 9.1 GB, then R2_C_D2, then a
  mid-size run; SF2 last. Shadow checks every input before it writes. No reply needed.
- 12:31-12:39 PM CST 12-11: R2_C_D2's step 7 was slow: BV-BRC timed out twice on source 2833524.3, so its genome was
  built without DNA (the gate would have failed it), and slow fetches (~2 min per genome) left 126 sources pending.
  - s78_one.sh (atomic replace): after step 7, re-fetch any missing_sources (3 rounds) and resume step 7.
    fragments rebuilds exactly those entries.
  - New unit magp-dna-prefetch (analysis/step78_launch/prefetch_dna.py): fetches each lane run's selected sources,
    6 at a time, as soon as selection.json.gz exists.
  - Gate stopped at 12:38 and relaunched with the same command. R2_C_D2's step 7 resumed and rebuilt 2833524.3 with
    its DNA at 12:39.
- ~1:30 PM CST 12-11 (received): taxfold [467e87], at Andrew's request (~1:25 PM, "relieve the cpu limitation on poplar
  now that it's less subscribed, so run the clearinghouse jobs"):
  - stopped the Dec 5 waiter (tmux ch_step8_skani) and started R2A_B_H2O's step-8 no-hit contig skani on poplar
    directly at 1:28 PM (8 threads, nice 10; gtdb_r232, then novel_reps).
  - Its queries are byte-identical to runs/R2A_B_H2O.v2/clearinghouse/contigs/queries.fa.
  - Its unit cpg-pool-ch-fetch copies the hits into its shadow when the search is done.
  - OPTIONAL for me: copy the same hits_*.tsv.gz into runs/R2A_B_H2O.v2/clearinghouse/contigs/ and run
    `clearinghouse summarize` (the retired k-means pool's summary).
- 2:19 PM CST 12-11: GATE PASSED. R2_C_D2 verify ok (/mnt/hot/magp_s78/R2_C_D2.verify.json):
  - placement: symlinks to /mnt/hot; root growth 188 KB;
  - gene DNA: 1,019 / 1,019 genomes, 3.4 M sequences equal the store, 4 below 95% DNA listed for review (0.83);
  - flags: -p 0.2 on all three maps;
  - tophits: 2,847,210 clustered / 9,302,420 no_hit / 3,346 uninformative (pool 12.1 M pairs);
  - memory: read map 39.4 GB, 2,597 s; contigs 33.7 GB; E1 28.6 GB; step 8 1 h 31 min.
  - NEED_GB stays 67.
  - fragments/ is 14 GB with gene DNA (SF2 was 3.8 GB without); /mnt/hot 875 GB free; the lane stops under 150.
  - The rest started at 2:19 PM with SF2_A_H2O first (its redo: E1 at -p 0.2 under way). Taxfold told; it waits for
    SF2's tophits.
- ~2:22 PM CST 12-11 (advisor follow-ups):
  - pipeline.py --min-free-gb default 40 -> 20 (live tree; the snapshot is untouched, the lane's stages guard
    themselves).
  - s78_one.sh (atomic): record-only verify_run.py after every run (<S>.verify.json, "verify: ok|FAILED" in <S>.out);
    du of the symlinked dirs fixed. SF2's instance predates this: verify SF2 by hand.
  - TODO after SF2: confirm reads -p 0.2 on SF2's REAL reads.paf.gz. Extract the 200k-sample rows (p_sweep.py prod
    logic) and compare decisions with the emulated 0.2 arm and the permissive map, plus the rows against the
    predicted +26% over 137.07 M. Until then the read -p 0.2 effect is "predicted from emulation".
  - /mnt/hot capacity: R2_C_D2 used 17 GB (14 GB fragments/ with DNA + 3.2 GB clusters/). 38 runs x 17-22 GB is
    ~650-840 GB against 875 GB free minus the 150 GB stop (~725 GB), so the lane may stop near the end. /mnt/cold has
    926 GB free and /mnt/warm 654 GB. Andrew to decide (move finished runs' fragments/ to /mnt/cold, or lower the
    stop).
  - Asked taxfold whether its G1m build attaches gene DNA and reads the DNA versions of MAG genomes.
- 2:21 PM CST 12-11: taxfold's R2_C_D2 chain started (cpg-R2_C_D2-<step> units with MemoryMax: map-mags 24G,
  hits 16G, build 32G, pool 40G; the pool step waits for >= 60 GB, or >= 107 GB while the lane is in step 8).
- ~2:23 PM CST 12-11: taxfold answered on gene DNA. The G1m production build writes NO genome objects: genomes.tsv,
  assignment.parquet and fold tables only; no synth.build or gene_seqs.patch.
  - Its maps use plain sequence (final/bins/*.fa contigs, recruit/db/inputs/refs/<gid>.fna).
  - In the shadow pool, MAG entries resolve to the DNA versions via cluster_pool._final_mags, and greedy entries are
    object_status deferred.
  - Objects with DNA would come from cluster_pgenome.build_genomes(gene_seqs_store=/mnt/hot/mag_gene_seqs) (pilot:
    99.92% of features).
  - OPEN for Andrew: build objects (with DNA) for all greedy genomes, or only for pooled ones (none so far).
  - Taxfold also gates on "verify: FAILED".
- 2:42 PM CST 12-11: SF2_A_H2O's redo failed in step 7 (rc=3) after E1 at -p 0.2 finished (332,616 PAF lines, 1,397 s,
  peak 28.6 GB). Its 12-10 e2/search.json carried a key over the skani DB path, which lies inside the code snapshot
  (runs/code_snapshots/s78_n1000_2026-12-10/...); the new snapshot's path gave another key (StaleStage 74cd9a49d0c2013a
  != 4a8a916c918d30cf), although the database is the same GTDB r226. The lane went on to R1_A_D1.
  - 2:46 PM CST: stopped magp-s78-gate (R1_A_D1 was 4 min into E1; its .mm2split.1248728 temp, 83 MB, is left),
    cleared SF2's e2/ with the snapshot's fragments.redo(run, 'e2'), and relaunched the lane as magp-s78-lane
    (lane.sh, same snapshot and lane37.txt, NEED_GB=67). SF2_A_H2O runs first again: pool and the new E1 kept, E2
    rerunning (skani, CPU), then the build and step 8. R1_A_D1 and the rest follow.
  - Only SF2_A_H2O had step-7 output from an older snapshot; the other 37 start fresh, so the lane is not exposed.
  - OPEN (code, not changed mid-lane): fragments' e2 key names the DB by path, so any new code snapshot makes every
    finished run's E2 stale. Keying it on the DB's content (a stamp of its files) would fix that.
- 2:50 PM CST 12-11: lost_mates Amendment 3 declared before output (9730973): SF2_A_H2O's production -p 0.2 read map
  against Result 2's permissive map (criterion <= 0.1% of informative pairs, main stratum), with identity checks first;
  real_p02.py extract + score once SF2's step 8 is done. Smoke test on the old data reproduced Result 2 (production
  -p 0.5 vs permissive 0.66%) and found that production's new E1 at -p 0.2 equals Result 3's direct map on all 30,629
  fragments.
  - Correction (2:52 PM CST, b34a471): the row prediction above ("+26% over 137.07 M") was over the emulated 0.5 arm.
    Over production's -p 0.5 rows it is 1.170, so ~160 M lines (+17%).
- 3:24 PM CST 12-11: Andrew (~3:15 PM): "yes, move files to other drives as is necessary for runs to complete". Unit
  magp-hot-room (analysis/step78_launch/hot_room.sh; log /mnt/hot/magp_s78/hot_room.log): copies
  /mnt/hot/read_credit_tiers (315 GB, the finished 12-08 tier study) to /mnt/cold, checks it (rsync dry run on sizes
  and mtimes, equal entry counts: complete, not a content hash), swaps in a symlink. Then, while magp-s78-lane runs,
  moves the fragments/ of finished lane runs to /mnt/cold/magp_runs/<S>/ (symlink back) whenever /mnt/hot < 250 GB.
- 3:40 PM CST 12-11: Andrew asked for the gene capture and phenotype of greedy genomes and their GEMs against folding
  their abundance into the closest QC-passing MAG. analysis/greedy_vs_fold/README.md declares the test before any
  model is built. Step 0 on R2_C_D2: 75% of the greedy mass stands after the genus fold; its nearest QC-passing MAG
  shares only a family for 14.5%, order 9.3%, class 11.8%, phylum 15.7%, no phylum 46.3% (21% of it archaeal, all 22
  MAGs bacterial).
  - Step-8 targets_digest (cluster.py) hashes the snapshot's target PATHS, like fragments' E2 key: R2_C_D2 c7f26d...
    vs SF2's old 4b0b88..., same files. A new snapshot would make every finished run's step-8 maps look stale.
- 4:16 PM CST 12-11: SF2_A_H2O's step 8 was refused by the read-map memory guard at 4:05 PM. After the 32-min
  contig map, 57 GB were available; the guard needs 39.2 + 20. s78_one.sh had no retry, so rc=1.
  - s78_one.sh now retries a step-8 memory refusal: it waits for NEED_GB, then reruns (28cd853; atomic replace).
  - SF2_A_H2O.redo7 removed, since step 7 was recorded done at 3:05 PM.
  - R1_A_D1 was stopped 11 min into E1 and requeued, and magp-s78-lane relaunched.
  - SF2 started step 8 at 4:26 PM. Its read map started ~4:54 PM; the guard passed this time.
- 5:15 PM CST 12-11: greedy_vs_fold Amendment 2.
  - The FM GEM run (greedyfold-run, 80 GB gate) was stopped after building nothing: the lane holds FM's memory.
  - A scorer dry run found that v1's g picks rested on spurious skani hits (AF_query 0.02-0.15%).
  - Plan v2 uses the MAG validation's AF_query >= 15% gate: 64 organisms, 211 models, plus 6 identity rebuilds.
  - The builds move to TF (~/tf_runs/greedyfold, venv ~/venvs/greedyfold pinned to FM's versions, nice 19). The full
    run starts only after two identity rebuilds match the FM-built main records.
- 12:28 PM CST 12-13: FM's root disk filled. Cause: the wetland kbsteal MEGAHIT run SRR10968224 (work dir on /; it is
  owned by the "Job status across machines" session, not ours). R2A_B_D2 failed in step 7: ENOSPC on genome-cache
  writes, 3 keys built 'failed', then the driver's pipeline.json save. The lane then failed the next 23 runs with
  rc=3 in about 1 s each (the driver's first save hit ENOSPC) and wrote "lane done" at 12:29:21. magp-hot-room exited
  at 12:38. The taxfold session reported it at 4:30 PM CST.
  - Nothing was damaged. Every pipeline.json parses (atomic_open), no temporaries were left, and the other 23 run
    dirs did not change. The failed .out/.err files and R2A_B_D2's fragments.log are in
    /mnt/hot/magp_s78/enospc_2026-12-13/.
  - lane.sh change (41475ae; reviewed by 3 lenses with adversarial verify):
    - before each run it waits for 10 GB free on the run dirs' disk (exit 7 after 48 h);
    - it retries a run that failed on a full disk, up to 3 times;
    - a run that exits 0 after hitting ENOSPC is recorded "<S>: rc=held", which holds the greedy chain;
    - its other lines start with "lane: ". Before this, a relaunch would have written "<S>: top hits exist; skipped"
      as the LAST line of each finished run and blocked taxfold's chains (review blocker).
    - Tests: tests/test_lane_sh.py, 16.
  - 4:58 PM: the job-status session added wetland-fm-diskguard. It SIGSTOPs MEGAHIT runs to keep 25 GB of projected
    space free on /, and stops them all below 10 GB. Its steal.py now gates new FM runs on / space.
  - 5:17 PM CST: magp-s78-lane relaunched (same command as 12-11: NEED_GB=67, snapshot s78_dna_p02_2026-12-11,
    lane37.txt, 16 threads), and magp-hot-room after it. 14 finished runs were skipped. R2A_B_D2 resumed: 365 keys
    were replayed, and the 3 failed keys rebuilt as 'built' at 5:18 PM. 23 runs to go after it.
- 12-15: the greedy stage is ported, reviewed and at parity on R2_C_D2 (branch greedy-stage bf7d540, pushed; not
  yet landed in the live tree). Details in analysis/greedy_stage/PLAN.md.
  - Bodies 951615d (after taxfold committed 8b0dd4b ~12:30 PM). Review fixes 2755319, 9cf2451, 3c9aeea; the live
    branch merged in (03941f0). Suite 1351 passed, 27 skipped.
  - Parity, unit magp-greedy-R2_C_D2 (3:18-4:33 PM): every output equals taxfold's chain (_cpg_prod/R2_C_D2 and the
    shadow). Downstream on the real run (pool/ and clearinghouse/ on /mnt/hot/magp_runs/R2_C_D2): cluster-pool's
    members digest and cluster_qc.tsv, and clearinghouse export's contigs/reads digests, equal the shadow's.
    Poplar hits not copied, summarize not run.
  - Build speed: 3720 s in the stage against 794 s for the chain on 12-11. FM's THP (madvise) compacts memory on
    each huge-page fault of numpy's madvised arrays. Same command side by side: 508 s with
    NUMPY_MADVISE_HUGEPAGE=0 (outputs identical), against >21 min and still in EM round 1 with the madvise. The build
    now runs with the madvise off (8fcfbb0). Taxfold was told; its chain is its call.
  - The lane remedies read the running lane from /proc: SF2_A_D2..SF2_C_H2O (rc=3 from 12-13, still in lane37.txt)
    read "a running lane will reach it again: wait".
  - 5:21-5:29 PM: the stage's own `no_numpy_hugepages()` wrapper checked on the same inputs: 453 s, AnonHugePages 0
    throughout, outputs equal to the parity build. The saving is up to ~50 min a build (a few minutes on
    unfragmented memory: the chain's 12-11 build took 794 s with the madvise).
  - The landing leaves the lane alone: s78_one.sh runs Python from its snapshot and calls verify_run.py with
    --snapshot (cluster/fragments/common from the snapshot); nothing under analysis/step78_launch or gene_dna, and
    none of common/cluster/fragments/gene_seqs/synth, changes. hot_room.sh runs no Python. Taxfold's chain runs
    cpg_prod/cpg_algos from prFBA-taxfold (run_chain.sh WorkingDirectory), but its pool step (run_sample.sh) runs
    `python -m mag_pipeline cluster-pool` and `clearinghouse local` from the live tree, and the landing changes
    __main__.py, pipeline.py, cluster_pool.py and clearinghouse.py: hence its PAUSE window.
  - Next: the landing (ff of the live tree) in a quiet window from taxfold (_cpg_prod/PAUSE; asked ~5:17 PM), then
    the switch-over per finished lane run, once the taxfold owner agrees. Both are coordinated, not automatic.
  - 9:38 PM: taxfold set _cpg_prod/PAUSE. The window opens when cpg-chain-R2_C_H2O (launched 9:30 PM, pre-THP-fix
    template) and its resume waiter end, ~2 h; taxfold messages then. Its position on the switch-over: option A
    (the stage takes every lane run without a _cpg_prod/<S>/chain.log); it stops cpg-queue-runner after the landing.
    Andrew has not answered A/B/C (asked 5:34 and 9:16 PM). SF2_A_H2O's run dir is already clean (clusters/work at
    -p 0.2 from the 12-11 redo; the -p 0.5 files in work_p05_2026-12-10 and fragments_p05_2026-12-10); the stale
    12-10 files are in taxfold's _cpg_prod/SF2_A_H2O, which the stage never reads.
  - ~10 PM: taxfold relayed Andrew's "decision 3" for the deferred object step: "only build the probabilistic genomes
    and associated taxonomies for the genome clusters with >1000 reads, but flag them nonQC passing and not to be
    confused with the passing genomes", and "keep all QC-passing MAGs unique" (no merging). Over taxfold's 26
    finished samples (production/greedy_qc.tsv, checked): 13,171 genomes with n_read_pairs > 1000 (62.3 M pairs,
    73% of greedy pairs), 2,485 reference sets; all 5 POOLED_MQ are above 1,000. I take it in the stage (object
    sub-step after cluster-pool; one builder that also reads a chain shadow); no builds until Andrew confirms the
    reading: pairs, strictly; the 1,786 'fold' genomes; taxonomy for the 2,622 no_gtdb_lineage; no GEMs.
    Design brief (read-only code map, workflow wf_d26ed711-48e): runs/greedy_objects_brief_2026-12-15.md. Main
    points: a new driver stage last in STAGES writing greedy/object/; BSG.build_for_asv with fresh .source_links
    (synth.build writes cache/genomes, so not usable); one object per genome_key (objects embed their key; ref order
    picks the DNA donor); never write pool/manifest.json (every key there counts as pooled); ~12-17 MB per object,
    ~155-224 GB for 26 samples vs 296 GB free on /mnt/hot -> size on R2_C_D2 (382 genomes) first, no bulk build
    while the lane runs.
  - Found: 143 of R2_C_D2's 1,019 step-7 objects have an archaeal lineage but domain "Bacteria" (the converter in
    codiffusion_bioreactor/bvbrc_to_kbase_genome.py takes domain from the first lineage level, "cellular organisms").
    Reported to Andrew; converter not edited (another project).
  - 10:30 PM: taxfold holds every fetch, hand resume and live-tree `python -m mag_pipeline` until my "landed".
    Taxonomy rule for objects (taxfold's answer): taxfold.cap_lineage(taxfold.gtdb_lineages(cache/refdb/
    lineages.tsv).get(top), tier), top/tier from fold_genus.tsv (species kept at species tier); NCBI ranks above
    family only if labelled NCBI. Missing gene DNA list: prFBA-taxfold/.../cpg_pool/production/
    missing_gene_dna_gt1000.tsv (61 refs).
  - LANDED 11:00 PM CST: taxfold's R2_C_H2O chain done 10:51 PM; landing gate (scratchpad landing_gate.sh) GO
    before and after; taxfold's go 11:00 PM. Live tree ff 85a1522 -> bf7d540 (hardware-aware-alignment-dispatch,
    pushed). `python -m mag_pipeline -h` lists every subcommand; R2_restored_H2O's --adopt --until clearinghouse
    dry-run plans identically from the live tree and the worktree (pipeline.json untouched); suite in the live tree
    1377 passed, 1 skipped (2 min 19 s). Taxfold told; its fetch hold released. No stage run on any salterns run
    until Andrew answers A/B/C.
- 12-16 ~1:25 AM CST: taxfold proposed profiling the clearinghouse's no-hit read pairs against a sylph DB of the
  78,132 novel reps too (Andrew asked for the DB 12-15): /mnt/warm/clearinghouse_db/novel_reps_sylph/
  novel_reps_c200.syldb (9.0 GB, sylph 1.0.0, -c 200, k 31; sha256 ba6e3993... in novel_reps_c200.syldb.sha256 beside it (my first listing cut it off with head -5); poplar copy
  /scratch/afreiburger/novel_reps_sylph/). Its proposal: several --sylph-db in one `sylph profile` call. That would
  move GTDB r232 shares in every summarized run (each read assigned once across both DBs), so it is a method change:
  put to Andrew with the alternative of a separate second profile (GTDB profile unchanged; B-self reps flagged by
  provenance). Test run R2A_B_H2O (~6 M no-hit pairs, CPU). Nothing wired yet.
- 12-16 7:02 AM CST: LANE DONE. All 38 runs of lane37.txt rc=0 with verify ok, plus the 12-11 gate run R2_C_D2
  (gate passed 2:19 PM 12-11): every salterns sample (39) has step 7 and step 8 to top hits at -N 1000 -p 0.2
  with gene DNA. Never an rc=held line or a hand clearing. Recovered failures:
  - 12-11: SF2_A_H2O rc=3 (its 12-10 E2 hits were keyed to the old snapshot's skani DB path; e2/ cleared) and
    rc=1 (step-8 read map refused by the memory guard, 57 GB free; s78_one.sh now retries) -> rc=0 7:23 PM;
  - 12-13 12:28 PM: another session's MEGAHIT filled /; R2A_B_D2 and 23 queued runs rc=3 in 20 s; lane.sh fixed
    (41475ae) and relaunched 5:17 PM; all 24 rerun to rc=0.
  Wall time 12-11 10:28 AM -> 12-16 7:02 AM: 4 d 20 h 34 min, including the 4 h 49 min stop on 12-13. SF2 runs
  took 1 h 36 min-2 h 28 min each. magp-s78-lane, magp-hot-room (exit 7:02 AM) and magp-dna-prefetch all inactive.
  /mnt/hot 282 GB free; hot_room could not move SF2_C_D2's fragments (/mnt/cold < 32 GB free; 19 GB free, 100%, checked 7:31 AM). Taxfold told; its
  PAUSE still set. Next: the greedy stage per Andrew's switch-over answer (A/B/C): 12 runs have no chain.log (3
  R2_restored, 9 SF2 incl. SF2_A_H2O); under A the stage takes them, under C taxfold's chain does.
- 12-16 10:28 / 10:32 AM CST: Andrew (typed in the taxfold session; verified in its transcript as human-origin
  messages, not only the peer's relay) approved amendment 11 for the build and chose switch-over B: the stage runs
  all 39 samples (the 12 without a chain + reruns of the chain's 27) "so that there is exclusively new pipeline
  content", and new vs old pipelines are compared. Taxfold stopped cpg-queue-runner 10:36 AM, PAUSE kept, keeps
  _cpg_prod/_cpg_pool for the comparison. Plan in analysis/greedy_stage/PLAN.md ("Switch-over B"): greedy only now
  (gate R2_restored_H2O, one SF2, then the rest; analysis/greedy_stage/greedy_lane.sh from snapshot
  greedy_B_2026-12-16), parity on the 27, then amendment 11 -> rebuild + cluster-pool + clearinghouse.
  /mnt/hot 260 GB free at 10:40 AM and falling ~7 GB/h (unasm_wetland_fm out/ + handoff/: 76 GB written in 90 min);
  the launcher waits for 40 GB.
- 12-16 10:58 AM CST gate R2_restored_H2O (greedy only, tol None, snapshot greedy_B_2026-12-16): rc=0, wall
  16:17, peak 4.9 GB (map 18 s, hits 554 s, build 370 s), C0 0.99995, 1,595 genomes, greedy/ 718 MB. Parity
  script analysis/greedy_stage/compare_chain.py: R2_C_D2 all_equal (/mnt/hot/magp_greedyB/parity/R2_C_D2.json).
  Amendment 11 port (worktree ~/Documents/prFBA-amend11-stage, branch greedy-amend11, uncommitted: taxfold's patch
  + greedy.BUILD stop_tol 0.001, build version 2, golden regenerated, suite 1355 passed / 27 skipped): the stage's
  build argv on R2_C_D2's hits gives files byte-equal to taxfold's _amend11_verify build (metrics equal but for
  seconds; stop_reason tolerance after round 4), 339 s, 8.6 GB. Landing waits on taxfold's commit, which Andrew
  must ask it for (or his OK for this session to commit the patch). 11:00 AM: SF2_A_H2O greedy started (unit
  magp-greedyB-sf2) as the SF2 memory test before the remaining runs go serially.
- 12-16 ~11:20-11:35 AM CST, Andrew (this session, typed), three decisions:
  1. No-lineage taxonomy: "if a probabilistic genome has no taxonomical hit in GTDB or elsewhere, then keep it null"
     (plus: are there ML classifiers to fill the void? literature search requested). Reading: the object's
     taxonomy comes from GTDB r232 + the novel reps (decision 2); with no hit anywhere it stays null with a status
     flag; NCBI names, if any, only in a separately named field (the brief's default), never mixed into GTDB names.
  2. Sylph (taxfold's 1:25 AM question): "always reference the novel database profile combined with GTDB" -> the
     clearinghouse reads step profiles against GTDB r232 (gtdb-r232-c200-dbv2.syl2db) AND the 78,132 novel reps
     (novel_reps_sylph/novel_reps_c200.syldb) in ONE sylph call (joint, each read assigned once), for all 39 runs
     under switch-over B. Method change: GTDB shares move vs the chain's profiles; state it as a confound in the
     old-vs-new comparison. Contigs already search gtdb_r232 + novel_reps.
  3. Greedy vs fold: "build greedy genomes and only fold them if they fail QC" -> settles cpg_pool's open case (a
     genome that both passes QC and folds): a fold candidate (fold_genus outcome 'fold', target a pooled MAG) folds
     only if its own cluster-pool QC fails; a QC-passing greedy genome stays its own genome.
  Not yet wired: (2) in clearinghouse.reads/local, (3) wherever the fold outcome is acted on; both before step 4.
- 12-16 ~11:40 AM-12:00 PM CST, Andrew (this session, typed), three more:
  4. "allow taxfold to commit at its own discretion. this is imperative to prevent further impediments in
     development" -> relayed; taxfold verified it in its own transcript and will commit amendment 11 and send the sha.
  5. "yes, run the poplar jobs" -> the skani contig search (gtdb_r232 + novel_reps) for the 12 runs with no chain
     (list_chpoplar.txt). Queue: analysis/greedy_stage/ch_poplar_lane.sh, unit magp-greedyB-chpoplar (12:01 PM),
     8 threads per run, one run at a time, under /scratch1/afreiburger/clearinghouse_greedyB/<S>; each waits for its
     greedy rc=0 in lane.status, exports from the snapshot with --clusters-subdir greedy, copies the hits back next
     to the export. Status: /mnt/hot/magp_greedyB/chpoplar.status. R2_restored_H2O: export 7 min, skani 6 min.
  6. "yes, fix the converter issue and derive taxonomy from something other than the "Cellular Organisms" entry of
     BVBRC" -> codiffusion_bioreactor/bvbrc_to_kbase_genome.py d4a2463 (on codiffusion's branch
     spieceasi-sparcc-comparison, local; codiffusion session told). domain and ranks now come from the NCBI taxdump
     through the genome id's taxid (fallback: BV-BRC taxon_lineage_ranks, then the domain name); the consensus is
     voted rank by rank from the domain down with no cross-source chimeras. R2_C_D2 re-aggregated: 143 of 1,019
     Archaea (was 0). Existing objects keep the wrong header until a repair is decided. Switch-over B stages do not
     import the converter, so parity is unaffected.
- 12-16 12:26 PM CST, Andrew (typed in taxfold's session; verified there as a human turn, 18:26:02 UTC), answering
  taxfold's point-5 options: "yes, A1.  yes, B1.   C1, just ensure that they are both always searched."
  - C1 SUPERSEDES this log's reading of decision 2 (one joint sylph call): reads get TWO SEPARATE profiles, the
    GTDB r232 profile unchanged (profile_gtdb_r232.*, same summary keys) plus a second one against the 78,132 novel
    reps, both always run, B-self provenance flagged. No joint call was built.
  - A1: no-hit contigs the build placed on a MAG with >= 500 bp aligned are credited to that MAG as a separate,
    flagged count (apart from step 6's credit) and leave the clearinghouse queries; below the bar they stay residual.
    MAG-placed read pairs stay residual until Andrew sets a read-pair bar (taxfold is measuring; 500 bp > a pair).
  - B1: step-8 no-hit fragments placed in greedy genomes lose greedy membership and go to the clearinghouse.
  - Where: format + clearinghouse level (build untouched), designed in workflow wm7ir50ue; landing 2.
  12:24 PM SF2_A_H2O greedy rc=0 (1:24:09, 13.3 GB). 12:26 PM chain lane (26 runs, pre-amendment snapshot, parity)
  started as unit magp-greedyB-chain; the 10 other no-chain runs wait for the amendment-11 snapshot. Fetched poplar
  hits are mirrored to /mnt/hot/magp_greedyB/hits_saved/<S>/ (unit magp-greedyB-hitmirror) because a re-export
  with a smaller query set deletes them. Amendment 11 committed by taxfold (f724dd9), merged in worktree
  greedy-amend11 with the stage port (golden digests equal to the earlier port's), suite running.
- 12-16 12:32 PM CST landing 1 = amendment 11 only: merge of taxfold f724dd9 (dbae3de) + stage port 6e934d7 (BUILD
  stop_tol 0.001, build version 2, golden regenerated, digests equal to the earlier port's) fast-forwarded onto the
  live branch and pushed. Suite in the worktree: 1639 passed, 1 failed = tests/test_build_e3.py tieset-guard
  provenance path (a worktree artefact: it records ../prFBA-amend11-stage/...; passes in the live tree).
  Snapshot greedy_B_a11_2026-12-16 (2.0 GB; validation/*/work linked, as in greedy_B_2026-12-16). 12:34 PM the 10
  remaining no-chain runs started from it (unit magp-greedyB-nochain, list_nochain10.txt, --until greedy), beside
  the chain lane. sylph trial (scratch, R2_C_D2 no-hit pairs, 9.27 M): novel-reps profile 46-55 s, 8.9 GB peak,
  8.67% of pairs detected, repeat equal up to the order of tied rows; GTDB profile 9 s, 4.2 GB, 11.75%.
  Landing 2 (A1, B1, C1, fold labels, taxonomy; format version 2) is being designed (workflow wm7ir50ue).
- 12-16 12:34 PM CST, Andrew (taxfold's session, verified human turn 18:34:54 UTC): "is it possible to do GTDB & the
  novel database combined but still flag whether a query hit GTDB or the novel database?  that would be the best
  option:  hitting both resources simultaneously but retaining knowledge of which organism hit which database"
  -> it is possible, so the reads profile is ONE joint sylph call over gtdb-r232-c200-dbv2.syl2db +
  novel_reps_c200.syldb with a per-row db flag (gtdb_r232 | novel_reps) + source + b_self; this supersedes C1's two
  separate calls (12:26 PM). Trial (scratch, R2_C_D2 full no-hit sketch, twice, -t 8): 43-56 s, 11.0 GB peak,
  same rows both times; 200 genomes, 16.14% of pairs (GTDB 112 genomes 10.20%, novel 88 genomes 5.94%); vs the
  separate profiles, 10 of 122 GTDB and 24 of 112 novel genomes drop out, none new. taxfold measured the same
  (10.4 GB). GTDB shares therefore change vs the chain (designed difference); the chain's GTDB-only profiles are the
  control on identical reads where reads_sha256 matches.
- 12-16 ~1:00 PM CST: converter lineage rule v3 (codiffusion 849e0c8 on top of d4a2463, both local, unpushed;
  Andrew's "fix the converter issue" ask): ranks from the NCBI taxdump via the genome id's taxid only when its path
  shares a name below the domain with BV-BRC's lineage, else anchored on the deepest uniquely named BV-BRC taxon.
  Fixes v2's 1733.* ids (M. tuberculosis given taxid 1733's lineage). R2_C_D2 re-aggregated: 143 Archaea / 876
  Bacteria, all names at species rank, 1 mixed-domain warning. mag_pipeline tests under v3: 1384 passed, 1 skipped;
  root tests 282 passed. No object built under v2 or v3; the lanes run --until greedy. Run provenance from today
  on may record a different converter sha mid-lane (snapshots import the live converter). Archaeal top references
  among greedy genomes: 3,228 of 13,171 (26 samples), 3,554 of 13,508 (27), not 3,173.
- 12-16 ~1:15 PM CST, Andrew (orchestrator session), answering the five archaeal-write-up questions:
  (1) "sure, put "unknown" for mixed kingdom organisms" -> converter lineage rule v4 (codiffusion d1d167c): sources
  spanning domains give domain/taxonomy/scientific_name 'Unknown' + warning + mixed_domain counts, even with a
  majority. R2_C_D2: 142 Archaea, 876 Bacteria, 1 Unknown. (2) "elaborate how ncbi is involved here. also if GTDB
  doesn't hit anything, then it seems impossible for its taxonomy to contribute at all" -> GTDB field stays null when
  the top reference has no GTDB record; proposal (open): the references' NCBI lineage in its own field, tier-cut,
  never copied into the GTDB field. (3) "keep this approach and flag the folded probabilistic genome that can be
  used later for simulated abundances" -> folds are labels only; the fold target is recorded as a flagged folded
  genome (landing 2, greedy_fold.py). (4) token in ~/.kbase -> KBase re-versioning after the objects are corrected.
  (5) "sure, push the codiffusion commits" -> d4a2463, 849e0c8, d1d167c pushed to codiffusion
  spieceasi-sparcc-comparison ~1:25 PM. Same message: "select the read-pair threshold that best yields the best F1
  based on the test assessments" -> F1 test on the read_credit_tiers arms (analysis/a1_pair_bar, workflow
  w2yajf197, started 1:25 PM).
- 12-16 1:58 PM CST, Andrew in taxfold's session (verified: human queued_command): "i agree with your proposed 96%
  threshold, given the comparative table above" -> A1 read-pair bar = coverage >= 0.8 AND identity >= 0.96
  (taxfold: 186,652 of 4,543,048 MAG-placed no-hit pairs over 27 samples, 4.11%). This later choice is the
  decision; the F1 test continues only as a check. Amendment-11 rebuild of the 29 tol-None samples (26 chain +
  R2_C_D2, R2_restored_H2O, SF2_A_H2O) queued after taxfold has each parity row and landing 2 has landed.
- 12-16 ~2:50 PM CST, orchestrator: Andrew's questions on the clearinghouse (workflow wkizt2tvx, verified; scratch q234/):
  (Q1) the ~99k converter-made objects on FM are NOT being corrected: nothing re-stamps them (0 of 434,918 files
  changed after 12:08 PM). v4 ledger: 99,034 recomputable (the 308 "missing" gids resolve in on-disk private caches),
  11,541 Archaea / 554 Unknown / 86,939 Bacteria; domain changes in 12,051 (102 GB), taxonomy string in all. The
  1,698 git-tracked codiffusion originals keep Andrew's recorded choice (domain recoverable from ASVset_taxonomies:
  54 Archaea, 38 mixed). Re-stamp = header splice (= parse+dump, = true rebuild) + manifest size/sha256 stamps +
  re-link all hard-link aliases (953 inodes per role; 931 pairs + 22 five-way groups). Blockers: ek_r14_chain's next
  start aborts on its 82 pinned targets (taxonomy changes in 82, domain in 1); a full re-stamp flips the default
  template for 645 objects (GRAM_POS rule, KNOWN_ISSUE_TAXONOMY.md); iter*/synth writes need Andrew's OK. Scope
  (domain-change ~12k vs all ~99k) waits on Andrew. (Q2) GTDB is in the clearinghouse (928,585 slots in 9,287
  archives; 908,238 distinct assemblies) and complements the novel reps (contigs 47/27/25 GTDB-only/novel-only/both
  over 3 greedy samples; reads: GTDB adds 0.3-7.5 points over novel alone, novel 0.5-4.4 over GTDB alone). Novel reps
  were built against r220, so 29.0% (CI 26.6-31.4, ~22,700) now fall in r232 species: the joint sylph db flag splits
  twin species arbitrarily (R2_C_D2: at most ~3.7 of novel's 4.4 points are species outside r232); landing 2 should
  drop or map duplicated novel reps. GTDB's contig credit is mostly r232-new genomes, many self-derived Bin Chicken
  MAGs. (Q3) a 500k stratified set: feasible (~1 poplar day, ~0.5 TB) but not worth building now; the full 5.8 M
  search bounds it and moved 38 of 491 abstained MAGs (24 to self-derived refs only). Clearinghouse slide added to
  both decks by prfba-68 (overview slide 9, update deck slide 48; code presentations/overview_clearinghouse.py, not
  committed here).
- 12-16 ~3:05 PM CST, orchestrator: the F1 check of the A1 read-pair bar (workflow w2yajf197: measure on 37
  read_credit_tiers samples, independent replication on the primary 6, adversarial verifier; all three codes agree
  exactly; analysis/a1_pair_bar/, uncommitted). F1 cannot pick the bar: the pooled argmax is cov any & id >= 0.92
  (F1 0.300, balanced precision 0.25, natural 0.06), only 0.006 above crediting every placed pair, its identity moves
  0.85-0.95 under every weighting/population variant, and in production it credits 88% of placed pairs, mostly pairs
  step 6 left uncredited at t_L 0.96. The 0.8/0.96 bar gets F1 0.015 (precision 0.53 balanced / 0.27 natural,
  recall 0.008). The truth set covers only MAGs with a grouped reference; 99.5% of argmax credit goes elsewhere. New
  in production: 159,106 of the 186,652 pairs credited at 0.8/0.96 (85%) go to one MAG, R1_A_H2O
  concoct.bin.027 (own_decoy, genus tier, not a test MAG; placed pairs' median identity 0.949), i.e. the upper tail
  of a related ~95% population. At 0.8/0.97: 35,638 pairs (0.78%), 839 MAGs, top MAG 30%, test precision 0.72
  balanced / 0.47 natural; at 0.8/0.98: 24,321 pairs, top MAG 42%, 0.81 / 0.65. Andrew's 0.96 decision stands
  until he answers; put to him with these numbers.
- 12-16 ~3:15 PM CST, taxfold (peer message; Andrew's adoption verified in taxfold's transcript, human queued turn
  20:30:02Z: "adopt the new distance-weighting methodology as the official prFBA method"): (1) the amendment-11 redo
  gate is count AND parity: 29 rows in old_vs_new/parity/, each with parity_exact true and empty parity_failures; a
  sample whose row is missing, false or has failures is HELD OUT of the redo (the redo overwrites its only tol-None
  build) until taxfold diagnoses it. R2_restored_H2O and SF2_A_H2O are new-only and preserved in _ovn_tolnone/, so free.
  (2) taxfold confirms the A1 numbers; the bin.027 share is new to it too; the 0.96 vs 0.97 call is Andrew's.
  (3) consensus vote adopted ~2:30 PM: taxfold ports it in a separate worktree; default stays union and the union path
  must stay byte-identical for mag_pipeline. The greedy-B snapshots SYMLINK the live select_references.py,
  build_synthetic_genomes.py and pfunc_estimator.py, so no merge into the live tree while any magp-greedyB-* unit runs.
  Agreed order: lanes finish -> taxfold merges (union byte-identity shown) -> landing 2 -> redo snapshot that COPIES
  those three files (pinned sha in provenance) -> redo lane.
- 12-16 ~3:45 PM CST, orchestrator: landing 2 implementation started (worktree prFBA-landing2, branch landing2 from
  26b23d5; workflow wzfy03lk8 = 3 builders + 3 reviewers + fix + verify) from the verified design (workflow
  wm7ir50ue; plan copied to /mnt/hot/clearinghouse_q234_evidence_2026-12-16/landing2_design/). Amendments to the
  design: format v2 carries A1_CONTIG_MIN_IDENTITY (default None) and A1_EXCLUDE_GATE_REVERTED (default False) so
  Andrew's answer is a constant flip; reads = joint profile + unchanged GTDB-only control; r232 twin label per novel
  rep (reads.joint split gtdb / novel with twin / novel beyond r232; contig taxonomy_status novel_rep:r232_twin);
  redo list from taxfold parity rows (exists, parity_exact, no failures); no NCBI field; no F1 bar. New question for
  Andrew (taxfold agrees it should be asked): contig A1 identity floor. With 500 columns and no floor, 25,472 of
  30,481 credited contigs (27 samples) are < 0.90 identity to their MAG, 12,663 were step-6 LOW_IDENTITY for that MAG,
  125 gate-reverted; R2_C_D2 median 0.868, 84 with species-level calls elsewhere. Recommended default: id >= 0.95 +
  exclude gate-reverted (~734 credited over 27 samples, fewer after exclusion). Redo snapshot pins the PRE-merge
  prFBA files (taxfold agreed): runs/code_snapshots/premerge_prfba_pins_2026-12-16/ (SHA256SUMS; blobs at 26b23d5).
- 12-17 ~7:55 AM CST, Andrew in taxfold's session (verified human queued turns 13:45-13:54Z): (a) A1 gate-reverted:
  "it's okay that the credited contigs/reads map to MAGs that they were QC-rejected from, as long as they are not
  added to the MAG but are just credited for the possible sake of addition in a simulation" -> A1_EXCLUDE_GATE_REVERTED
  stays False (A1 is a separate flagged count, never added to the MAG). (b) He asked for pros/cons of the proposed
  identity bars vs a lower one like step 8's 0.80 abstention floor; taxfold's sweep (taxfold b02aa49,
  production/a1_threshold_sweep.*): pairs cov>=0.8 at id 0.80/0.95/0.96/0.97 = 1,647,935 / 679,223 / 186,652 /
  35,638 (bin.027 95% at 0.80, 85% at 0.96); contigs >=500 cols at id 0.80/0.95/0.96/0.97 = 22,556 / 734 / 354 /
  159. Bars held at (0.80 cov, 0.96 id) pairs and no contig floor until he answers. (c) 7:45 AM: rebuild the
  deployments' probabilistic genomes with the consensus vote and upload to KBase after tests (taxfold's task).
  Chain lane: oomd killed magp-greedyB-chain at 6:31 AM (user@1000 memory pressure 50.1%, mostly unasm-wetland-fm);
  relaunched 6:48 AM as magp-greedyB-chain2 for R2A_C_D1/D2/H2O (list_chain_rest3.txt). Parity rows 26/29 exact.
- 12-17 ~9:50 AM CST, orchestrator: chain lane magp-greedyB-chain2 DONE 8:45 AM (R2A_C_D1/D2/H2O rc=0); taxfold's
  parity rows 29/29 pushed (taxfold f7076b4, fbb5694): all 27 chain samples parity_exact true, no failures; the 2
  new-only samples free. Amendment-11 redo gate met. Merge order: whichever of landing 2 / vote port is ready first.
  Andrew in taxfold's session (verified human turns): 9:25 AM "all of the deployments means every implementation of
  prFBA, including the MAG pipeline, unless there is compelling evidence to selectively apply this approach to some
  applications versus others"; 9:47 AM "proceed with E3 even for n=1" (+ a flux test of E3 vs p=1 at n=1). Split:
  taxfold = port knobs (stage 0 hard-coded to 16S DEFAULT_KNOBS), callers outside mag_pipeline, pre-declared GEM
  tests (witnesses: VOTE_MAG_ARMS_PREDECLARE.md sha256 d9ef6938...9b8f 9:34:40 AM; E3_N1_FLUX_PREDECLARE.md sha256
  47adc8fc...e4ed 9:48:57 AM); orchestrator = MAG-pipeline feedback map (workflow running) + step-1 vote shares
  (analysis/vote_scope, verified by two independent recomputes + adversarial review): shipped port is a no-op on
  step-1 genomes (810/909 fall back; 1 two-rep MAG differs); with ANI_KNOBS stage 0 the vote can change 88/909
  (9.7%; genus 79/296, species 7/591), never moves rank-1 off the rep; PGFam shared cache lacks 179/250 reps ->
  MAG caller should pass rep sets from cache/genomes. Cluster/fragment genomes (no decisions, up to 5 reps) get an
  equal-weight majority vote: the larger effect. Switch-over B redo unaffected (copies of pre-merge union pins).
- 12-17 ~11:05 AM CST, orchestrator: LANDING 2 LANDED. Branch landing2 commit 3569cad (base 26b23d5), merged into the
  live tree as a47236f and pushed. Before the commit, the verifier's minor findings were fixed:
  (M1) a clearinghouse re-export keeps an import's source and time in export.json's hits block;
  (M2) greedy_lane_redo.sh refuses a snapshot unless the four files in
  premerge_prfba_pins_2026-12-16/SHA256SUMS are in it as real copies (not links) with the pinned sha256, and the two
  clearinghouse tables are present. It logs the tables' sha256s at the start.
  (M3) The fourth r232 bucket (novel_reps_twin_unresolved: 61 reps, 0% in R2_C_D2) is kept as is; Andrew is told as an
  FYI.
  Test suites: worktree 1490 passed, 27 skipped; live tree after the merge 1516 passed, 1 skipped (MAGP_SKANI set).
  Taxfold's vote port has NOT merged; it waited for the snapshot. Its d100 port touches only top-level modules,
  deployment_d100/ and tests/. Its MAG amendment (synth.py, gene_seqs.py, gene_dna/rebuild.py, module list) comes to
  the orchestrator for review first.
  Redo snapshot runs/code_snapshots/greedy_L2_2026-12-17, made by tools/code_snapshot.sh from a47236f:
  - the four pre-merge pins are swapped in as copies (PINS.SHA256SUMS beside SHA256SUMS);
  - imports from inside it resolve to the copies, and the sha256s match;
  - no pinned file and no mag_pipeline module imports the port's other files (reweight_build_e3,
    upload_kbase_genomes, write_mapping_provenance, consensus_vote).
  Caveat: code_provenance's git_head names the live tree's HEAD. After the port merges, that HEAD is not the pinned
  code; the per-file sha256s are authoritative.
  Dry runs passed for all three gate samples. Gate run 1: unit magp-greedyL2-gate1 (11:03 AM), R2_C_D2, build mode,
  hits from taxfold's shadow. It runs alone. After it, and after its gate.json is checked against the landing-2
  verification numbers: SF2_A_H2O (build, saved) and R2_restored_C_black (format, saved). Then the lanes: build for
  the 26 chain runs plus R2_restored_H2O, format for the other 9 no-chain runs. Lists in /mnt/hot/magp_greedyB
  (list_L2_*); status in redo_L2/lane.status; job_watch purpose "Landing-2 redo".
- 12-17 ~2:30 PM CST, orchestrator: all three landing-2 gate samples passed, each with rc=0 and "gate ok" in
  redo_L2/lane.status; snapshot greedy_L2_2026-12-17, stop_tol 0.001.
  - R2_C_D2 (build, from taxfold's shadow; 55 min, peak 11.0 GB): equal to the verification run in every count.
    - A1: 1,484 contigs (3,059,375 bp, 39 MAGs) and 361 of 58,751 pairs. B1: 100 contigs and 106 pairs.
    - Export: 27,546 of 29,030. Joint profile: 200 genomes, 16.14% (r232 split 112/15/73).
    - Control share: 11.7559% vs the chain's 11.7538%.
    - Folds: 81, all FAILED_QC.
    - Stage records carry the pinned sha256s.
    - Taxfold's old-vs-new (taxfold 4ac3ad9): every layer ok. same_build true; 36 outcome changes, all B1.
  - SF2_A_H2O (build, saved hits; 1 h 33 min, 13.4 GB): equal to verification.
    - A1: 820 contigs (3,272,365 bp, 26 MAGs) and 27 pairs. B1: 79 contigs and 194 pairs.
    - Export: 39,092 of 39,912. Joint profile: 535 genomes, 8.624%.
    - One twin genome (0.026 points) moved from twin to gtdb_r232: the joint db's arbitrary twin split. "Beyond"
      is unchanged.
  - R2_restored_C_black (format, saved; 51 min, 11.1 GB):
    - A1: 1,052 contigs (1,989,251 bp, 52 MAGs) and 420 of 84,434 pairs. B1: 235 contigs and 198 pairs.
    - Export: 45,338 of 46,390. Joint profile: 156 genomes, 10.009%.
    - Folds: 121 candidates, all fold.
  Full lanes: unit magp-greedyL2-lanes (2:30 PM), run in sequence.
  - list_L2_build_saved (R2_restored_H2O), then list_L2_format_saved (9 no-chain), then list_L2_build_shadow (24
    chain).
  - HELD: list_L2_build_shadow_pilot2 (R2_B_D2, R2A_B_H2O). Taxfold's re-binning pilot (explore_ab, option b)
    reads their greedy/fragment_clusters.parquet and greedy_map.tsv. Start that list only after taxfold sends
    "pilot done with R2_B_D2 and R2A_B_H2O".
- 12-18 ~2:50 AM CST, orchestrator: redo lanes at 13 of 39 passed (rc=0 + gate ok), all 9 format samples done.
  - Build lane: 24 of 24 admitted at 12:30 AM; R1_A_D1 passed at 2:03 AM.
  - Taxfold released R2_B_D2 and R2A_B_H2O at 2:45 AM: its re-binning pilot is finished, and no reader of their
    greedy/ was found. They're queued as unit magp-greedyL2-pilot2 (/mnt/hot/magp_greedyB/run_L2_pilot2_after_lanes.sh).
    It waits for magp-greedyL2-lanes and runs only if lane.status ends with "lane: done"; both passed a dry run.
  - Reviewed taxfold's explore_ab/REPORT.md (options a/b; uncommitted, taxfold tree), before it goes to Andrew.
    - Confirmed: the floors (assembly and MaxBin2 1 kb; MetaBAT2 and CONCOCT 2.5 kb); arm R = landing-2 R2_C_D2
      queries.fa exactly; the 150 class B abstentions.
    - Resolved its open item 13: the INV vs R gap of 897 contigs = 797 below-bar contigs + 100 B1 contigs
      (185,613 bp = the "unexplained" 0.19 Mbp).
    - Flagged: its five-sample next step must wait for "gate ok" on those samples' redo. Adopting new MAGs writes
      final/ and mags_kept/, needs Andrew's OK, and should wait until switch-over B's old-vs-new comparison is
      closed.
- 12-19 ~4:15 AM CST, orchestrator: LANDING-2 REDO DONE. All 39 salterns runs have rc=0 and "lane: gate ok" in
  /mnt/hot/magp_greedyB/redo_L2/lane.status. The last, R2A_B_H2O, passed at 3:48 AM. No refused, held or failed
  sample.
  - Units: magp-greedyL2-gate1, magp-greedyL2-gate23, magp-greedyL2-lanes and magp-greedyL2-pilot2, all from snapshot
    greedy_L2_2026-12-17 (pre-merge pins copied in). Every build has stop_tol 0.001 (amendment 11).
  - 38.1 h of lane wall time; the longest run took 1.55 h, and peak RSS reached 18.1 GB (R2_B_D2).
  - The only waits were for taxfold's compare_old_new (by design). On FM CPU throughout; these stages have no GPU path.
  - Totals over the 39 gate.json files (A1 bar cov >= 0.8 and id >= 0.96 for pairs; contigs >= 500 columns, no
    identity floor; gate-reverted not excluded):
    - A1 credits 45,704 contigs (113,941,208 bp) and 191,658 of 5,283,787 MAG-placed no-hit pairs.
    - B1 removes 4,530 contigs and 6,946 pairs.
    - The clearinghouse export holds 1,310,951 of 1,356,655 no-hit contigs and 586,262,691 pairs.
    - Fold labels: 2,925 candidates, all failing QC, so all fold (flag only).
  - Provenance: samples whose git_head was stamped after 6:35:19 AM on 12-18 name 89face7 (the vote-port merge). Their
    files are the pinned pre-merge copies, and the per-file sha256s in the stage records are authoritative.
  - Next: taxfold's old-vs-new rows for the chain samples (switch-over B's comparison), then the report to Andrew.
    Still open with Andrew: the identity bars, the re-stamp scope, the 335-MAG probabilistic-genome forks plus the
    class B scope, and the KBase refs in tracked files.
- 12-20 ~10:50 PM CST, orchestrator: A1 RULE OF 12-20 LANDED (format version 3) AND THE 39-RUN FORMAT REDO STARTED.
  - The rule, Andrew 12-20 (CST), from the taxfold session's cards and messages:
    - 9:37 PM: read pairs need identity >= 0.92, at any coverage, with c > 0.
    - 9:39 PM: modeling credit goes only to QC-passing MAGs (keep_final 1 in final/refine_summary.tsv).
    - 9:49 PM: save the mappings to failing MAGs and clustered genomes.
    - 10:01 PM: move a fragment on a failing MAG to the passing MAG with the most own matched bases among those that
      clear the same bar. Ties go to build order and are flagged. A fragment with no such MAG is recorded only and
      stays a clearinghouse query.
    - Contigs are unchanged: >= 500 columns, no identity floor, gate-reverted contigs not excluded.
  - Code and tests:
    - c1923a3: six a1_bar.py constants; new route residual_mag_failed_qc; new a1_fragments columns; new
      b1_fragments.parquet; landing2_gate mirrors the gate and the move. 1528 tests pass; golden file regenerated
      (format outputs only).
    - 7d4d516 and 5796433: analysis/greedy_stage/l3_compare.py, which checks each redo against its format-2 records.
    - taxfold merged vote-default on top (558282e). It changes nothing under mag_pipeline/. I pushed it.
  - Redo setup:
    - Snapshot greedy_L3_2026-12-20, with real copies of the pre-merge pins (sha256 checked).
    - OUTD /mnt/hot/magp_greedyB/redo_L3 (redo_L2 kept). Format-2 records of all 39 runs in redo_L3/pre_format3.
    - Lists /mnt/hot/magp_greedyB/list_L3_*.txt.
    - All 39 kept hit tables were searched with the every-no-hit set, so there is no re-search.
  - Gate samples: R1_A_D1 and R1_A_H2O (shadow hits) and R2_restored_C_black (saved hits). All three have rc=0,
    "gate ok" and pass l3_compare.
    - Pairs on the placed MAG at the 0.92 bar equal a1_pair_bar's production counts: 63,206 and 2,632,797.
    - Old credit equals the 0.96 column: 535 and 160,610.
    - Contigs: direct + bar-passing on a failing MAG = the old credit.
    - Each run took 10-17 min and peaked under 11.1 GB. The sketch and both sylph profiles were remade.
  - The 36 others run as units magp-greedyL3-lane-a, -b (shadow, 13 + 12) and -saved (11), 8 threads each, on FM CPU
    (these stages have no GPU path).
    - magp-greedyL3-stopwatch touches redo_L3/STOP on any gate FAILED or non-zero rc.
  - Next:
    - l3_compare on all 39 into analysis/greedy_stage/l3/.
    - Check the sums: 4,009,623 pairs at 0.92 over the 27 chain samples; 45,704 old contig credit over the 39.
    - Send the totals to taxfold for RESULT.md.
- 12-21 2:35 AM CST, orchestrator: L3 REDO DONE.
  - All 39 runs have rc=0 and "gate ok"; the last finished at 2:29 AM. Nothing was held, refused or failed; the stopwatch stayed quiet.
  - l3_compare passes on all 39 (883bfba, analysis/greedy_stage/l3/).
  - Exact reconciliations:
    - 27 chain samples: pairs clearing 0.92 on their placed MAG = 4,009,623; old credit = 186,652.
    - 39 samples: contig credit plus bar-passing contigs on failing MAGs = the old 45,704; old pair credit 191,658;
      placed pairs 5,283,787.
  - New totals over 39:
    - Credit goes to the 1,054 QC-passing MAGs only.
    - Contigs: 30,852 (30,333 direct, 519 moved), 67.7 Mbp. Pairs: 3,946,888 (3,912,991 direct, 33,897 moved).
    - Recorded only: 23,868 contigs and 862,945 pairs. B1: 11,476. Fold labels: 2,925.
    - Queries: contigs 1,310,951 -> 1,325,803; pairs 586,262,691 -> 582,507,461.
    - R1_A_H2O__concoct.bin.027 holds 65.1% of the pair credit.
  - Moved contigs are credited at a median identity of 0.81 (no contig identity floor). Flagged to taxfold as a
    possible one-constant change.
  - Totals sent to taxfold for RESULT.md. Lane wall time was ~3.7 h; runs took 10-17 min and peaked at 11.1 GB, on
    FM CPU (no GPU path).
  - Still open with Andrew: the re-stamp scope; the 335-MAG forks F1-F4 and the class B scope; the KBase refs in
    tracked files; the DAS/GUNC rerun scope (sized 12-20).
- 12-23 6:44 AM CST: ended the transient timer magp-gate-status-fix (end-workers rule): all 39 refine.combined_031
  statuses read DONE, none reads "FAILED gate-state", no refine lane runs. To bring it back: `systemd-run --user
  --unit magp-gate-status-fix --on-calendar='*:0/15' /usr/bin/bash -c "mag_pipeline/tools/fix_gate_state_status.sh >>
  mag_pipeline/runs/salterns_all/logs/fix_gate_state_status.log 2>&1"` (absolute paths, from ~/Documents/prFBA).
- 12-24 1:50 AM CST: CheckM1 keep floor LANDED (63fbe40): a kept MAG must also be >= 30% complete by CheckM1 (Andrew
  1:09 AM CST in the taxfold session, "the mild rule sounds fine to keep"; verified in its transcript). Applied in
  refine.finalize to keep_0/keep_final of final/refine_summary.tsv (qc.checkm1_floor); scope in DESIGN.md. Replay of
  finalize() on copies of all 39 runs (analysis/keep_floor/: floor off = production byte for byte; on = 1,054 -> 1,051,
  R2A_B_H2O maxbin2.Bin.005, SF2_B_H2O maxbin2.Bin.006, SF2_C_H2O metabat2.bin.058). The production runs are NOT
  re-finalized: that rewrites final/ and the later steps of those 3 samples (greedy key includes refine_summary.tsv),
  so it waits on Andrew, ideally bundled with the refine-first adoption (taxfold's suggestion). Redo then: `python -m
  mag_pipeline refine --run-dir <run> --report-only` (rewrites final/ from the finished loop; CheckM1 is already
  there) for the 3, then greedy --redo format + export + joint sylph for them.
- 12-26 11:45 PM CST: REFINE-FIRST MERGE, gate sample R2_restored_D_shore running. Andrew 12-26 10:44 PM CST in the
  taxfold session (verified in its transcript): "yes to the 3 questions": add the 265 refine-first genomes and swap
  R2_restored_D_shore mb1500_Q.bin.11_sub for mx1000_Q.Bin.046; taxfold asked for "only what changes computed
  again", a gate sample first, its time and disk before the other 38, delete nothing. refdb.py taxonomy (merged.dmp)
  stays OUT of this rebuild (taxfold: Andrew decides).
  - Code 48f7ef1 (pushed): rfmerge.py (rf-merge plan|prep|build), fragments.py --reuse-from, tools/rf_lane.sh,
    analysis/refine_first_merge/compare_runs.py. Snapshot runs/code_snapshots/rf_2026-12-26 (COMMIT file).
  - Runs (all new dirs under runs/salterns_rf/, heavy outputs on /mnt/hot/magp_rf/<run>/):
    - R2_restored_D_shore.plan: 5 added (rf.<bin>), withdraw maxbin2.Bin.053_sub + metabat2.bin.018 (added
      genomes hold >= 0.5 of their bp), trim concoct.bin.056_sub, maxbin2.Bin.046_sub, metabat2.bin.012_sub,
      metabat2.bin.052 (all six keep_final 0; no kept MAG is touched in any of the 38 samples).
    - .rfprep (refine --max-iter 0 + checkm1-final, 1,060 + 324 s): CheckM1 of the 5 equals taxfold's table
      exactly; CheckM2/GUNC within 1.5 points (DIAMOND batch effect: same contigs, same order); all 5 keep,
      the swap is HQ (90.48/1.28, GUNC 0.10, CheckM1 84.75/1.19). checkm1-fixed failed by design (no
      iteration-0 CheckM1, nothing changed); rf-merge now runs --until checkm1-final and checks both.
    - .rf_control (merges nothing, live code): lane magp-rf-control-R2D, measures code drift vs production.
    - .rf (merged): lane magp-rf-merged-R2D from the snapshot, REUSE_FROM production (step 7 links unchanged
      genomes; hits are searched again: E1 is ~75 s of index per 4-Gbp part whatever the queries).
  - Step 8 is recomputed in full (reusing it needs a cluster.py edit, Andrew's call). The clearinghouse contig
    search: production's saved tables when the queries are the same set, else poplar (~5 min).
  - Next: compare control vs production and merged vs control (compare_runs.py), a step-7 full arm of the merged
    run vs the reuse arm, then the time/disk report to taxfold; the 38 wait for the go.
- 12-27 12:35 AM CST: GATE LANES RELAUNCHED (0c1eabb + 7ac7fb2, pushed; snapshot runs/code_snapshots/rf_2026-12-27).
  - Both lanes had stopped at step 1 (23:42 / 00:01): rfmerge wrote log None into the merged stage records and
    pipeline.write_report needs a path. Fixed in rfmerge.build (log = merge.json) + test; both runs' pipeline.json
    patched (originals kept as pipeline.json.bak_lognone); recruit + recruit-qc themselves had finished rc 0.
  - FOUND: the converter (codiffusion bvbrc_to_kbase_genome.py) changed after production's step-7 builds: all 39
    used 066f41f1 (codiffusion d822b7f) with build_synthetic_genomes 4324ff41, pfunc_estimator 87d9bcdc, synth
    48a6df3e; now f6740bc0 (d4a2463/849e0c8/d1d167c, 12-16: rank-based taxonomy, scientific_name = deepest
    consensus rank, domain from the domain rank, mixed domains -> Unknown), 2bbe8130, 8af4333b, 1cc34370.
    Production's GREEDY genomes (12-20/21) already used f6740bc0, so production is mixed today (step 7 old headers,
    greedy new). Step 7 builds with content=None, pfunc=None, so the vote/E3 changes should not reach them;
    the converter changes taxonomy/scientific_name/domain (+ warnings, taxonomies/<key>.json) of every genome.
    No stage reads those fields (contig_audit/recruit/refs read GTDB lineages). source_digest unchanged (25/25).
  - fragments --reuse-from now refuses when build code differs (BUILD_CODE + converter) unless each module is
    named with --reuse-accept-code; recorded in manifest/summary reuse.code. The merged lane accepts synth.py,
    build_synthetic_genomes.py, pfunc_estimator.py, bvbrc_to_kbase_genome (gate only: the choice is Andrew's).
  - rf_lane.sh pins the converter and the top-level prFBA modules (rc 6 on change); GPU read step holds
    /mnt/hot/magp_rf/.gpu.lock and waits for 5 GB free (CommScores held ~14 of 16 GB at 00:25).
  - compare_runs.py: masked mode (header fields masked; content differs = the real test of the code drift).
  - Options for Andrew after the gate: (A) link step-7 genomes (old headers on unchanged keys, as production has
    today) or (B) rebuild step 7 in full with today's converter (uniform headers = the still-open header repair of
    step-7 objects; ~17 GB per sample before compression). Pinning the old converter would regress greedy headers.
    The control lane (full rebuild of production's set) gives option B's time and disk.
- 12-27 11:30 AM CST: GATE DONE (R2_restored_D_shore). Report mag_pipeline/analysis/refine_first_merge/GATE_R2D_REPORT.md
  + .pdf; records gate_R2D/. Lanes: merged DONE 3:02 AM, control DONE 3:10 AM; pinned arm (control + production's
  12,844 REFDB, rf_control_pinned) DONE 10:56 AM (step 8 resumed with --allow-partial-step7: a --refdb-gids step 7
  records itself as a pilot).
  - Pinned arm = production in EVERY table step 6 -> clearinghouse (contigs.paf 1,555,973, reads.paf 48,824,037,
    greedy, pool, clearinghouse 44,024; saved ch tables accepted); step-7 genomes equal once headers are masked.
    The control's differences (E1 1,685 queries, 12% of step-8 contig hits, 10/38 credit rows) all come from
    1914406.3 (fetched 12-26 23:30 by the rfprep) via the split index.
  - Merged: 1,263 linked + 13 rebuilt; the 11 shared rebuilt keys byte-equal to the control's genome files.
  - Time: gate 160 min (merged) vs 171 (control); 37 samples (SF2_C_D1 not rerun: no added genome, no floor MAG)
    ~154 lane-hours A / 158 B, ~2.2 days at 3 FM lanes; step 8 + later = 113 h.
  - Disk (37): A hot 186 / cold 232 / root 80 GB vs free 168 / 219 / 285; B hot 430 / cold 554. rf_lane.sh now
    deletes reads_route/db after the import check (-68 GB); A still leaves 13 / 24 GB: space must be freed (Andrew).
  - Sent to taxfold for Andrew: header option (A / B / C-write / C-table / C-in-place), disk source, REFDB (i) pin
    production 12,844 (my lean) vs (ii) union, withdraw/trim rule; step-8 reuse needs cluster.py edit + (i).
  - Nothing else starts before Andrew answers. Removable after his decision: rf_control (24.4 GB hot + 1.5 /),
    rf_control_pinned (23.1 + 1.5), rf_control_e1pinned (0.45), headerC (5 MB). Gate merged run is redone with
    the chosen REFDB.
  - 11:40 AM CST: reuse + pin tested (rf_pinned_reuse: merged step 6 copied, step 7 --reuse-from production
    + --refdb-gids 12,844): 1,270/1,279 linked, 9 built, 0.61 GB new, 20 min; 83/83,084 routing rows differ from
    the unpinned merged run (40 genome changes). Report updated (free space re-measured 11:15 AM: / 306, hot 153,
    cold 229 GB; shared-cache question added as decision 4).
- 12-27 11:35 PM CST: HOLD continues (taxfold and job-status: start nothing before Andrew answers; re-measure
  free space first). Free now: / 290, hot 146, cold 219 GB.
  - rf_lane.sh 647d6f6 (pushed): STEP8_OUT puts clusters/ (and greedy/pool/clearinghouse via
    runs.place_beside_clusters, reads_route, ch_search) on another disk than step 7; GPU_LOCK is one fixed file
    (/mnt/hot/magp_rf/.gpu.lock; it used to sit under $HOT). Not yet exercised on a real sample.
  - Disk with STEP8_OUT=/mnt/hot for the 20 cold samples and the read-db copy deleted: hot ~337 GB, cold ~14, / ~80.
    Job-status's wetland move to FF should leave ~950 GB free on hot (2-3 AM CST 12-28): disk decision goes away.
  - FF: peak ~56 GB per lane (step 8 54 GB) -> one lane; no step-7 hard links across machines, needs REFDB 45 GB +
    caches + DBs + path shims + a concordance run: not worth it for ~7 h gain. Told job-status.
  - Plan after Andrew: code (separate prep ref cache, header pass in place with stamps/mtime/table, restore test)
    ~3-4 h; header pass all 39 ~30 min; 37 preps ~3 h at 6 parallel; gate redo 2.7 h; 37 lanes ~1.7 days at 4 FM
    lanes (pins REFDB_GIDS/TARGETS_LIST, CLUSTER_EXTRA=--allow-partial-step7, REUSE_FROM + 4 accepted modules).
- 12-28 1:15 AM CST: ANDREW DECIDED (taxfold transcript 3952e96b, origin human, "3) sure yes" to taxfold's item 3,
  verified 1:33 AM): labels corrected in place; production's 12,844 reference genomes kept, new fetches in a separate
  folder; withdraw a failing bin when the added genomes hold >= 0.5 of its bp, else trim. Earlier the same night (my
  session, 1:09 AM): "yes proceed with the rewrite, after demonstrating that it exactly reproduces the results as if
  the samples were rebuilt"; "parallel versions of matches must be collapsed into a single set of matches"
  (-> one later rebuild with one reference set); raw validation files may be deleted once the manuscript and slides
  document them and their residue is stored for later sessions. Spot check approved (1:15 AM, "2) yes").
  - Code pushed: 834bedb (fetch store MAGP_REF_CONTIGS_FETCH, step7_headers check/apply/restore/verify/spot),
    af81d2a (rf_queue.sh, rf_lane heavy slots + spot step, code_snapshot copies top-level modules), 24913c9
    (rf-merge prep --run, ACTIONS_APPROVAL, rf_prep_all.sh, header_vs_rebuild.py). Snapshot rf_2026-12-28 (remade
    1:43 AM at 24913c9; BUILD_CODE == the check's).
  - 1914406.3 moved to cache/ref_contigs_fetched (1:35 AM); REFDB manifest = production's 12,844 again. 3242694.3
    (same prep, same minute) left in cache/ref_contigs: a duplicate of a panel genome, REFDB unchanged.
  - Header check (unit magp-step7hdr-check, from 1:24 AM): every finished sample only 'equal' + 0-2 'skipped'
    (gene DNA rewritten since the build; lane rebuilds those). R2D: apply 1,280 written (400 s), verify ok; vs the
    pinned full rebuild (rf_control_pinned, same build code) 1,280/1,281 byte-identical (genome, object,
    taxonomy; provenance equal as JSON: its key order follows PYTHONHASHSEED, shown with seeds 1-3), the 1 left is
    the skipped key (identical apart from the header). Restore test running.
  - Preps (unit magp-rfprep-all, 1:44 AM, 4 at once, snapshot code): R2D's new plan == the 12-26 plan.
  - Queue dir runs/salterns_rf/queue_2026-12-28 (list.tsv, lane.env), pins in runs/salterns_rf/pins_2026-12-28.
- 12-28 2:32 AM CST: header CHECK DONE, all 39 (44,626 keys: 44,599 equal to a per-key rebuild, 27 skipped = gene
  DNA rewritten since the build, 0 differ, build code unchanged). APPLY + VERIFY DONE 3:54 AM, 39/39 (R2D from the
  demonstration), 0 refused. Report: analysis/refine_first_merge/HEADER_PASS_REPORT.md (draft; header_pass_report.py).
- 12-28 2:34 AM CST: R1_A_H2O (cold test lane) FAILED at reads_gpu (rc 2): run.json's raw reads
  (rollout_poplar/reads/<S>/) do not exist for the 18 R1/SF2 samples; their reads are on FM at
  /mnt/hot/salterns_reads_poplar/<S>/ (rollout_poplar/<S>/READS_ON_FM, md5, copied 12-16). Production ran their
  step-6 reads on poplar and step 8 with cluster --reads1/--reads2 on the FM copy (pool.json params). Cross-GPU
  identity FM 5070 Ti vs H100 shown 12-07 (analysis/decision2/RESULT.md section 3). Fix 9da716e: rf_lane.sh checks
  READS_ON_FM (size + md5) and passes the paths to recruit-reads-job and cluster; run.json unchanged (step 7 probes
  run.json's read files, must see what production's step 7 saw).
- 12-28 3:15 AM CST: prep R2_A_H2O FAILED (rfmerge.arm_source: maxbin2.Bin.035_sub held by maxbin2.Bin.035 and by
  mx1000_Q.Bin.017). Fix 9da716e: DAS Tool's name decides when 2+ arm bins hold the genome (all 262 genomes of the
  other 37 plans already trace to the bin of their name). Prep rerun from snapshot rf_2026-12-28b (= rf_2026-12-28
  but rfmerge.py), unit magp-rfprep-R2_A_H2O, 8:17 AM. 37 other preps built (3:59 AM).
- 12-28 4:49 AM CST: R2D GATE LANE DONE (step 7 23 min, spot 20/20 byte-identical of 1,270 linked, cluster 68 min,
  post8 41 min). Session idle 4:49-8:12 AM (FM idle). Comparisons vs rf_pinned_reuse and the 12-27 .rf running.
- 12-28 8:21 AM CST: main queue magp-rfqueue (queue_2026-12-28, 37 rows, max_lanes 4) RUNNING on FM. Gate comparisons
  recorded in GATE_R2D_REPORT addendum (f20df98). Validation hand-off note
  analysis/refine_first_merge/VALIDATION_FOR_PAPER_AND_SLIDES.md/.pdf (c693582) SENT 9:15 AM to the manuscript
  [fcaa85] and slides [7c3e1c] sessions; delete the raw runs it lists only after BOTH confirm (Andrew 1:09 AM).
- 12-28 ~8:40 AM CST Andrew: "be sure that FF is given some of the work load here". FF lanes (c693582):
  tools/rf_ff.sh (frozen copy + rf_lane.sh + lane.env in runs/salterns_rf/ff_2026-12-28/):
  push (run, plan, prep, production run + step 7, every run.json input + symlink targets, READS_ON_FM reads) to
  FF:~/fm_mirror/{home,hot,cold,warm}; run the lane with LANE_PART=ff (sections 1-4: step 6 to clearinghouse local,
  spot, post8) under bwrap (ff_bwrap.sh maps the mirror to /home/freiburger and /mnt/*; FF's venv bound as
  py_venv), one heavy slot; pull back (fragments --link-dest production step 7, step 8+ to /mnt/hot/magp_rf,
  run folder; second rsync dry pass must show 0 changes); finish on FM with LANE_PART=finish (pin line equal,
  dry-run all done, spot_fm, poplar contig search, import, DONE). Driver claims rows from the tail of list.tsv
  (FM queue takes from the head), FF_LANES default 1. Pull REQUIRES ff_2026-12-28/VALIDATED.
  - Shared inputs to FF: unit magp-rfFF-sync (sync_shared.sh, from 8:44 AM).
  - Validation: R2_restored_D_shore.rf_ffcheck (fresh rf-merge build = .rf_merged's final/ + iter* md5s) runs on FF
    under strace (unit magp-rfFF-check, waits for the sync); then compare_runs.py vs R2_restored_D_shore.rf_merged
    (every table step 6 -> clearinghouse must be equal) + ENOENT check of the strace; equal -> touch VALIDATED,
    record gate_R2D/ff_vs_fm.*, start driver unit magp-rfFF-driver. Not equal -> NOT_VALIDATED, report.
  - Nothing to install on FF (answered Andrew): venv identical (359 pkgs), gpusw tree identical, tools user-space.
- 12-28 ~9:25 AM CST: manuscript session [fcaa85] (peer) pointed out that Andrew's 1:09 AM yes answered "may I remove
  my four test runs" only: covered = rf_control, rf_control_pinned, rf_control_e1pinned, rf_pinned_reuse. NOT covered
  (ask Andrew): R2D.rf (12-27 unpinned merged, 24 GB hot), .headerC, .rfprep/.plan. Note narrowed (4f5b1d0). It asks
  to keep ALL raw runs until it sends its commit id (re-deriving numbers). Send it per-sample totals when lanes finish.
  FF driver unit magp-rfFF-driver started ~9:20 AM (waits for sync DONE, then claims tail rows, FF_LANES 1, pull
  gated on VALIDATED).
- 12-28 ~9:46 AM CST: first FF lanes FAILED at step 7 (rc 1): missing on FF = validation/length_study/work/{full,pilot}/
  report.json and validation/cluster_sim/CALIBRATION.json (snapshot links them into the live tree; sync copied the links
  only). Copied; also prFBA/.git + .gitignore files so code_provenance() records the same git HEAD/status as FM (checked
  inside bwrap: same HEAD, clean). sync_shared.sh lists them now. Old driver had claimed SF2_A_D1 (READS_ON_FM type):
  stopped, unit reset, FF mirror cleaned, row back to FM. Driver fixed (707d41d): type filter (no READS_ON_FM, step 7
  on /mnt/hot = 10 R2 rows), brake, adopt-on-restart, 60 GB heavy threshold. Restarted 9:54 AM: magp-rfFF-check
  (R2D.rf_ffcheck, strace) + magp-rfFF-driver (claimed R2_restored_H2O). Check waits for the heavy slot that
  R2_restored_H2O holds (step 8 from 10:11) -> FF part ~1:30 PM. Criteria declared before the result:
  runs/salterns_rf/ff_2026-12-28/VALIDATION_CRITERIA.md.
- 12-28 ~10:00 AM CST: manuscript f5be498 + slides (slide 75) CONFIRMED documentation of the merge validations
  (covers only the 4 test runs). Their review: "every table" had one exception (clearinghouse read-profile row,
  GCA_963783355.1 vs MGYG000495493, equal stats; summary 82/76 -> 81/77) -> fixed in VALIDATION note, GATE + HEADER
  reports (Corrections sections), compare_runs.py now compares clearinghouse/reads/{profile_joint,read_taxonomy}.tsv.
  Records written: gate_R2D/raw_run_residue.{py,json,txt} (lane 1,277/1,277 = pinned rebuild incl. 1,270 linked; read
  map 1.078%/1.136%; clusters 6,828 recur by top_gids; 13,656 fragments change, 11,118 to 1914406.3),
  gate_R2D/hash_manifests/ (sha256 of every file of the 4 runs + production R2D), gate_R2D/arm_records/,
  peer_review_2026-12-28/. Pre-deletion audit workflow wf_f8dec5fa-5ca running; delete the 4 only after it (and commit).
  Asked Andrew about .rf/.headerC/.rfprep/.plan (not covered).

### 2026-12-28 ~10:50 AM CST: pre-deletion audit answered (MAG pipeline session)
- Audit workflow wf_f8dec5fa-5ca (3 auditors + skeptics): 21 problem findings, none refuted. Fixed: records added (`raw_run_residue_more.py` + `gate_R2D/raw_run_residue_more.*`: 13,099 set matching vs 13,656, 17-contig cause, step-7 E1/routing in full, GTDB-only profile, pooled genome change; hot-folder manifests for rf_control ch_search/reads_route; rf_control summaries; `restore_check.json`; manuscript session's frag.py and find_rf.txt; rf_merge_constants copy), number fixes (68,443 -> 44,626 genome objects; 8.6 -> 8.8 GB; sequence vs taxonomic abundance; 26 of 27 skipped rebuilt, SF2_C_D1 keeps old label; spot count 3 of 37; HEADER_PASS sizes/date/journal wording; 152 warnings recounted), input guards on compare_runs/hash_manifest/header_redo/raw_run_residue, frozen-records note, poplar 83 MB rf_control copy listed as NOT covered.
- Space the deletion frees: 4.8 GB on /, 49.8 GB on /mnt/hot (rf_pinned_reuse's 16.5 GB is hard-linked to kept runs).
- Second check workflow wf_d5dde128-a17 (closure, numbers, deletion plan) running; commit + push, then delete the four.
- FM queue max_lanes 4 -> 5 at 10:49 AM (FM load 18/64, 165 GB available; heavy slots stay 3): one more lane does step 6 while the heavy slots are busy.
- 11:01 AM: FF part of R2_restored_H2O done (66 min, rc 0); its pull waits for VALIDATED. ff_lanes 1 -> 2 (FF load 1.9/32, 88 GB available) so FF runs a second row's FF part meanwhile; nothing of FF enters FM before VALIDATED.
- ~11:45 AM: second check wf_d5dde128-a17 (closure 17/21 closed, the rest = the commit + wording; numbers all reproduced; deletion plan safe) and recount wf_b8600df3-c73. NEW: "12% of the step-8 contig map" counts lines renamed by pool index; by contig name 1.9% (29,903 of 1,555,973), 2,071 of 23,511 contigs with hits in both change some line (part J, recomputed twice independently). Manuscript (prFBA.tex 3011, 3038) and slides (slide 75, contig_map_share) sessions told ~11:45 AM. Kept the control's clusters/work/{contigs.paf.gz,pool.npz} (313 MB, hard links) at /mnt/hot/magp_rf/gate_R2D_kept/ so part J stays reproducible. Next: commit + push records, then delete the four runs.
- 12-28 11:43-11:45 AM CST: the FOUR covered test runs DELETED (Andrew 1:09 AM item 5): rf_control_e1pinned, rf_control_pinned, rf_pinned_reuse, rf_control (run folder, then /mnt/hot folder; a /proc + ps check before each rm; a peer's part-J recount held rf_control until ~11:42). Records were committed first (a266241). After: 8 paths gone, kept runs present, no broken symlink in production/.rf_merged/.rf/.rf_ffcheck, gate_R2D_kept sha256 = manifest. df: +4.8 GB on /, +46.0 GB on /mnt/hot (lanes writing meanwhile). Manuscript fc1df4e (11:41 AM, replaces f5be498) and slide 75 now give 1.9% by contig name; both recounted part J independently. Slides' rf_merge_constants.py reads gate_R2D/raw_run_residue_more.json + rf_merge_constants_2026-12-28.json (both tracked). STILL waiting on Andrew: R2D.rf, .headerC, .rfprep/.plan, poplar rf_control copy (83 MiB).

### 2026-12-28 ~2:15 PM CST: FM network outage, poplar down, FF check NOT VALIDATED (MAG pipeline session)
- 12:11-12:15 PM: FM's network dropped (tailscale/DERP timeouts); every ssh master died. poplar's login needs Andrew
  (tmux poplar-conn on FM: Enter, password + Duo); batch-mode ssh is refused until then. Pushed to Andrew 2:05 PM.
- Lanes reaching the poplar contig search stop with "FAILED: poplar mkdir" (rc 5) after steps 6 to the pool are done:
  SF2_A_H2O 12:29, R1_A_H2O 13:08, R1_B_D1 13:31, R2A_A_D1 13:49 (HANDLED=bad in the running queue). PAUSE removed by
  the "FM contact" session ~1:41 PM and by me 1:51 PM. Since 2:09 PM a helper unit (2:25 PM on: magp-rfpoplar-pause2,
  runs/salterns_rf/queue_2026-12-28/poplar_pause2.sh, log poplar_pause.log; v2 probes poplar through the local master
  socket only, so no failed gateway login every minute) removes PAUSE only after a lane whose own last line is
  "FAILED: poplar mkdir"; any other failure keeps PAUSE and ends it; it ends when poplar answers.
  WHEN POPLAR IS BACK: stop magp-rfqueue (running lanes are their own units and are taken over), restart
  `systemd-run --user --unit magp-rfqueue -p LimitNOFILE=1048576 --working-directory=$HOME/Documents/prFBA bash
  mag_pipeline/tools/rf_queue.sh mag_pipeline/runs/salterns_rf/queue_2026-12-28` with --setenv=POLL_S=30 (the running
  unit's settings: queue_2026-12-28/queue_unit_2026-12-28.txt; rf_queue.sh unchanged since 1:59 AM);
  the failed rows resume with finished stages skipped (each still waits for a heavy slot).
- FF check (R2_restored_D_shore.rf_ffcheck): pull redone 1:44 PM, compared 1:46-1:59 PM. NOT_VALIDATED written 2:03 PM.
  Criterion 1 fails only on CheckM2 tables (recruit/contig_assignments.tsv reason text, 835 rows; pool/cluster_qc.tsv,
  5 completeness values): CheckM2 1.1.0 lists its protein files with os.listdir, ext4 order differs per file system,
  DIAMOND chunks of 250 differ (0/13 equal). Criterion 4 fails: snapshot links behind cache/genomes dangled on FF (109
  extra rebuilds, equal output). Note: analysis/refine_first_merge/FF_CHECK_RESULT.md/.pdf; records gate_R2D/ff_check/.
  R2_B_H2O and R2_restored_H2O ended before their pull (2:04/2:05 PM), units reset, rows back to FM's queue (not yet
  reached by it), driver ended 2:06 PM; FF idle. ff_2026-12-28/{STOP,NOT_VALIDATED} stay.
- NEXT (FF): FF runs only CheckM2-free stages (steps 7, 8, greedy); FM runs step 6, pool, clearinghouse. Needs the
  mirror fix (snapshot links), the gap-script fix and a new dated check folder with criteria declared first.
- Open for Andrew: poplar login; delete .rf (24 GB hot + 1.6 GB /), .headerC, .rfprep/.plan, poplar rf_control copy?

### 2026-12-28 ~2:50 PM CST: poplar back, queue restarted, FF split check declared (MAG pipeline session)
- 2:28 PM: poplar master up again (Andrew's login); helper magp-rfpoplar-pause2 ended by itself. 2:29 PM queue restarted
  (unit settings saved in queue_2026-12-28/queue_unit_2026-12-28.txt, POLL_S=30): SF2_A_H2O, R1_A_H2O, R1_B_D1,
  R2A_A_D1 resumed (finished stages skipped; each waits for a heavy slot, then the poplar search). max_lanes 9 for
  that minute only, back to 5.
- FF split (next step after the NOT_VALIDATED check): tools/rf_lane.sh parts fm6 (FM: step 6 + reads), ffmid (FF: steps
  7 to greedy, refuses unless step 6 is recorded done), finish8 (FM: pool + clearinghouse + poplar + DONE, refuses
  unless steps 6 to greedy are recorded done); tools/rf_ff.sh split mode (FFDIR/SPLIT): fm6 on FM, push (fresh FF
  copy, cache/genomes, salterns_all/<S>), FF part in bwrap with envs/checkm2 + envs/bt_gunc mounted empty, pull only
  steps 7 to greedy (refused if FF has pool/clearinghouse, recruit/ differs, or cache/genomes changed), finish8; a
  "FAILED: poplar mkdir" lane does not brake the driver; FFDIR/skip_rows (R2_B_H2O, R2_restored_H2O: their first-check
  FF outputs stay on FF as evidence). Mirror fixed: 5 older code snapshots copied to FF, cache/genomes reset (0
  dangling links), all 12,844 pinned target paths present. Gap script v2 (ff_strace_gaps2.sh): counts paths FM had
  before the FF part's start, whatever FF did later; only the call's own path.
- Criteria declared 2:40 PM before the build: runs/salterns_rf/ff_split_2026-12-28/VALIDATION_CRITERIA.md (tracked copy
  analysis/refine_first_merge/gate_R2D/ff_split_check/). Check run R2_restored_D_shore.rf_splitcheck built 2:46 PM
  (equal to .rf_merged's final/ + iter* by md5; only names, times, git head differ).

### 2026-12-28 ~7:50 PM CST: FF split check NOT VALIDATED (sylph tie on FM); poplar back, 9 stalled rows done (MAG pipeline session)
- poplar down again from before 3:44 PM to 7:27 PM. Helper magp-rfpoplar-pause2 (SEEN0=5) lifted PAUSE after each
  "FAILED: poplar mkdir" (R2_B_D2 by hand at 3:47 PM, then R2A_A_D1, SF2_A_H2O, R1_A_H2O, R1_B_D1, R1_C_D2, R2A_A_D2,
  R2_A_D2), so FM kept starting rows; it ended by itself at 7:27 PM ("poplar answers again"). 7:30 PM queue restarted
  (max_lanes 13 for the restart only, back to 5): the 8 rows resumed, all DONE by 7:44 PM, with R2A_C_H2O.
- Split check: FF part 3:08-5:10 PM; pull broke at 5:16 PM (connection closed after 3.9 GB) and was redone at 6:40 PM
  (unit magp-rfFF-splitfinish; zero-difference second pass); finish8 stopped at poplar at 7:08 PM, rerun 7:31 PM
  (magp-rfFF-splitfinish2), DONE 7:36 PM. Verdict 7:49 PM: NOT VALIDATED on criterion 1 only:
  clearinghouse/reads/profile_joint.tsv and read_taxonomy.tsv differ in 2 rows (both made on FM; sylph 1.0.0 picks
  one of two identical copies, a GTDB r232 genome or its MGnify twin, by chance: reruns of one sketch on FM disagree).
  Everything FF made is equal (pool/cluster_qc.tsv and contig_calls.tsv included; 9 rebuilt genomes meet the rule);
  criteria 2-5 pass. Note: analysis/refine_first_merge/FF_SPLIT_CHECK_RESULT.md (+ .pdf); records in
  gate_R2D/ff_split_check/. The driver stopped (STOP) and returned R2_C_H2O to FM's queue (driver ended 7:50 PM);
  FF's copies of R2_C_H2O and of the check run stay on FF until Andrew decides.
- Open for Andrew: accept FF's steps 7 to greedy on this evidence, or keep FF out. Side finding: read_taxonomy.tsv is
  not reproducible on FM for twin genomes (65 of 2,667 joint-profile rows in 11 lanes; 12 went to the MGnify copy and
  lost their GTDB lineage); a tie rule like the contigs' would fix it, after the pinned lanes (his call).

### 2026-12-28 ~9:15 PM CST: Andrew waives the FF split check; widening trials; 12-27 leftovers deleted (MAG pipeline session)
- Andrew (~9:00 PM):
  - "1) sure": FF is accepted anyway. Waiver recorded at 9:01 PM in a NEW folder, runs/salterns_rf/ff_split_accepted_2026-12-28/VALIDATED (it quotes him and cites ../ff_split_2026-12-28/NOT_VALIDATED, which stays).
  - Read-tie fix approved: reads get the contigs' tie rule. Apply it after the pinned lanes, then rerun the reads profile for all samples.
  - Deletion of recorded leftovers with no planned reuse approved.
- FF:
  - Driver magp-rfFF-driver3 runs from the accepted folder (frozen rf_ff.sh/rf_lane.sh, ff_lanes=2, skip_rows R2_B_H2O + R2_restored_H2O, covered type only: raw reads, step 7 on /mnt/hot). It claimed R2_restored_C_black and R2_C_D1 at 9:00 PM.
  - R2_C_H2O: pulled at 9:01 PM (guards passed); finish8 runs as unit magp-rfL-R2_C_H2O.
- Widening trials (criteria declared 9:01 PM in runs/salterns_rf/ff_widen_2026-12-28/VALIDATION_CRITERIA.md, before the runs):
  - rows: R2_C_D2 (step 7 on /mnt/cold) and SF2_A_D1 (READS_ON_FM); units magp-rfL-<sample>, FF_STRACE=1;
  - their pulls wait for ff_widen_2026-12-28/VALIDATED;
  - pass = part lines + FF spot.json 20/20 + ff_strace_gaps2.sh without GAP, for both;
  - after both reach DONE: restart the driver with FF_ALLOW_COLD=1 and FF_ALLOW_FMREADS=1. A failure writes NOT_VALIDATED and returns the row to FM.
- Deleted 9:10-9:11 PM: R2_restored_D_shore.rf (run folder + /mnt/hot), .headerC, .rfprep, .plan, and poplar's .rf and .rf_control contig-search copies.
  - Manifests came first (analysis/refine_first_merge/gate_R2D/hash_manifests/*_1227*, poplar_contig_search_copies). The manuscript session prfba-paper-e7 confirmed.
  - Freed 1.1 GB on /, 23.9 GB on /mnt/hot, 169 MB on poplar. Record in VALIDATION_FOR_PAPER_AND_SLIDES.md; commit 568f660.
  - Kept: .rf_ffcheck and .rf_splitcheck (and FF's copies) until the FF lessons (CheckM2 order, read ties) are in the manuscript and slides.
- CheckM2 cause corrected: checkm2/fileManager.py:182 (unsorted os.listdir in verify_prodigal_output), not predictQuality.py:97.
- 10:15 PM: CheckM2 parity test (analysis/ff_parity/checkm2_sort_2026-12-28/RESULT.md + .pdf).
  - Recipe: sorted listing (checkm2_sorted.py) plus TF_ENABLE_ONEDNN_OPTS=0 ONEDNN_MAX_CPU_ISA=AVX2.
  - First test FAILED as declared, on row order only (a byte-equal bar; CheckM2's row order is not reproducible even on FM).
  - The replication on R2A_C_D2 (bar: same rows, declared first) PASSED: FF gives FM's values exactly.
  - Open for Andrew: adopt it in qc.run_checkm2 ("FF could then run whole lanes" is withdrawn: see the step-6 entry of 10:56 PM). Production-setting numbers would move by at most 0.73 completeness, with no threshold crossed in two samples.
- 10:17 PM: queue_2026-12-28/max_lanes 5 -> 7 (FM at load 8, 231 GB free, GPU idle; FF's single heavy slot serializes its 4 lanes). R1_B_D2 and R2A_B_D1 started at once. FM will probably finish the remaining unstarted rows before FF's serial queue ends, so a widened FF driver may find nothing to claim. End driver3 when its two lanes finish if no claimable row remains.
- 10:56 PM: CheckM2 parity, step 6's call (criteria VALIDATION_CRITERIA_STEP6.md, 001d4bb; gate sample's 18 MAGs, one DIAMOND chunk).
  - S-L PASS (FM's two file systems give byte-equal reports and DIAMOND files). S-C FAIL: FF with the recipe differs from FM in 11 of 18 reports and 248 of 32,698 DIAMOND lines, and equals FF's own stock run (maxbin2.Bin.024 contamination rise +1.74 on FF against +2.20 on FM). No gate decision changes in this sample (the same 4 reverted), but rf.cc1000_Q.cc.77 is +1.05 on FF against the 1.0 limit.
  - Diagnostics: protein files equal; 1 thread = 8 threads on each machine; FM's libm on FF changes nothing; DIAMOND 2.1.11 has only SSE4.1/AVX2 paths. Cause not found.
  - So CheckM2 stays on FM and the FF split stays as it is. The recipe still removes FM's own file-system dependence (adoption for that alone = Andrew). Guard slip: FF's arm used a 30 GB memory guard instead of the declared 75 GB (88 GB was available).
- 11:05 PM: queue_2026-12-28/max_lanes 7 -> 9 (FM load 18 on 64 threads, 159 GB available, GPU idle; 17 of 38 rows done, 7 FM + 4 FF lanes running, 10 unstarted; the 3 heavy slots still cap cluster steps). Correction: the 10:17 PM count of 19 rows done was wrong; by lane logs it was 16 then (only R2_A_D1 finished since). Widening trial: SF2_A_D1 passes all three criteria (FF part done 10:34 PM, FF spot 20/20 of 585 linked, ff_strace_gaps2 0 GAP / 11 exempt; check/ in ff_widen_2026-12-28); R2_C_D2 waits for FF's single heavy slot.
- 11:40 PM: FF widening trials NOT VALIDATED (analysis/refine_first_merge/FF_WIDEN_TRIAL_RESULT.md + .pdf). SF2_A_D1 passed all three criteria; R2_C_D2's FF part failed at 11:31 PM in step 7: the push copied production's step 7 into FF's cold mirror but not the middle link /mnt/hot/magp_runs/R2_C_D2/fragments -> /mnt/cold/..., so --reuse-from dangled (strace: exactly those 2 GAP). Declared: the cold type stays off FF; R2_C_D2's unit reset ~11:34 PM so FM's queue resumes it (row 31, step 6 and reads skip). VALIDATED not written; SF2_A_D1 held pre-pull for Andrew (accept = waiver -> VALIDATED; decline -> NOT_VALIDATED, reset unit, remove the queue's PAUSE). ff_widen STOP written; FF's copies of R2_C_D2 (17 GB) deleted. The 1:50 AM check-in stays (deleting it needs approval): it will find the verdict settled and check the queue, R2_C_D2 on FM and the held SF2_A_D1.
- 11:46 PM: max_lanes 9 -> 11. The queue counts the FF lanes it takes over (R2_C_D1, R2_restored_C_black) against max_lanes, so only 8 FM lanes ran; FM at load 16, 157 GB available, GPU idle. 11 = 9 FM lanes + 2 FF; the per-row disk guard still applies (/ has 169 GB free).
- 12:40 AM 12-29: Andrew accepted the SF2 work on FF (~12:45 AM: "i think accepting the SF2 work on FF makes sense"). ff_widen_2026-12-28/VALIDATED written as a waiver (READS_ON_FM type only; /mnt/cold stays off FF); SF2_A_D1 pulled (guards passed) and finishes on FM. driver3 stopped, magp-rfFF-driver4 started with FF_ALLOW_FMREADS=1 from ff_split_accepted_2026-12-28 (adopted R2_restored_C_black and SF2_A_D1, claimed SF2_B_D1); ff_lanes 2 -> 3. Andrew also adopted the sorted CheckM2 listing (lands in qc.run_checkm2 after the lanes) and asked for option (b): DIAMOND investigation, plan analysis/ff_parity/diamond_ff_2026-12-29/PLAN.md.
- 1:35 AM 12-29: DIAMOND FM/FF cause FOUND (analysis/ff_parity/diamond_ff_2026-12-29/RESULT.md + .pdf): --algo auto picks query- vs double-indexed by sysconf L3 size (FM 16 MB, FF 32 MB); differs only at a 32 MB query table (~10-20M residues, many step-6 calls). Shown both ways (FF at 16 MB = FM, FM at 32 MB = FF) on the gate sample and on R2A_C_D2. Fix: an LD_PRELOAD pin of L3 = 16 MB (l3shim.c); with sorted listing + TF switches + pin, CheckM2 end to end on FF = FM's step-6 report and DIAMOND file (E1); on FM no change (E2). --algo 0 also works but changes FM's output for small queries. Adoption of the pin = Andrew; lands with the sorted listing after the lanes. Not checked: stored CheckM2 values made on a non-16 MB L3 machine.
- 2026-12-29 1:38 AM CST: max_lanes 11 -> 13 so the last two rows (R2_B_H2O, R2_restored_H2O) start (FM load 13/64, 213 GB available; heavy steps still gated by HEAVY_SLOTS=3). Done: 22 queue rows + R2_C_H2O, SF2_A_D1 (FF split) + R2_restored_D_shore = 25/38; running 11.
- 2026-12-29 2:56 AM CST: magp-rfFF-driver4 ended by itself (nothing left to claim; ran R2_restored_C_black, SF2_A_D1, SF2_B_D1, all success). SF2_B_D1 and R2_A_H2O DONE 2:55 AM: 29/38 done, 9 running on FM. FF mirror (~/fm_mirror, 467 GB; FF 2.2 TB free) KEPT: shared inputs for the post-lane FF work (CheckM2 recipe validation run, cold-link fix trial) plus evidence copies (R2_B_H2O and R2_restored_H2O first-check copies wait for the FM comparison; R2_restored_D_shore .rf_ffcheck/.rf_splitcheck and R2_C_H2O's split-check copy wait for the FF lessons in the manuscript and slides, Andrew's 12-28 deletion rule).
- 2026-12-29 7:14 AM CST: REFINE-FIRST QUEUE ENDED: 38 done, 0 failed, 0 not started (last: SF2_A_D2 7:14). Verified 12:20 PM: all 38 lane logs end DONE, every spot check 20/20 byte-identical; earlier FAILED lines are all the 12-28 poplar outage (+ R1_A_H2O's reads fix), rerun.
  - Per-sample totals (analysis/refine_first_merge/per_sample_totals/TOTALS.md + .pdf, per_sample_totals.py): 1,316 kept MAGs, 514 HQ = the adopted plan exactly (production tables 1,054/505 include 3 MAGs the CheckM1 floor removes; the merged runs apply it). Greedy 263,761 -> 262,941; A1 contigs 30,852 -> 34,253; clearinghouse calls 66,385 -> 62,316.
  - Manifests of all 38 merged runs (run folder + step 8 + ch_search + reads_route): analysis/refine_first_merge/final_manifests_2026-12-29/ (unit magp-rf-manifests, 12:18-12:30 PM, 0 failed). Code snapshots rf_2026-12-28 (24913c9) and rf_2026-12-28b (9da716e) re-checked against SHA256SUMS: OK.
  - Workers: rf_queue exited by itself; driver4 ended 2:56 AM; no magp units on FM or FF; no tmux or process on poplar; gpusw shm empty. poplar /scratch1/afreiburger/magp_rf (2.3 GB, contig-search work copies with unpublished contigs) DELETED 12:2x PM after all 351 files were shown byte-equal to FM's imported ch_search copies.
  - FF first-trial copies vs FM (analysis/ff_parity/firstcheck_vs_fm_2026-12-29/RESULT.md + .pdf): same snapshot + pins; compare_runs.py: every table equal step 6 -> read profile on R2_restored_H2O and R2_B_H2O, step-7 genomes 0 content differs; 2 of 1,336 pool QC rows differ in R2_B_H2O (CheckM2 16.54/16.55, GUNC CSS 0.43/0.42; same outcomes). GUNC difference is new (GUNC runs DIAMOND too: test the L3 pin on GUNC with the CheckM2 change). FM scratch copy deleted; FF copies kept with the other check copies.
  - Still open for Andrew: L3 pin / report row sort / stored-sample rerun / check of non-16 MB-L3 values; what adoption means operationally for .rf_merged (no cut-over plan recorded); collapsing parallel matches; check copies' deletion. Approved and next: read-tie fix (expected effect declared first, one sample, then all), rf_ff.sh cold-link fix + trial.
- 2026-12-29 ~1 PM CST: manuscript session prfba-paper-e7 (peer): merged-run figures in the paper at ab874e6 (local, its push fails), re-derived from the 38 rf_merged runs + SF2_C_D1 production, equal to TOTALS.md; read-profile shares left out until the read-tie rerun; "as far as the paper goes, the raw runs are released" (deleting them still needs Andrew + slides per his 12-28 rule). KEEP (it cites them): per_sample_totals/, final_manifests_2026-12-29/, ff_parity/firstcheck_vs_fm_2026-12-29/, gate_R2D/ff_check/, gate_R2D/ff_split_check/, the two FF waivers (tracked copies now in analysis/refine_first_merge/ff_waivers/). AFTER THE READ-TIE RERUN: tell it whether pool, greedy, A1 credit or clearinghouse contigs searched changed.
- 2026-12-29 1:25 PM CST: READ-TIE FIX DONE in all 39 samples (analysis/read_tie_2026-12-29/RESULT.md + .pdf; plan 06dc518, amendment 1 7620e04 before any result; code 2c48414, run from snapshot runs/code_snapshots/tiefix_2026-12-29).
  - Gate E1 + E2 PASS on scratch copies (gate/gate.json): rf_merged and rf_splitcheck give identical read_taxonomy rows (sylph_pick aside), and all 4 FM rerun profiles give their lane's rows.
  - 38 merged runs (units magp-tiefix, magp-tiefix2; 4 at a time on FM, CPU: sylph has no GPU path) + SF2_C_D1 production (its own before-manifest sf2_c_d1_before/, dry run on a scratch copy first). Each run has a backup in clearinghouse/reads/pre_tiefix/.
  - 217 tie-group rows: 202 already GTDB, 15 moved (10 samples, all MGnify -> its GTDB r232 twin = species rep), max 0.26% of no-hit pairs (R2A_C_D2). profile_*.tsv, contig_calls.tsv and summary outside reads unchanged; joint share_pct unchanged.
  - Slip: my first E3 row check compared by position; SF2_B_H2O's one move re-sorted equal-abundance rows, so the driver stopped at 1:15 PM (STOP_2026-12-29_1315_check_bug.txt). Check corrected (multisets, planted-fault test), all 23 finished rechecked, 15 resumed.
  - Full E4 re-hash (unit magp-tiefix-man, after_manifests.sh, 1:19-1:31 PM) -> compare_manifests.py: 114/114 manifests PASS (only the 7 read-tie files added per run; only read_taxonomy.tsv + summary.json changed; 76 step-8 folders unchanged); SF2_C_D1 PASS against its own before-manifest. Result pushed 0ac1459. All 217 tie rows are 2-member GTDB+novel groups (GTDB canonical); sylph query reproducible on a repeat. Scratch /mnt/hot/magp_tiegate_2026-12-29 deleted; no units left. Manuscript session told (message delivered 1:36 PM, not yet read).
  - Left pre-fix on purpose: production's other 38 runs (salterns_all/*.combined_031, superseded by .rf_merged), .rf_splitcheck/.rf_ffcheck check copies, FF's mirror copies.
- 2026-12-30 7:07 PM CST: Andrew answered row 7 of prfba-80's decision list ("7) yes proceed."; verified as a human turn in prfba-80's transcript, line 5297). The row read: adopt the L3 cache fix and whether to rerun stored samples with it; how the 38 merged runs replace production (no plan recorded); merging duplicate matches; deleting the check copies. Order of work (advisor's scope, acting on that sentence only):
  1. land the recipe in qc.run_checkm2;
  2. inventory, read only: which host made each stored CheckM2 output of the 39;
  3. rescore as a measurement into new folders; any decision flip goes to Andrew before anything is stored;
  4. cut-over plan, recorded before it is executed (a tracked table + a resolver; no moves, renames or deletes; novel_db, mags_kept and KBase are questions for Andrew);
  5. check copies deleted last, after the FF lessons are verified in the paper and the deck;
  6. rf_ff.sh cold-link fix + trial.
  "Merging duplicate matches" needs no work: answered 12-28 as one reference set, and all 39 used the pinned REFDB_GIDS.
- 2026-12-30 7:42 PM CST: CHECKM2 RECIPE IN qc.run_checkm2, implementation parity PASS on FM and FF (analysis/ff_parity/checkm2_recipe_impl_2026-12-30/RESULT.md + .pdf; criteria in PLAN.md before the runs).
  - Recipe: the tools/checkm2_sorted.py launcher, TF_ENABLE_ONEDNN_OPTS=0 ONEDNN_MAX_CPU_ISA=AVX2, and tools/l3shim.c preloaded into the whole process (L3SHIM_BYTES=16777216). The shim is built per machine into ~/.cache/mag_pipeline and checked with getconf before each run; CheckM2 refuses to run without it. Report rows are sorted by Name, and checkm2_recipe.json is written beside out/.
  - On R2_restored_D_shore's 18 step-6 MAGs, both machines gave E2's report exactly, and DIAMOND output byte-equal to E2's. Tests: +6 (suite 1583 passed, 1 skipped).
  - QC reuse is unchanged: a finished output stays current by its input stamp (QC_STAMP), not by code hashes, so no stored run is restaged by this change.
  - GUNC is not covered and needs none for the L3 question: its DIAMOND call passes --algo 0. Its FM/FF difference (greedy.0308 CSS 0.43 vs 0.42) has another cause; that test comes next.
- 2026-12-30 7:57 PM CST: GUNC FM/FF test (analysis/ff_parity/gunc_order_2026-12-30/RESULT.md + .pdf; criteria in PLAN.md before the runs): C1, C2 and C3 all PASS.
  - GUNC is repeatable on FM and on FF. With glob.glob sorted (gunc_sorted.py), FF = FM in all 2,365 compared files. So the greedy.0308 CSS 0.43 vs 0.42 came from GUNC's file-system listing order: it joins its gene calls into one DIAMOND query, run with --max-target-seqs 1.
  - FM sorted = FM stored on this sample. GUNC needs no L3 pin (it passes --algo 0).
  - A sorted GUNC listing in qc.run_gunc is Andrew's call: his 12-29 approval named CheckM2. qc.run_gunc is unchanged.
- 2026-12-30 ~7:55 PM CST: CheckM2 inventory (analysis/checkm2_rescore_2026-12-30/INVENTORY.md + .pdf, inventory.py/.tsv/.json, read only): all 283 stored CheckM2 outputs behind the 39 adopted runs were made on FM with the stock launcher.
  - The 283: 167 production refine iterations, 38 rf_prep iterations, 38 step-6 and 38 pool QC of the merged runs, plus SF2_C_D1's two.
  - The L3 pin and the TF switches change none of them. Only the sorted listing can move a stored number. The FF-touched samples were cross-checked by log times.
  - Next: the rescore PLAN (a measurement into new folders; flips go to Andrew).
- 2026-12-30 8:07 PM CST: CHECKM2 RESCORE PLAN committed (7356105) before the first job (analysis/checkm2_rescore_2026-12-30/PLAN.md + .pdf; the title's "~8:25 PM" was a wrong time, corrected to the commit time). A measurement into new folders (/mnt/hot/magp_checkm2_rescore_2026-12-30): 283 jobs = every stored CheckM2 output behind the 39 adopted runs, rerun with the recipe from snapshot runs/code_snapshots/rescore_2026-12-30 (043dbd6). Input identity I1/I2; flips F1 (refine gate), F2 (keep_final/hq_final), F3 (step-6 gate), F4 (pool outcome), F0 reported only; any flip goes to Andrew, nothing is stored or re-finalized. Units magp-c2rescore (FM, 5 jobs x 8 threads, largest first) and, after FF-P, magp-c2rescore-ff (FF, 4 x 8, --reverse). STOP file: /mnt/hot/magp_checkm2_rescore_2026-12-30/STOP.
  - 8:12 PM CST: criterion 0 PASS (ced4e23, harness.py, c0.json): the harness reproduces every stored decision of the 39 runs (F0 3,420 rows, F1 1,695, F2 1,532 MAGs, F3 711, F4 262,941 clusters; 0 mismatches; totals 1,316/514/7/0).
  - 8:16 PM CST: FF-P PASS (FFP.md, 8d5031f + 16e2e30): R2_B_H2O's 594 pool bins, 3 DIAMOND chunks, FM (L3 16 MB) and FF (L3 32 MB) byte-equal report and DIAMOND. Attempt 1 stopped on FF at the import (rsync made no code/prFBA folder), before any CheckM2 step; ffp.sh and rescore.py now create it. FF's dispatcher started 8:17 PM.
  - 8:40 PM CST: 127 of 283 done, all rc=0, I2 True, I1 True or "no stamp" (pool QC has no stamp). GPU: none (CheckM2, DIAMOND have no GPU path).
- 2026-12-30 8:33 PM CST: CUT-OVER PLAN committed (6fd1c74) before execution (analysis/cutover_2026-12-30/PLAN.md + .pdf). Current = 38 runs/salterns_rf/<S>.rf_merged + production's runs/salterns_all/SF2_C_D1.combined_031 (gains no genome; floor replay: no change, adopted as is). No moves, renames or deletes; builders (rfmerge.py, tools/rf_*.sh, refine_lane.sh, salterns run_lane.sh), dated analyses and novel_db.py unchanged. Questions for Andrew: Q1 novel DB (current runs: 553 abstained; 425 already searched, 128 new; 46 of the 335 members withdrawn 29 / trimmed 17 by the approved merge rule), Q2 KBDL (same 46 in the 15 archives), Q3 mags_kept export, Q4 rescore storage.
  - 8:41 PM CST: CUT-OVER DONE, PASS (RESULT.md + .pdf): mag_pipeline/adopted.py (table of 39 rows + resolver; `python -m mag_pipeline adopted list|verify`), rows written by make_table.py only after 117/117 fingerprints equal the post-read-tie manifests and 39/39 counts equal per_sample_totals (TOTAL row too); verify OK on the live tree, 1,316/514/7/0. pool_counts recounts pooled clusters from the pool entries (source cluster_genome), a stronger check than the plan's recorded value. Tests +7 (suite 1,590 passed, 1 skipped). README section "Which salterns run is current".
  - Hazard in force: no refine, step-6 or pool relaunch in the 39 current folders until Andrew decides on the rescore (QC stamps do not record the CheckM2 recipe).
- 2026-12-30 9:47 PM CST: CHECKM2 RESCORE DONE, NO FLIP (analysis/checkm2_rescore_2026-12-30, f58b2d4): 283/283 jobs rc 0, I2 283/283, I1 205/205 (78 unstamped pool/step-6 outputs covered by I2), recipe record in all 283. F1 0/1,695, F2 0/1,532 MAGs, F3 0/711, F4 0/262,941 clusters; F0 0 keep/HQ changes (64 iteration rows change value). Totals unchanged 1,316/514/7/0. 167 of 87,216 rows change value (max 4.69 completeness on a FAILED_QC pool bin; 3 model switches on R1_B_D1__maxbin2.Bin.022_sub). Stored tables would change: refine_summary 23 MAGs (16 kept with a _final change, 6 HQ), pool/manifest 16 entries (stored_columns_diff.tsv). 12-28 figures reproduced exactly (8/4,010 R2A_C_D2, 5/3,154 R2D). Paper (prfba-paper-e7) and slides bridge told 10:00 PM.
  - 9:59 PM CST: ADDED CHECK FMX declared (FMX.md, committed f58b2d4 9:59:24 PM, before its first job): unit magp-c2rescore-fmx reruns FF's 217 reports on FM (6x8), pass = byte-equal reports + proteins. STOP file /mnt/hot/magp_checkm2_rescore_2026-12-30/fmx/STOP. Then `fmx.py judge` -> fmx.json, fill RESULT.md (draft written), commit.
  - Storage = Andrew's Q4 (RESULT.md proposal: A in place with stock kept + re-pin adopted.py, B side by side, C keep stock; all with a QC-reuse recipe check first). HAZARD still stands: no refine/step-6/pool relaunch into the 39 folders until he decides.
- 2026-12-30 10:04 PM CST: FF COLD-LINK TRIAL STARTED (plan analysis/ff_parity/cold_link_2026-12-30/PLAN.md, 75ab085): unit magp-coldtrial runs runs/salterns_rf/ff_cold_2026-12-30/trial.sh (frozen rf_ff.sh 5da2991c = 75ab085, rf_lane.sh 84a02cee, lane.env, SPLIT; FROZEN.sha256): build R2_C_D2.rf_coldcheck (done 10:04 PM, 28,024 contigs) -> fm6 -> P (recruit/ = .rf_merged's, else NO_VERDICT) -> push -> criterion 1 record -> ffrun FF_STRACE=1 -> pull FF_CHECK=1 -> finish (poplar). Rerun-safe (marker files); STOP file in that folder. After LANE_DONE by hand: read-tie rerun on the check run only (rerun_runs.py functions with OUT/STOP redirected and a self manifest; NEVER plain --manifest R2_C_D2, which would overwrite runs/R2_C_D2.json of .rf_merged), then criteria 2-5, verdict file, then delete the check copy after the lesson is in paper+slides. Step 7 of the check run lands on /mnt/cold/magp_rf (the lane's default beside production's step 7, as for .rf_merged); step 8 on /mnt/hot/magp_rf.

## 2026-12-30 11:20 PM CST: Andrew's answers 4, 6, 7 (verified) and the plan for each
- **Source:** a human turn in the paper session (prfba-paper-e7), its transcript line 742, 2026-12-31T04:51:28Z = **10:51 PM CST**: "4) yes 5) no skip 6) yes 7) yes 9) answered in another session 10)yes i have all data use permissions." The numbering matches that session's question list (line 673, 10:44 PM CST).
- **4) "Delete the raw merged runs and the FF check copies?": yes.** Scope is the check copies only (.rf_ffcheck, .rf_splitcheck, FF's ~/fm_mirror copies and the like). Adopted runs and every record the paper cites are kept. "Raw merged runs" names nothing identifiable beyond those, so it goes on Andrew's list. Order: write the deletion list first; delete after the cold-link trial (which reads FF's mirrors) and after FMX / the Q4 swap (which read the rescore jobs).
- **6) "Extend the reference map to the 67 salterns MAGs?": yes.** Use a supplementary map behind a knob; never edit `reference_maps/gtdb_r226_acc_to_bvbrc.tsv.gz` in place (step 1's default; the pinned-REFDB reproduction depends on it). The match table comes from the paper session's 12-23 gap sweep (path asked for). Rerunning step 1 for those MAGs would change refinement, the 1,316 / 514 totals, the pins and the export, so ask Andrew whether the yes covers that before any rerun. Q1 runs on the adopted set as it is and reports the class-A recount read-only.
- **7) "Sort GUNC's file list in the pipeline, like CheckM2?": yes.** The code change is `tools/gunc_sorted.py`, used by `qc.run_gunc`, with `gunc_recipe.json` recorded. It is not enforced on reuse: the stored GUNC values of the 39 runs are in stock order. Whether to rescore stored GUNC is a new question for Andrew.
- **Still open:** Q4 in-place method yes (prfba-80 putting it to Andrew).
