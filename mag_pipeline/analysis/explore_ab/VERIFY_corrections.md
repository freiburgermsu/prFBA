> **Where the files are.** The workflow's scratchpad (`.../scratchpad/explore_ab/`, where `...` = `/tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a`) is not durable; a full copy was saved on 2026-12-18 at 2:42 AM CST to `/mnt/warm/prfba_explore_ab_2026-12-18/scratchpad_explore_ab/`. Read every `.../scratchpad/explore_ab/X` path below as `/mnt/warm/prfba_explore_ab_2026-12-18/scratchpad_explore_ab/X`. Pilot and rebin data stay in `/mnt/hot/prfba_taxfold_runs/explore_ab/`.

# Options (a) and (b) for the uncredited fragments: verified report

**Not saved.** The harness refused the write to `.../scratchpad/explore_ab/REPORT_verified.md` because subagents may not write report files. This text is the deliverable, and the orchestrator can save it. `.../scratchpad/explore_ab/REPORT.md` also does not exist; the input report came only as task text.

**How it was checked:** 2026-12-18, 2:15 to 2:40 AM CST.
- Read-only throughout: no writes anywhere, no commits, no units touched, no ssh to poplar.
- All checks were short CPU table reads on FM. No step had a GPU path; they were pandas and awk reads of existing outputs.
- Ten public BV-BRC API GET queries: 3 genome counts, 6 feature counts, 1 genome metadata. No personal data was sent.

**Path keys:**
- `...` = `/tmp/claude-1000/-home-freiburger-Documents-prFBA/3952e96b-d3b4-5e88-9398-6d8531e08c7a`
- `PIL` = `/mnt/hot/prfba_taxfold_runs/explore_ab/pilot/R2_C_D2`
- `RB` = `/mnt/hot/prfba_taxfold_runs/explore_ab/rebin`

**Layout:** Part A errors, Part B omissions and context, Part C confirmed, Part D not re-checked, Part E the corrected report in full.

---

## Part A. Errors (claim, correct value, source)

1. **Call rate for no-hit contigs.** The report says "4.97% of no-hit contigs (6.10% of their bp)", but 4.97% counts species calls only, while 6.10% covers all tiers.
   - All tiers: 68,271 of 1,356,655 contigs = **5.03%** (4.97% at species level), and 6.10% of bp (6.00% at species level).
   - Source: `ch_value/p2_contigs.json`, pooled.

2. **"72% of that new bp sits on 22 references."** The 50 sample–reference pairs with at least 100 contigs (22 distinct references) carry 51.53 Mbp.
   - That is **67.7% of the 76.11 Mbp of new bp**.
   - The 72% is their share of only the 71.11 Mbp in "eligible" pairs.
   - Sources: `ch_value/p4_newrefs.txt`; `p34_refs.json` `attach.new`.

3. **"Novel representatives raise detected reads 1.3–1.9×."** The joint vs GTDB-only sylph share is **1.31–1.62×**.
   - R2_C_D2 1.37, R2_restored_H2O 1.62, R2_restored_C_black 1.59, SF2_A_H2O 1.31.
   - Source: `/mnt/hot/clearinghouse_q234_evidence_2026-12-16/q234/C/reads_report.json`.

4. **"11,238 NCBI species have no clearinghouse genome."** What was measured is narrower: for these species, no live BV-BRC genome could be matched to a clearinghouse genome.
   - 5,903 of them have no genome with an assembly accession, so they could not be tested.
   - Only 5,335 had a testable genome that was absent.
   - So 11,238 is an upper bound, and the clearinghouse may hold these species under GTDB names.
   - Source: `ch_size/overlap.json` `missing_species_split`.

5. **"AUD 29/300 (9.7%)."** The saved file maps **27 of 300** accessions to BV-BRC (9.0%; 28 genome ids). It is still about 10%.
   - Source: `.../audit_bvbrc/r232_new_sample300_bvbrc.json`.

6. **"`cc1000_F.cc.65`, which holds 53% of the production bin."** The direction is reversed.
   - cc.65 (4.17 Mbp) holds **99.8% of `metabat2.bin.065`** (2.21 of 2.22 Mbp), and bin.065 makes up 53% of cc.65.
   - The other 1.96 Mbp of cc.65 is non-MAG: S7 0.91, S8 greedy 0.72, S8 unclustered 0.27, residual 0.06 Mbp.
   - Sources: PIL `eval/bins.tsv` (`best_prod_frac` is the share of the pilot bin, `pilot/eval.py:83`); contig overlap recomputed from `bins/fa`.

7. **"In every design [the gain] comes from CONCOCT at 1 kb."** This is wrong for U.
   - U_1.0's largest KEEP bin, Woeseiaceae (`mb1500_U.bin.56`, 2.43 Mbp, 51.2/1.3), comes from **MetaBAT2 at 1.5 kb**.
   - Each single change also meets the bar on U (exploratory cells):
     - `U_1.0mb`: MQ+ 1→3, +3.71 pp, contamination +0.00, KEEP 0→1.
     - `U_1.0cc`: MQ+ 1→4, +2.64 pp, contamination +0.62, KEEP 0→3.
   - So "MetaBAT2 1.5 kb is harmful" holds for F only.
   - Source: PIL `eval/cells.tsv`, `bins.tsv`.

8. **"Six distinct organisms" and the "Found in" column.** Across all cells there are **seven** distinct KEEP organisms.
   - The seventh is an uncultured Halanaerobiales: `cc1000_U.cc.0`, 1.51 Mbp, 57.3/3.0, GUNC pass, KEEP in U_1.0cc.
     - Best credited reference 215776.5 at 99.50 ANI (AF_ref 50.7, AF_query 81.0).
     - 86% of its bp has that reference as a credit target.
     - In U_1.0, DAS Tool picked its MetaBAT2 version (`mb1500_U.bin.25_sub`), which fails GUNC.
   - "Halanaerobiales (2094029.11) appears only in F" holds only for KEEP. In U it is MQ in every cell, already at the original floor (`mx1000_U.Bin.002`, 1.74 Mbp, 63.5/1.8, 99.05 ANI), but it fails GUNC.
   - Sources: PIL `eval/agree_bins_by_cell.tsv`, `bins.tsv`, `agree/skani.tsv`.

9. **"Removing MAG contigs does not measurably reduce confusion."** This overstates the result.
   - Removing them raises the same-group neighbour purity of credited contigs by +1.2 to +1.8 points at 1–1.5 kb (`RB/<S>/extra.json` `truth_knn_by_bin`), and by up to +5.9 at ≥5 kb (REBIN draft).
   - The pilot shows confusion of the kind Andrew describes, in both directions (Part B, item 3).
   - Supported verdict: no net gain in new genomes; confusion occurs case by case, both ways; one sample, two seeds, post hoc.

10. **"On R2A_B_H2O, REBIN gave +1 MQ, +0 HQ" for non-MAG re-binning.** The +1 is not a new genome.
    - In D7 the non-MAG CONCOCT set contributed **0 MQ bins**.
    - The extra MQ bin is a production MaxBin2 bin (`pmx` 13→14) re-scored after DAS Tool changed its contigs.
    - Source: `RB/das_eval_R2A_B_H2O.jsonl` D0/D7 `mq_by_set`.

11. **Pre-declaration time.** `PREDECLARE.txt` says "~3:20 PM" in its text, but its last write is **3:40:39 PM CST**.
    - Pilot MetaBAT2 runs on R and U had finished 3:16–3:29 PM. These were binning only, not scoring.
    - All pilot DAS Tool cells (from 3:43 PM) and CheckM2 batches (from 4:44 PM) came after the last write.
    - F's 1–1.5 kb sets and its 2.5 kb seed-1 MetaBAT2 set are REBIN's runs (`PIL/c2b/PROVENANCE.txt`). They were produced and DAS-scored before the declaration.

12. **"DAS Tool's 0.5 threshold drops bins of 0.4–0.7 Mbp that CheckM2 calls MQ."** This understates what was dropped. In U×1 kb, DAS Tool dropped ten groups of CheckM2-MQ raw bins sized 0.47–2.75 Mbp (Part B, item 1).

13. **R2_C_D2 residual table (section 3.1).** The INV vs PILOT R gap is not fully explained.
    - INV has 26,649 contigs / 44.95 Mbp; PILOT R has 27,546 / 46.89 Mbp. The gap is 897 contigs / 1.94 Mbp.
    - INV's "no-hit on a MAG below the A1 bar" explains 1.75 Mbp of it; **0.19 Mbp is unexplained**.
    - **Resolved 12-18 ~3:00 AM CST (pipeline owner; checked by the orchestrator):** the 0.19 Mbp is R2_C_D2's 100 B1 contigs, 185,613 bp (`/mnt/hot/magp_greedyB/redo_L2/R2_C_D2.gate.json`, `format.b1_counts`: contigs 100, contig_bp 185613). INV counted them as greedy members; landing 2 returns them to the queries. 797 below-bar + 100 B1 = 897 contigs, the whole gap.
    - Sources: `.../binning_inventory/per_sample.tsv`; `PIL/prep_info.json`.

14. **"Unreconciled: REBIN says R2_B_D2 lacks ≥1 kb depth."** This can be reconciled.
    - FM has `~/Documents/salterns_rollout_local/rollout_poplar/R2_B_D2/depth/` with 24 d1000 files, and all 24 poplar units have depth tables.
    - What FM lacks for those units is the raw binner output and the CONCOCT coverage table. `rollout_poplar/<S>/` holds only asm, dastool, depth and keep, with 0 `coverage_table.tsv`.
    - So REBIN was wrong on depth and right on the binner inputs. The 15 FM-local units have both.

15. **"44.4% of all pairs have no MAG hit at 80/80."** These are *unassembled* pairs with no such hit (the U tier: 462.9 M of 1,042.1 M pairs). Assembled pairs were not tested.
    - Source: `~/Documents/salterns/reassembly_2026/unassembled_gpu/results/tiers_by_sample.tsv` (ΣU/Σpairs = 0.4442); README line 52.

16. **PGFams in "all live genomes" (section 2.1).** All spot genomes carry some PGFams, but the share of CDS with one is partial.
    - Median 0.51 (20 r226-universe reps) and 0.46 (20 r232-new reps), minimum 0.11.
    - Reproduced through the API on 12-18: 172733.2083 870/2,098; 2044939.2012 412/1,823; 2026736.141 139/1,117.
    - Source: `ch_size/pgfam_spot.json`.

17. **"A direct BV-BRC lookup finds 2, and both fail QC."** BV-BRC rates both "Good": 2080321.10 CheckM 87.5/8.7, 2093808.99 33.3/0.0 (API, 12-18). No pipeline rule they fail was found, so this is unverified.

## Part B. Important omissions and context

1. **Raw-bin scores were pre-declared but never reported.**
   - U×1 kb raw sets hold 21 CheckM2-MQ bins of at least 250 kb: cc1000_U 10, mb1500_U 9, mx1000_U 2. U×orig holds 2, both MaxBin2 (`PIL/eval/raw.tsv`).
   - Grouping bins by shared bp (the same result at 10%, 30% and 50% of the smaller bin) gives **15 groups at 1 kb against 2** at the original floors. Together they hold 29.8 Mbp, 5.09 Mbp of it residual.
   - DAS Tool's 5 MQ+ bins cover 5 groups; **10 groups (0.47–2.75 Mbp) are dropped**.
   - For the 9 dropped-group bins checked, DAS Tool's own single-copy-gene estimates are 8–80% complete and 0–33% redundant (bin scores 0.08–0.42, below 0.5). CheckM2 puts them at 50.7–69.3% complete. (`cc.62` and `Bin.013` sit in the kept Woeseiaceae group.)
   - The two estimators disagree by up to 46 points; for example `mb1500_U.bin.16` is 53.6% by CheckM2 and 8% by DAS Tool.
   - Raw bins were not run through GUNC, so their KEEP status is unknown.
   - R also has raw MQ bins that DAS Tool dropped, none of them the ~0.3 Mbp organism:
     - `mx1000_R.Bin.009`, 0.63 Mbp, 67.3/7.0, at the original floor;
     - `cc1000_R.cc.54`, 0.70 Mbp, 67.8/2.3, at 1 kb;
     - `mx500_R05.Bin.047`, 0.39 Mbp, 53.6/8.2, at 0.5 kb.

2. **The KEEP gate passed a known merged bin.** F_1.0's `mb1500_F.bin.33_sub` (2.56 Mbp, 63.1/9.6, GUNC pass) counts toward F_1.0's KEEP 36.
   - It holds 0.97 Mbp of kept MAG `concoct.bin.047_sub` plus 1.59 Mbp of the 215776.5 organism.
   - REBIN scored MAG 047_sub plus the NONMAG MetaBAT2 bin of that organism (`nmb1500.bin.25`) together at 86.3/35.3. REBIN's DAS Tool estimate for `bin.33` itself was 64.7/2.0 (`RB/extras.json` `union_047sub_nmb25`).

3. **Documented confusion cases** (PIL `bins.tsv`, `bins/index.tsv`, CheckM2 `all.tsv`).
   - **With MAG contigs present (F):**
     - In all five F 1 kb cells, kept MAG bin.065 merges with 1.6–2.1 Mbp of non-MAG credited contigs into a bin that is 95–96% complete and 40–47% contaminated.
     - In U, no DAS Tool bin holds more than 10% of those 1.96 Mbp. In U's raw output, however:
       - MetaBAT2 1.5 kb forms a CheckM2-MQ bin from them (`mb1500_U.bin.16`, 1.69 Mbp, 53.6/6.7, 75% of them), which DAS Tool dropped (its own estimate: 8% complete);
       - CONCOCT puts all of them in one bin at 68.1/14.8.
     - MAG 047_sub merges with the 215776.5 organism in F_1.0 and F_1.0mb. In F_1.0cc it is lost to `cc1000_F.cc.88_sub` (3.31 Mbp, 85.3/24.5, 1.19 Mbp of MAG); the rest of that bin was not checked.
     - In U, the 215776.5 organism is KEEP in one cell (`cc1000_U.cc.0`, U_1.0cc) and GUNC-failed in the others.
   - **Without MAG contigs (U):**
     - The 2094029.11 Halanaerobiales is GUNC-clean in F (`cc.11_sub`, 66.9/6.0) and GUNC-failed in every U cell, including the original floor.
     - REBIN (`extras.json`): Balneolaceae cc.86 is clean in ALL (76.5/0), but all of its non-MAG part goes into the NONMAG chimera ncc.64 (84.3/33.3).
     - The reverse also occurs: ncc.66 (52.9/0) puts 6 of its 27 markers into the ALL chimera cc.144 (78.4/98.0).
   - **Like for like, distinct KEEP organisms:** seed 1 gives F 5, U 3; seed 2 gives F 3, U 3.

4. **Moved vs newly credited bp at the KEEP level.** The report's 7.47 Mbp moved and 1.13 Mbp residual cover 5 MQ+ bins, two of which fail GUNC.
   - U_1.0's 3 KEEP bins total 4.40 Mbp: **4.11 Mbp moved credit and 0.29 Mbp residual**, 0.25 Mbp of which is the ~0.3 Mbp organism.
   - That residual is 0.63% of R.

5. **Aligned fraction (AF) for the step-1 inference.** skani gives AF_ref 50–65% and AF_query 44–92% for the six referenced organisms against their best references. That is well above step 1's AF ≥ 15 (PIL `agree/skani.tsv`).

6. **Size framing.**
   - ATB is 2.76 M (49.3%) of the 5.61 M released genomes, and it is pathogen-skewed.
   - Without ATB: 2.41 M distinct sequences, about 1.8× BV-BRC's live genomes. With all distinct sequences (est. 5.17 M): about 3.9×.
   - "Bigger" holds on every count.

7. **The step-1 recount was redone here.** Over 1,394 final MAGs (latest iteration record): 27,268 hits and 58 untranslatable, all `length_rejected` (`runs/salterns_all/*/iter*/hits_mapped.json`).

8. **"74.7% of residual bp already in a raw bin" is mostly MaxBin2,** which assigns most ≥1 kb contigs to some bin.
   - By binner: MaxBin2 69.0%, CONCOCT 24.0%, MetaBAT2 9.1%.
   - "Dropped" covers both bins DAS Tool did not select and contigs removed by DAS Tool or refinement (`rawbins.tsv`).

9. **S3 scope.**
   - Excluding the ~14.5% already PATRIC-annotated leaves about 4.4 M of the 5.17 M distinct sequences.
   - At about 3,600 proteins per genome and 1,130 proteins/s, that is about 165 days (est.), against the report's 5.5 M and 210 days.

10. **Minor points.**
    - U at 1 kb with CONCOCT seed 2 has the same counts but 6.53% vs 6.52% of the pool.
    - Depth Pearson is 0.99967.

## Part C. Confirmed (recomputed or re-read)

- **Pilot tables:** all `cells.tsv` and `bar.tsv` numbers in the report's table, apart from A7 and B10.
- **F_1.0cc KEEP breakdown:**
  - seed 1: 28 unchanged + 4 rescued + 4 new − 2 lost (bin.065, 047_sub) = 36;
  - seed 2: 29 + 3 + 4 − 1 = 36;
  - all five F 1 kb cells lose bin.065.
- **Arms as described:**
  - Arm sizes: F 98,027, U 72,456 and R 27,546 contigs.
  - **R equals landing 2's `queries.fa` exactly** once the `R2_C_D2__unbinned|` prefix is stripped (symmetric difference 0). The `prep_info.json` `"both": 0` is a prefix artefact.
  - F at the original floors uses the production sets.
  - Depth matches production to within 2.3e-13.
  - CheckM2 differs by at most 0.70 completeness over 42 bins.
- **Production refinement:** KEEP 30→33, rescuing `maxbin2.Bin.023`, `Bin.025` and `metabat2.bin.040_sub` (`final/refine_summary.tsv`).
- **Non-KEEP final MAGs:** 340 = 233 built (551.5 Mbp) + 107 abstained (275.1 Mbp). Abstained MAGs total 485.
- **BV-BRC (re-queried 12-18, 2:17 AM CST):** 1,302,201 Bacteria + 36,248 Archaea live; 1,422,178 records in all.
- **Clearinghouse:** 5,610,043 released genomes with distinct ids, by source as reported.
- **SIZE derivations:**
  - 5.17 M = 2,405,879 + 2,763,297;
  - 14.5% = 751,511 / 5.17 M;
  - 54.1% / 73.3% / 10.3% / 4.95% PATRIC shares;
  - 57.2% of BV-BRC present as the same assembly;
  - 122,382 and 276,107 BV-BRC genomes;
  - 22,808–97,225 16S reference genomes lost.
- **GAIN:**
  - 150 / 258 / 77 abstained MAGs by class;
  - 163 B-class references;
  - self-derived 72.0% / 77.6%, independent 10.4%, unknown 17.7%;
  - annotatable 7.9% / 5.0% / 0.3%;
  - a1: 635 references / 5,389 contigs / 7.3 Mbp;
  - same-sample 15.3%, other-sample 32.2%, new 52.4%;
  - 38.6% of credited contigs reachable through other samples' MAGs;
  - reads 5.55% and 21.8%;
  - SPIRE bin 21,913,770 bp.
- **INV:**
  - unbinned 6,024.6 Mbp = 61.3% of the ≥1 kb assembly;
  - residual 2,193.0 Mbp: 72.7% under 2.5 kb, 140.4 Mbp ≥ 10 kb;
  - 500–999 bp scaffolds 6,689.7 Mbp = 40.3%;
  - 55.8% of read pairs residual no-hit.
- **REBIN primaries:**
  - neighbour MAG shares .085 / .024 / .046;
  - 1–1.5 kb purities;
  - TNF AUC .795 / .839 / .868;
  - DAS Tool D0 39/15, D7 44/15, D9 45/17;
  - swaps: NONMAG 0 of 42; D9 11, D5 19, D10 22; D9 bin.065 → 92.2/17.6;
  - union 86.3/35.3;
  - the ncc.66 / cc.86 cases;
  - the `-m 1000` error;
  - the skani 90.67 hit.
- **Citations:** `DESIGN.md:985` and `:272-273`; `WORKFLOW.md:194` and `:208-212` (MaxBin2 at line 209).
- **Pilot runtimes:** mapping 568–2,583 s; CONCOCT 2,314 / 4,176 / 6,452 s at 0.81–1.06 GB; DAS Tool 16–73 s; GUNC 614 s.
- **Tools and caches:**
  - MEGAHIT 1.2.9 at `~/Documents/metag_env/megahit/`.
  - SEED RAST at about 1,130 proteins/s: 916,596 proteins, 12:48–13:01 CST on 12-06.
  - REFDB manifest: 12,844 genomes.
  - `/mnt/hot/mag_gene_seqs`: 8,321 files, 15 GB.

## Part D. Not re-checked (kept in the report, labelled)

- **AUD:** only two JSON files are saved.
  - Not checked: its line citations (only `build_synthetic_genomes.py:159` and `refs.py:28` were spot-checked), REFDB 44.32 Gbp, PGFam cache 5.12 GB / 159,573, 23.5k genomes per deployment, 70.7% PGFam share.
  - Also not checked: 460,116 16S sequences, 3,006.8 s re-embedding, KBDL 58,594/59,141, 2.44 M Bakta pointers.
- **GAIN:** the 0.16 ANI rise; the 4 MAGs whose best hit is untranslatable.
- **SIZE:** the 16S call rates.
- **REBIN (draft only; primary file not opened):**
  - 4 of 5 NONMAG bins reappearing (`das_check_out*.jsonl`);
  - ncc.66→35.3 and ncc.97→17.6 in RES;
  - the ≥5 kb purities;
  - MetaBAT2 runtimes of 379–863 s;
  - A1 "about 0 bp" (6.9).
- **Other:**
  - MEGAHIT 4–6 h / 9 GB;
  - 40.5 CPU-hours;
  - the FM memory breaches;
  - TF lacking DAS Tool and MetaBAT2;
  - the 24 coverage tables being on poplar;
  - `VOTE_MAG_ARMS_PREDECLARE.md:7-9`.

---

