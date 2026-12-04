# Species groups on the saved CAN_2 nanopore leave-one-MAG-out runs (2026-12-04)

Runs on FM, CPU only, between 1:34 PM and 1:45 PM CST on Friday 2026-12-04. Each stage ran as a `systemd-run --user` unit with `MemoryMax=24G`, `CPUWeight=20` and `Nice=10`, using at most 7 threads.

**Code:**
- `mag_read_lca.py` on branch `species-groups` (written in a worktree at base 9cd6af3; committed with these results).
- Its sha256 is `29a80e4258d3d8ac5beba95fc820601a4a872a463b3fa8405f967c6eb8cbd2c2`.
- The main-tree `mag_read_lca.py` was not used or changed.

**Species groups:**
- `meta/mag_species_groups_291.json`: 12 MAG → representative entries forming 11 groups. The *Competibacter* trio is CAN_2_bin.85 and CAN_4_bin.192, both mapped to CAN_5_bin.106.
- The ext lane uses `meta/genome_groups_extG.json`, which is `step1/genome_groups_exclusive.json` plus the 12 MAG entries: 164 keys, with no shared keys.

**Driver:** `prFBA-species-groups/kaiju_read_recruitment/scripts/species_groups_nt_lca.sh`, with the stages build, rescore, looC and calibrate. It mirrors `run_nt_lca.sh`, `rescore_nt_lca.sh` and `calibrate_nt_lca.sh` with three changes: the group file, `--backend cpu`, and the 4-field `--loo` that `--gate-pool` requires.

## 1. Builds and checks

| new DB | built like | contigs | bases | `nodes.dmp` / `names.dmp` vs old | genomes.tsv (kind, included, n_contigs, length, path) | contig headers vs old `db.fna` |
|---|---|---|---|---|---|---|
| db_magG | db_mag | 16,760 | 1,065,668,127 | identical | identical | identical (16,760) |
| db_magG_looA | db_mag_looA | 16,572 | 1,022,235,314 | identical | identical | identical |
| db_magG_looB | db_mag_looB | 16,668 | 1,037,403,838 | identical | identical | identical |
| db_extG | db_ext | 48,260 | 1,638,012,771 | identical | identical | identical (48,260) |
| db_extG_looA | db_ext_looA | 48,072 | 1,594,579,958 | identical | identical | identical |
| db_extG_looB | db_ext_looB | 48,168 | 1,609,748,482 | identical | identical | identical |

- All six use `--no-index`. `classify --paf` reads only `genomes.tsv`, `nodes.dmp` and `names.dmp`.
- The `nodes.dmp` md5 is `a38ed9311aeb909ee2d600fb4d7ce8be` for every new DB. Taxids are unchanged, because the default `--member-leaves keep` does not delete nodes.
- Only the `leaf_taxid`, `leaf_name` and `group` columns of `genomes.tsv` change, and only for the 12 member MAGs. This was checked with a diff in all six pairs.
- The new `db.fna` files were deleted after the check, as `run_nt_lca.sh` does.
- **Set C** holds out the whole trio:
  - `work/loo_C.txt` lists CAN_2_bin.85, CAN_5_bin.106 and CAN_4_bin.192.
  - `work/reads/loo_C.fastq` holds their 22,092 recovered reads (11,429 + 5,759 + 4,904), extracted with the `run_pilot.sh` loo snippet.
  - `db_magG_looC` and `db_extG_looC` were built with `--exclude @loo_C.txt --exclude-species`. The mag DB excludes the 3 MAGs; the ext DB excludes the 3 MAGs plus GCA_035447285.1.
  - Both were classified with minimap2 on `db.fna`, using the saved runs' command (`-c -x map-ont --secondary=yes -t 6 -N 50 -p 0.5`).
  - minimap2 peak RSS was 8.0 GB (mag) and 12.6 GB (ext); the set C unit ran for 3 min 40 s.
- **Rescoring:**
  - `classify --paf` ran on the 14 saved PAFs (full, looA and looB, plus CAN_1, 3, 4 and 5, in both lanes), writing `out/grp_<run>`.
  - Each was run against the lane's full grouped DB, as `rescore_nt_lca.sh` does.
  - `out/grp_{mag,ext}_{full,looA,looB}.paf.gz` are symlinks to the saved PAFs; `calibrate` reads `PREFIX.paf.gz`.
- **Legacy check:**
  - The new code run with today's arguments against the ungrouped DBs wrote `out/calibration_{mag,ext}_recheck.json`.
  - These match every legacy key in `out/calibration_{mag,ext}.json`: 0 mismatches over 5,956 (mag) and 6,488 (ext) values.

## 2. Leave-one-MAG-out false leaf credit: separate pools, never one "18.5% → x" number

**Pools:**
- **absent**: reads of a MAG whose leaf keeps no other genome in its leave-out DB.
- **present**: reads of a MAG whose conspecific stays in that DB, here CAN_2_bin.85 in set A.

All grouped runs pass `--gate-pool absent` and give every leave-out DB in the 4th `--loo` field.

Each cell is wrong_leaf / right_leaf, with n in reads.

**mag lane** (291 MAGs)

| pool | t_species 0.95 | 0.975 | 0.985 |
|---|---|---|---|
| legacy, ungrouped A+B (`calibration_mag.json`) | **18.5%** / 0.0% (41,730) | 8.8% / 0.0% | 4.3% / 0.0% |
| grouped A+B, absent (CAN_2_bin.85 tested as present) | **4.1%** / 0.0% (30,301) | 1.8% / 0.0% | 1.3% / 0.0% |
| set C alone: trio absent | **8.5%** / 0.0% (22,092) | 5.2% / 0.0% | 3.4% / 0.0% |
| grouped A+B+C, absent | **5.9%** / 0.0% (52,393) | 3.2% / 0.0% | 2.1% / 0.0% |
| present: CAN_2_bin.85 with CAN_5_bin.106 and CAN_4_bin.192 in the DB | 4.0% / **55.6%** (11,429) | 2.7% / 26.6% | 2.1% / 11.8% |
| grouped A+B, all pool (blends in present successes; for reference only) | 4.0% / 15.2% (41,730) | 2.0% / 7.3% | 1.5% / 3.2% |

**ext lane** (291 MAGs + 152 references)

| pool | t_species 0.95 | 0.975 | 0.985 |
|---|---|---|---|
| legacy, ungrouped A+B, all (`calibration_ext.json`) | 20.3% / 21.7% (41,730) | 9.2% / 16.7% | 4.3% / 11.3% |
| legacy, ungrouped A+B, absent (from the recheck) | 27.0% / 0.0% (30,127) | 12.1% / 0.0% | 5.5% / 0.0% |
| grouped A+B, absent | **5.2%** / 0.0% (18,698) | 2.2% / 0.0% | 1.4% / 0.0% |
| set C alone: trio absent | **13.0%** / 0.0% (22,092) | 6.6% / 0.0% | 3.6% / 0.0% |
| grouped A+B+C, absent | **9.4%** / 0.0% (40,790) | 4.6% / 0.0% | 2.6% / 0.0% |
| present: CAN_2_bin.85 plus 6 MAGs kept by their references | 4.3% / **68.8%** (23,032) | 2.7% / 43.3% | 1.7% / 26.2% |

- **The A+B+C `loo_pooled` (all) is not quoted.** CAN_2_bin.85's reads are in both A and C, so they would be counted twice.
- **The A+B absent pool is the 4.0% that was set aside after the fact** (preliminary 4.06%, now reproduced: 0.0406, n 30,301). It does not succeed 18.5%: the trio never leaves that DB.
- **The whole-species absence test is set C.** At 0.95, 8.5% of the trio's reads land on another leaf in the mag lane and 13.0% in the ext lane.
- **At 0.95 in the A+B+C absent pool,** the rest of the absent reads split as follows:

  | lane | right clade | wrong clade | unclassified |
  |---|---|---|---|
  | mag | 48.7% | 5.8% | 39.6% |
  | ext | 49.2% | 5.8% | 35.5% |

**Per left-out MAG, at t_species 0.95**

| lane | DB | set | MAG | state | reads | wrong / right leaf | top wrong leaf (share of the MAG's reads) | top wrong genome |
|---|---|---|---|---|---|---|---|---|
| mag | ungrouped | A | CAN_2_bin.85 | absent | 11,429 | 56.9% / 0.0% | CAN_5_bin.106 33.3% | CAN_5_bin.106 |
| mag | grouped | A | CAN_2_bin.85 | present | 11,429 | 4.0% / 55.6% | coasm_bin.386 1.0% | CAN_4_bin.140 |
| mag | grouped | C | CAN_2_bin.85 | absent | 11,429 | 10.0% / 0.0% | coasm_bin.138 2.2% | coasm_bin.138 |
| mag | grouped | C | CAN_4_bin.192 | absent | 4,904 | 7.7% / 0.0% | coasm_bin.365 2.3% | coasm_bin.365 |
| mag | grouped | C | CAN_5_bin.106 | absent | 5,759 | 6.3% / 0.0% | coasm_bin.365 1.7% | coasm_bin.365 |
| mag | ungrouped | B | coasm_bin.365 | absent | 461 | 21.9% / 0.0% | CAN_2_bin.85 15.4% | CAN_2_bin.85 |
| mag | grouped | B | coasm_bin.365 | absent | 461 | 22.8% / 0.0% | CAN_5_bin.106 (shared leaf) 22.3% | CAN_2_bin.85 16.3% |
| mag | either | A | CAN_1_bin.210 | absent | 1,128 | 26.6% / 0.0% | coasm_bin.277 23.1% | coasm_bin.277 |
| ext | grouped | C | CAN_2_bin.85 | absent | 11,429 | 14.5% / 0.0% | CAN_4_bin.72 6.5% | GCA_037045535.1 |
| ext | grouped | C | CAN_4_bin.192 | absent | 4,904 | 12.3% / 0.0% | CAN_4_bin.72 6.2% | coasm_bin.365 |
| ext | grouped | C | CAN_5_bin.106 | absent | 5,759 | 10.5% / 0.0% | CAN_4_bin.72 5.0% | GCA_035446685.1 |

- **Trio-absent reads scatter.** No single *Competibacter* MAG absorbs them. The design expected CAN_4_bin.116 and coasm_bin.55 to be the recipients; neither is in the top recipients.
- **The ext-lane excess in set C (13.0% vs 8.5%) comes from references.** 1,335 of the 22,092 trio reads (6.0%) go to CAN_4_bin.72's leaf, and for 1,334 of them the best hit is one of its 8 grouped references, not the MAG itself:
  - all 8 references are *Competibacter_A* sp037045535;
  - four of them take 1,237 of the reads: GCA_037045535.1 (351), GCA_044228565.1 (335), GCA_035446685.1 (326) and GCA_035440045.1 (225);
  - those four sit at 96.9–99.1% ANI to CAN_4_bin.72;
  - CAN_4_bin.72 is genus *Competibacter_A*, while the trio is *Competibacter*.
- **Part of that is already there with every genome in the DB.** In `grp_ext_full`, 290 of the 22,092 trio reads sit at a non-trio species leaf, 260 of them at CAN_4_bin.72. In the mag lane the count is 5, and none of them is at CAN_4_bin.72.
  - Those 290 reads are truth-label disagreements: the truth label comes from the MAG-only mapping. They are not false credit caused by the absence.
  - **Net of that baseline, set C's false leaf credit is 11.7% in the ext lane** (2,580 of 22,092 reads; 1,075 of them at CAN_4_bin.72), against 13.0% raw. The mag lane barely moves: 1,878 net, 8.5%.
  - The effect comes from the references, not from the grouping. The ungrouped runs put trio reads on CAN_4_bin.72's leaf as well: 260 in `ext_full` and 369 of CAN_2_bin.85's reads in `ext_looA`, against 0 and 1 in the mag lane.
  - So same-species references let a leaf take reads of a neighbouring genus.
- **coasm_bin.365's false credit rose slightly (21.9% → 22.8%).** This was expected: ties inside the trio now resolve to the shared leaf instead of climbing to the genus node.
- **CAN_1_bin.210 is unchanged.** Its neighbour, the *Dokdonella* pair at 94.6% ANI, is ungrouped.

## 3. Chosen thresholds (identity gate, target false leaf ≤ 5% / ≤ 10%)

| lane | run | gate pool | ≤ 5%: t_species | wrong_leaf there | own leaf recall | ≤ 10%: t_species | own leaf recall | ≤ 5%: t_deficit (own recall) |
|---|---|---|---|---|---|---|---|---|
| mag | legacy | all (A+B) | 0.985 | 4.3% | 49.9% | 0.975 | 64.2% | 0.005 (52.3%) |
| mag | grouped A+B | absent | 0.945 | 4.7% | 82.1% | 0.915 | 86.9% | 0.04 (84.4%) |
| mag | grouped A+B+C | absent | **0.96** | 4.8% | 76.6% | 0.92 | 86.4% | 0.0225 (75.5%) |
| ext | legacy | all (A+B) | 0.985 | 4.3% | 51.0% | 0.975 | 64.6% | 0.005 (53.6%) |
| ext | grouped A+B | absent | 0.955 | 4.5% | 78.3% | 0.925 | 84.5% | 0.0325 (81.3%) |
| ext | grouped A+B+C | absent | **0.975** | 4.6% | 65.5% | 0.95 | 80.0% | 0.0125 (66.1%) |

- **Use the A+B+C rows.** The A+B rows are under-stressed: the trio is never absent there, and the calibrate WARNING says so.
- **The ext A+B+C absent pool has a gap of its own.** Six reference-backed MAGs, with 11,603 reads, are tested only as present, because their references stay in every leave-out DB: CAN_1_bin.98, CAN_2_bin.125, CAN_3_bin.221, CAN_5_bin.40, CAN_2_bin.159 and CAN_5_bin.177. calibrate warns about this.
- **The ext 0.975 pick is pushed up by the reference-borne credit in set C** (§2). Net of the full-run baseline, set C is 11.7%, still above the mag lane's 8.5%.
- **Applying the legacy rule to the grouped A+B all pool** gives 0.945 (mag) and 0.95 (ext) at 5%. Those picks are not valid, because the pool includes present successes.
- **Own leaf recall uses the `--db` leaf as truth**, which is circular (NUCLEOTIDE_LCA.md §3). For the same t_species, grouping raises it only slightly:

  | lane | t_species | ungrouped | grouped | precision (ungrouped → grouped) |
  |---|---|---|---|---|
  | mag | 0.95 | 79.6% | 80.6% | 0.9992 → 0.9997 |
  | mag | 0.985 | 49.9% | 50.5% | 0.9994 → 0.9998 |
  | ext | 0.95 | 78.4% | 80.0% | 0.965 → 0.974 |
- **Genus and family tiers at the new thresholds** (`clade_tiers` in the A+B+C files): holding wrong-clade calls ≤ 5% now needs a higher `t_family` than the 0.80 picked before:

  | lane | t_species | t_genus | t_family |
  |---|---|---|---|
  | mag | 0.95 | 0.95 | 0.81 |
  | mag | 0.96 | 0.96 | 0.82 |
  | ext | 0.95 | 0.95 | 0.81 |
  | ext | 0.975 | 0.97 | 0.85 | At the current defaults (0.95 / 0.95 / 0.80), wrong-clade calls in the A+B+C absent pool are 5.8%.
- **Knob profiles:** `calibrate_nt_lca.sh` passes no `--knobs-json`, so the `nt_lca_knobs_ont_strict.json` runs were not repeated. The strict profile's species gate is the 0.985 column of §2: the A+B+C absent pool is at 2.1% (mag) and 2.6% (ext), and set C alone at 3.4% and 3.6%.

## 4. Per-sample leaf credit (default knobs; the saved PAFs rescored)

| sample | mag: leaf % before → after | change | ext: leaf % before → after | change |
|---|---|---|---|---|
| CAN_1 | 67.39 → 68.08 | +0.69 | 69.87 → 70.53 | +0.66 |
| CAN_2 | 62.83 → 63.56 | +0.73 | 65.37 → 66.07 | +0.70 |
| CAN_3 | 64.30 → 65.00 | +0.70 | 66.69 → 67.36 | +0.68 |
| CAN_4 | 75.48 → 75.66 | +0.18 | 78.38 → 78.55 | +0.17 |
| CAN_5 | 76.26 → 76.40 | +0.14 | 78.81 → 78.95 | +0.14 |

- **Classified reads are identical before and after in all 10 runs.** Only the split between leaf and genus node moves:
  - an LCA tie between two group members used to climb to the genus node;
  - it now lands on the shared leaf.
- In CAN_2 (mag), the gain is +728 reads. Of these, +692 come from the trio: the *Competibacter* genus node drops from 692 reads to 0.

## 5. *Competibacter* trio rows in `.mags.tsv` (CAN_2, full run)

| lane | table | CAN_5_bin.106 nt_leaf (own / ref) | CAN_2_bin.85 | CAN_4_bin.192 | trio sum | genus node reads | species_rep, group size, in_db |
|---|---|---|---|---|---|---|---|
| mag | before (`mag_full`) | 4,585 (4,585 / 0) | 9,288 | 3,992 | 17,865 | 692 | – (three leaves: 204, 96, 159) |
| mag | after (`grp_mag_full`) | 18,557 (18,557 / 0) | 0 | 0 | 18,557 | 0 | CAN_5_bin.106, 3, 3 (all on leaf 204) |
| ext | before (`ext_full`) | 5,906 (4,167 / 1,739) | 8,660 | 3,885 | 18,451 | 669 | – |
| ext | after (`grp_ext_full`) | 19,120 (17,381 / 1,739) | 0 | 0 | 19,120 | 0 | CAN_5_bin.106, 3, 3 |

- After grouping, the member rows keep the shared `leaf_taxid` 204 with `nt_leaf` 0 and `pct_leaf` 0.0000.
- CAN_5_bin.106 becomes 18.5% of CAN_2's reads (mag lane), up from 4.6%.

## 6. Sum check: sum(`nt_leaf` over `.mags.tsv` rows) = summary `leaf_reads`

Each table was parsed directly; the check does not use `summary.mags_table`.
- **All 16 grouped runs are equal:**
  - mag lane: `grp_mag_{full,looA,looB,looC,CAN_1,CAN_3,CAN_4,CAN_5}` give 63,615 / 7,636 / 403 / 1,883 / 67,839 / 65,191 / 75,581 / 76,820;
  - ext lane: `grp_ext_*` give 66,130 / 15,863 / 1,961 / 2,870 / 70,279 / 67,567 / 78,465 / 79,385.
  - Each table has 291 rows, and 23 of them sit on shared leaves.
- **The 14 old runs are equal too.** These DBs never grouped MAG onto MAG, so the old nt_lca tables never double counted. The double counting the fix addresses was in the campaign DBs with MAG → representative maps.

## Files

All paths are under `kaiju_read_recruitment/work/nt_lca/` unless stated otherwise. Everything is new; no existing file was overwritten.

| What | Paths |
|---|---|
| Group file (ext lane) | `meta/genome_groups_extG.json` |
| DBs (no `db.fna`) | `db_magG`, `db_magG_loo{A,B,C}`, `db_extG`, `db_extG_loo{A,B,C}` |
| Set C inputs | `../loo_C.txt`, `../reads/loo_C.fastq` |
| Classify outputs | `out/grp_*` |
| Calibration | `out/calibration_grp_{mag,ext}.json` (A+B), `out/calibration_grp_{mag,ext}_abc.json` (A+B+C), `out/calibration_{mag,ext}_recheck.json` |
| Comparison | `out/species_groups_compare.json` |
| Logs | `grp_logs/` |
| Scripts | `kaiju_read_recruitment/scripts/species_groups_nt_lca.sh`, `species_groups_verify.py`, `species_groups_compare.py` |
| Tracked copies | `kaiju_read_recruitment/results/species_groups/`: this file, `species_groups_compare.json`, `calibration_grp_{mag,ext}{,_abc}.json`, `genome_groups_extG.json`, `mag_species_groups_291.json`, `loo_C.txt` |
