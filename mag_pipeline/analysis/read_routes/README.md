# Read routes: the logic tree and the Sankey of one sample

Two figures of every route a read pair or a contig can take through the mag_pipeline, and then through taxfold and the
`_c` cluster genomes. Made at Andrew's request at about 11 PM CST on 12-08: "create a logic tree figure and update the
sankey plot to capture the various forks and conditional logic of the many routes reads/contigs from genomics data
take". Both figures are slides 39 and 40 of the salterns brief deck (`salterns/presentation/brief_2026-12/`).

`analysis/read_flow/` is the owner session's figure, and nothing in it is changed. This directory adds two columns to
it: each cluster's step-9 outcome, and its destination after taxfold and cluster_pgenome.

## `logic_tree.png` (`logic_tree.py`)

- **What it shows.** The decision at each step, with the threshold that decides it, from the code:
  - the read lane runs through steps 1–6;
  - the contig lane runs through steps 2–7;
  - the two lanes merge at step 8, which feeds step 9 and its pool QC;
  - the analysis branch (taxfold and the `_c` genomes) is drawn in a dashed box, because `pipeline.py` does not run it
    yet.
- **Thresholds.** The script's docstring lists each threshold and the file and line it comes from.
- **Where the code disagrees with DESIGN.** The audit rule is `combined` at 0.2 / 0.05 as `refine_lane.sh` runs it;
  DESIGN's default is `competitive`. The figure shows what runs.
- **Command.** `~/Documents/py_venv/bin/python logic_tree.py --out logic_tree.png`

## `read_routes.png` and `read_routes.json` (`read_routes.py`)

- **Sample.** R2A_B_H2O: 27,080,937 read pairs; 57,886 assembly contigs.
- **This is a hybrid preview, not a production run.**
  - MAGs, steps 1–5, 8 and 9 come from `runs/R2A_B_H2O.v2`.
  - Step 6's credit comes from the production table `runs/salterns_all/R2A_B_H2O.combined_031` (tiers P ≥ 0.98,
    L ≥ 0.96). This is the table the taxfold and cluster_pgenome pilots excluded.
  - Both runs index the same raw read pairs, so they join. But production's MAG set differs from v2's.
- **Each pair is counted once, by precedence:** binned, then credited P, then credited L, then hit, then no reliable
  hit.
- **Step 8 counts are estimates.** Step 8 aligned a random 2,000,000 of v2's 19,062,088 uncredited pairs.
  - Clustered and uninformative counts are sampled × 9.531, per step-6 cell.
  - No hit is the rest of each cell. The sample's own no-hit count × 9.531 is stored beside it.
  - See `analysis/cluster_pgenome/RESULT.md`, "The 9.531 scale factor".
- **Panel A, all 27.08 M pairs.** The rows are three breakdowns of the same pairs, not one list: by step (binned,
  tier P, tier L), by MAG QC (QC-passed or failed MAG, the sum of the first three), and by step-8 fate (the rest).
  A binned pair takes the QC call of its v2 MAG (12 of v2's 28 pass). A credited pair takes production's MAG and its QC
  call (14 of 28 pass) when production credits it, and v2's otherwise.

  | route | pairs | % |
  |---|---:|---:|
  | binned into a v2 MAG (step 1) | 7,827,056 | 28.9 |
  | step 6 credit, tier P | 561,292 | 2.1 |
  | step 6 credit, tier L | 177,352 | 0.7 |
  | in a QC-passed MAG (binned + P + L) | 6,193,621 | 22.9 |
  | in a failed-QC MAG | 2,372,079 | 8.8 |
  | step 8: clustered | 2,489,614 | 9.2 |
  | step 8: too many hits (uninformative) | 81,977 | 0.3 |
  | step 8: no hit | 15,943,647 | 58.9 |

- **Panel B, the 2.49 M clustered pairs, magnified 11×.** By the cluster's step-9 outcome:

  | step-9 outcome | pairs |
  |---|---:|
  | POOLED_MQ | 11,037 |
  | FAILED_QC | 1,961,813 |
  | NOT_ASSESSABLE | 451,343 |
  | too_small | 65,421 |

  Then by destination:

  | destination | pairs | % of sample |
  |---|---:|---:|
  | pooled cluster genome | 11,037 | 0.04 |
  | folded onto a QC-passed MAG (taxfold) | 636,845 | 2.4 |
  | folded onto a failed-QC MAG (taxfold amendment 6) | 526,409 | 1.9 |
  | `_c` cluster genome | 1,048,443 | 3.9 |
  | unassigned (below the 0.01 floor, or a top hit below family) | 266,879 | 1.0 |

  Each outcome can reach several destinations; `step9.flow_sampled` in the JSON holds the crosstab, in sampled pairs.
- **Contigs** are drawn apart from the pairs. 7,707 were binned; 11,658 went to 735 step-7 genomes; 38,521 reached step
  8, where 28,943 had no hit, 9,552 clustered and 26 were uninformative.
- **Checks.** `compute` asserts that every column sums to the total, that the clustered and now-credited counts equal
  taxfold's (261,211 and 57,078 sampled pairs), and that the MAG split and destinations close. All pass.
- **Colours.** Teal for QC-passed MAGs and violet for failed-QC MAGs; tier L is hatched as a second cue. The palette
  passed a colour-vision check (Machado matrices, OKLab ΔE).
- **Commands.**

  ```
  ~/Documents/py_venv/bin/python read_routes.py compute --out read_routes.json
  ~/Documents/py_venv/bin/python read_routes.py plot --json read_routes.json --out read_routes.png
  ```
