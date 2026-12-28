# Step-7 label correction on the 39 production samples

2026-12-28, MAG pipeline session.
All times are US Central (CST).

Andrew, 2026-12-28 about 1:09 AM: "yes proceed with the rewrite, after demonstrating that it exactly reproduces the results as if the samples were rebuilt."

## In short

- **The correction reproduces a rebuild exactly.**
  On the gate sample R2_restored_D_shore, after the correction, 1,280 of the 1,281 step-7 genomes are byte for byte what a full pipeline rebuild writes (the rebuild run `rf_control_pinned`, with production's 12,844 reference genomes).
  The one genome left was skipped on purpose (below) and is identical to the rebuild apart from its label.
- **It can be undone.**
  A restore put every file back to its old bytes, modification time and stamps (0 problems), and a second correction gave the same result as the first.
- **Every sample was checked against a rebuild before it was changed.**
  All 44,626 step-7 genomes of the 39 samples were rebuilt one by one and compared: 44,599 are identical to their rebuild once the labels are corrected, 27 were skipped (below), and none differs. The build code did not change during the check.
  The correction was then applied to the 44,599 and verified in all 39 samples, with none refused (finished 3:54 AM).
- **Only the labels change.**
  The four header fields (taxonomy, scientific name, domain, warnings) are set to what the converter of 2026-12-16 writes; gene content, features and functions are untouched.
  9,328 genomes (21%) were labeled Bacteria although archaeal, and now say Archaea; 16 merged genomes whose source genomes span both domains now say Unknown; 36,300 scientific names (81%) become more specific.
- **No later table reads these labels.**
  The 12-27 gate (`GATE_R2D_REPORT.md`) rebuilt R2_restored_D_shore with today's converter (the new labels) and production's reference set: every table from step 6 to the clearinghouse equaled production's, which was built with the old labels.
- **Why it was needed.**
  The refine-first lanes link production's step-7 genomes instead of rebuilding them (16 GB of disk saved per sample).
  Without the correction, a merged run would mix labels written by two versions of the converter.

## Corrections (2026-12-28, after the manuscript session's review)

- Production's step-7 genomes were written from 2026-12-11 10:58 AM to 2026-12-16 4:55 AM CST (file times of all 44,626 genome objects of the 39 samples), not all on 12-15; all before the converter fix of 12-16 12:15 PM.
- The old converter took the domain from the first lineage element ("cellular organisms"), so its test for archaea always failed and every genome became Bacteria; it voted the first seven lineage elements by position, which could also mix the lineages of a merged genome's sources.
- The 786 names "on another branch" are names not nested in the old lineage. Per the manuscript session, 72 of them were "Unknown" and most others were unranked or informal names, so at most about 110 are ranked-taxon reclassifications.
- "Every table equaled production's" has one exception, a row of the clearinghouse read profile that does not depend on step-7 genomes (`GATE_R2D_REPORT.md`, Corrections).
- A fourth label field, warnings, changed in 152 genomes (136 "source genomes disagree at phylum", 16 "source genomes span domains"): the manuscript session's count, recounted here on 12-28 from the check files on /mnt/hot (each genome's old and new warnings). `labels_old_new.tsv.gz` does not list warnings; the check files do.

## What changed in the labels

Production's step-7 genomes were built between 2026-12-11 and 2026-12-16 4:55 AM CST (the gate sample's on 12-15; see Corrections) by the BV-BRC converter as it was before its domain fix of 2026-12-16 (`codiffusion_bioreactor/bvbrc_to_kbase_genome.py`, commits d4a2463, 849e0c8 and d1d167c):

- the domain and the ranked lineage now come from the NCBI taxonomy dump, not from the first element of the lineage string;
- the genome id's taxon id is trusted only when it agrees with BV-BRC's lineage;
- a merged genome whose source genomes span two domains gets domain, taxonomy and name "Unknown".

The old converter wrote "Bacteria" as the domain of every genome (all 44,599 checked).
It cut the lineage at its seventh element, often at an unranked NCBI node ("environmental samples", "unclassified Bacteroidota") or at "None", and wrote "Unknown" for 72 genomes that the new converter names (e.g. Haloarcula sp. HT12).

| Domain | Genomes |
|---|---|
| Bacteria, unchanged | 35,255 |
| Bacteria → Archaea; the old lineage already named Archaea | 9,264 |
| Bacteria → Archaea; the old lineage was "Unknown" | 64 |
| Bacteria → Unknown; the source genomes span both domains (the converter's mixed-domain rule) | 16 |
| **Total** | **44,599** |

| How the scientific name changes | Genomes | Share |
|---|---|---|
| unchanged | 2,725 | 6.1% |
| more specific: the old name is an ancestor in the new lineage (e.g. Burkholderiaceae → Cupriavidus agavae) | 36,300 | 81.4% |
| the old name was a placeholder ("None", "environmental samples", "unclassified …", "… incertae sedis", "… group") | 4,762 | 10.7% |
| another branch: an NCBI reclassification (e.g. Oscillospiraceae → Acetivibrio alkalicellulosi), or an old unranked suborder (Cystobacterineae → Anaeromyxobacter sp. PSR-1) | 786 | 1.8% |
| less specific: the new name is in the old lineage (old lineages that ended in an unrelated name, e.g. "Pseudomonadota bacterium; Candidatus Actinomarinales") | 10 | 0.02% |
| "Unknown" (mixed-domain rule) | 16 | 0.04% |
| **Total** | **44,599** | |

The full table of old and new labels for every genome is `header_pass/labels_old_new.tsv.gz` (one row per genome: key, sample, check result, old and new domain, name and lineage).
The journals on /mnt/hot keep, for every file changed, its old header fields, sha256, size and modification time and the old taxonomy file, from which a restore rebuilds the old bytes and checks them against the old sha256.

## How it was done

The tool is `mag_pipeline/step7_headers.py`; the drivers are `tools/step7_headers_apply_all.sh` and the check unit's command.
Every step ran on the CPU: it parses and rewrites JSON files, and has no GPU path.

1. **check** (writes nothing in the run).
   Each built genome is rebuilt in /dev/shm with today's code, from the run's own selection record, and only from the caches.
   A genome whose rebuild would fetch something, or whose source changed since the build, is skipped with the reason.
   Then production's genome file and genome object get exactly the rebuild's four header fields, written with the file's own formatting, and the result must have the rebuild's sha256.
   The provenance file is compared as JSON: its key order follows Python's hash seed, so two builds of the same genome differ in bytes (seeds 1, 2 and 3 gave identical genome, object and taxonomy bytes and different provenance bytes).
2. **apply** (only genomes whose check is "equal").
   Each file must still have the sha256 the check read.
   The old values are written to a journal before the file is replaced; the new file keeps the old modification time, because step-7 reuse reads it as the build time.
   The run's progress.json and manifest.json get the new sha256, size and label copies, and `synth/header_fix.json` records the pass.
3. **verify**: the files on disk, their stamps and the label copies must match the check.
4. **restore** (tested on the gate sample): puts back the old bytes, times and stamps from the journal.

The check rebuilt each sample with 12 to 16 worker processes (1:24 to 2:32 AM).
At most 6 runs on /mnt/hot and 2 on /mnt/cold were then corrected at once, at about 1.8 genomes per second per run (2:04 to 3:54 AM).

## The demonstration on the gate sample

| Comparison | Genomes compared | Identical | Different | Note |
|---|---|---|---|---|
| production before the correction vs an unpinned rebuild (`rf_control`) | 1,278 | 0 | 1,278 | every difference is in the header fields and their stamps |
| production after the correction vs the unpinned rebuild | 1,278 | 1,277 | 1 | the skipped genome; the two runs' sets differ by one reference genome (1914406.3) |
| production after the correction vs the pinned rebuild (`rf_control_pinned`) | 1,281 | 1,280 | 1 | the skipped genome: no other difference, 2,178 of 2,178 features equal |
| after the restore | 1,280 restored | | | bytes, times, stamps and copies back to the old values: 0 problems (`header_pass/r2d_demonstration/restore_check.json`) |
| after the second correction vs the pinned rebuild | 1,281 | 1,280 | 1 | same as the first correction |

Production's genomes were built with older versions of four files than today's (`mag_pipeline/synth.py`, `build_synthetic_genomes.py`, `pfunc_estimator.py` and the converter).
After the correction their bytes equal today's rebuild, so the code changes since 12-15 touch only the labels of these genomes.
After the correction, `pipeline run --dry-run` on production marks every stage "skip (done)".
The first correction found 3,809 of the gate sample's step-7 files hard-linked by its 12-27 test runs; those runs keep the old bytes, because the corrected file is a new inode. After the deletion of 12-28 only `R2_restored_D_shore.rf` (kept until Andrew decides) still holds them; the journals rebuild them in any case.
The second correction found none (the test runs' links had already been parted from production's files).

## Per sample

"Corrected" counts the genomes rewritten; "Verified" is the verify pass on the sample after its correction.

| Sample | Genomes built | Identical to rebuild | Skipped | Domain changed | Name changed | Corrected | Verified |
|---|---|---|---|---|---|---|---|
| R1_A_D1 | 1,545 | 1,545 | 0 | 417 | 1,491 | 1,545 | yes |
| R1_A_D2 | 1,388 | 1,386 | 2 | 220 | 1,325 | 1,386 | yes |
| R1_A_H2O | 363 | 363 | 0 | 103 | 356 | 363 | yes |
| R1_B_D1 | 1,918 | 1,917 | 1 | 487 | 1,845 | 1,917 | yes |
| R1_B_D2 | 1,497 | 1,497 | 0 | 237 | 1,440 | 1,497 | yes |
| R1_B_H2O | 542 | 542 | 0 | 180 | 529 | 542 | yes |
| R1_C_D1 | 1,559 | 1,559 | 0 | 473 | 1,491 | 1,559 | yes |
| R1_C_D2 | 1,585 | 1,585 | 0 | 518 | 1,519 | 1,585 | yes |
| R1_C_H2O | 687 | 686 | 1 | 142 | 655 | 686 | yes |
| R2A_A_D1 | 1,522 | 1,520 | 2 | 21 | 1,419 | 1,520 | yes |
| R2A_A_D2 | 1,487 | 1,486 | 1 | 68 | 1,372 | 1,486 | yes |
| R2A_A_H2O | 951 | 950 | 1 | 19 | 881 | 950 | yes |
| R2A_B_D1 | 1,177 | 1,176 | 1 | 53 | 1,075 | 1,176 | yes |
| R2A_B_D2 | 1,290 | 1,289 | 1 | 55 | 1,178 | 1,289 | yes |
| R2A_B_H2O | 715 | 715 | 0 | 7 | 656 | 715 | yes |
| R2A_C_D1 | 1,502 | 1,502 | 0 | 44 | 1,390 | 1,502 | yes |
| R2A_C_D2 | 1,818 | 1,818 | 0 | 25 | 1,681 | 1,818 | yes |
| R2A_C_H2O | 895 | 895 | 0 | 13 | 829 | 895 | yes |
| R2_A_D1 | 1,491 | 1,490 | 1 | 318 | 1,399 | 1,490 | yes |
| R2_A_D2 | 1,220 | 1,217 | 3 | 837 | 1,185 | 1,217 | yes |
| R2_A_H2O | 817 | 817 | 0 | 793 | 814 | 817 | yes |
| R2_B_D1 | 1,522 | 1,521 | 1 | 368 | 1,444 | 1,521 | yes |
| R2_B_D2 | 2,185 | 2,184 | 1 | 524 | 2,097 | 2,184 | yes |
| R2_B_H2O | 804 | 804 | 0 | 779 | 801 | 804 | yes |
| R2_C_D1 | 1,597 | 1,596 | 1 | 210 | 1,515 | 1,596 | yes |
| R2_C_D2 | 1,019 | 1,019 | 0 | 143 | 965 | 1,019 | yes |
| R2_C_H2O | 816 | 815 | 1 | 787 | 813 | 815 | yes |
| R2_restored_C_black | 1,432 | 1,431 | 1 | 101 | 1,347 | 1,431 | yes |
| R2_restored_D_shore | 1,281 | 1,280 | 1 | 409 | 1,178 | 1,280 | yes |
| R2_restored_H2O | 97 | 96 | 1 | 0 | 90 | 96 | yes |
| SF2_A_D1 | 587 | 586 | 1 | 11 | 494 | 586 | yes |
| SF2_A_D2 | 1,051 | 1,051 | 0 | 69 | 959 | 1,051 | yes |
| SF2_A_H2O | 955 | 954 | 1 | 29 | 846 | 954 | yes |
| SF2_B_D1 | 901 | 901 | 0 | 69 | 806 | 901 | yes |
| SF2_B_D2 | 1,248 | 1,247 | 1 | 359 | 1,160 | 1,247 | yes |
| SF2_B_H2O | 797 | 795 | 2 | 14 | 699 | 795 | yes |
| SF2_C_D1 | 558 | 557 | 1 | 17 | 480 | 557 | yes |
| SF2_C_D2 | 1,030 | 1,030 | 0 | 406 | 960 | 1,030 | yes |
| SF2_C_H2O | 777 | 777 | 0 | 19 | 690 | 777 | yes |
| **All 39** | **44,626** | **44,599** | **27** | **9,344** | **41,874** | **44,599** | **39 of 39** |

## The skipped genomes

27 genomes in 22 samples were left unchanged.
Each one's gene-DNA file in the shared gene-DNA store had been rewritten after production's build, so the check could not show that a rebuild gives the same gene content, and skipped it on purpose.
They keep the old label in production.

The refine-first lanes do not link these genomes from production; they rebuild them, because step-7 reuse applies the same rule (`fragments.py`, "source gene DNA written since the build").
So the merged runs carry today's label for them.
Shown on the gate sample: in its merged run, the skipped genome 1121016.3 is a new file (a different inode) labeled "Arhodomonas aquaeolei", where production's still says "Ectothiorhodospiraceae"; a linked genome such as 1001822.3 shares production's inode.
SF2_C_D1 has no lane (it gains no genome), so its one skipped genome keeps the old label.

Skipped per sample: R1_A_D2 2, R1_B_D1 1, R1_C_H2O 1, R2A_A_D1 2, R2A_A_D2 1, R2A_A_H2O 1, R2A_B_D1 1, R2A_B_D2 1, R2_A_D1 1, R2_A_D2 3, R2_B_D1 1, R2_B_D2 1, R2_C_D1 1, R2_C_H2O 1, R2_restored_C_black 1, R2_restored_D_shore 1, R2_restored_H2O 1, SF2_A_D1 1, SF2_A_H2O 1, SF2_B_D2 1, SF2_B_H2O 2, SF2_C_D1 1.

## Records

- In the repository, `analysis/refine_first_merge/header_pass/`: each sample's check summary (`checks/`), correction record and verify result (`apply/`), the per-sample table (`samples.tsv`), the totals (`totals.json`), the table of old and new labels (`labels_old_new.tsv.gz`), and the gate sample's comparisons and restore test (`r2d_demonstration/`; the check after the restore is `restore_check.json`, saved from the session's output on 12-28 because it was not written to a file when it ran).
- On /mnt/hot/magp_rf/step7_headers/: the per-genome check files (`check/*.check.jsonl.gz`, 52.9 MB; 60.3 MB with the logs), the journals (`journal/`, 134.9 MB) and the gate sample's trial (`r2d/`, 3.9 MB), 199 MB in all.
  A restore needs the journals, and the check files are the only per-genome record of the warnings field and of the skipped genomes' checks (`labels_old_new.tsv.gz` lists neither). They are kept indefinitely, with no end tied to the lanes.
- Tool: `mag_pipeline/step7_headers.py`; report: `analysis/refine_first_merge/header_pass_report.py`.
- `rf_control` and `rf_control_pinned` were deleted on 2026-12-28, so the `r2d_demonstration/` comparisons with them are frozen records (see "Frozen records" in `VALIDATION_FOR_PAPER_AND_SLIDES.md`; file hashes in `gate_R2D/hash_manifests/`).
