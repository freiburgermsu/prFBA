# PrGR: the species-count domain filter on the genus-held-out 16S benchmark

2026-12-25, about 10:50 AM CST. Public copy, edited on 2026-12-26 and 12-27: the post-hoc deployment section is shortened to a summary without per-ASV data; the status-quo line names which build is uploaded; the cleaner-fix example names no deployment genome; the Files list points into this repository; and the compute line is corrected from the logs. The analysis and its numbers are otherwise unchanged. Session 295a1897, at Andrew's request (12-24, about 9:10 PM CST): "the filter should be scored on the benchmark, and if it outperforms, then it should be deployed as a standard part of the package."

## Verdict

**The filter does not outperform. Under the pre-declared rule the outcome is "harm", so the package default stays off** (`--domain-filter` remains opt-in). Depth 200, the sensitivity run, gives the same outcome. It is not an independent replication of R3: the selections, abstentions and rank-1 drops are identical at both depths, so the R3 counts are identical by construction.

- **R1 (gene-content gain) fails.** The population EC F1 does not change measurably in either arm:
  - pgfam arm −0.000025 (95% CI −0.000217 to +0.000176);
  - role arm −0.000106 (−0.000307 to +0.000077);
  - 63,871 cells.
- **R2 (no domain harmed beyond −0.005) holds.** Archaea lose a small amount: −0.00042 in both arms, with CIs wholly below 0 (lower bounds −0.00125) but well inside the −0.005 margin. Bacteria do not change.
- **R3 (fewer wrong-domain answers in each domain) fails in Archaea.**
  - Bacteria: wrong-domain answered cells fall from 235 to 3; rank-1 corrections 286 against 0 harms.
  - Archaea: wrong-domain answered cells rise from 216 to 219; corrections 12 against 11 harms. The rise in the cell count is what fails.
- **Where both conditions answer** (56,982 cells), the filter gains slightly: +0.00026 (+0.00010 to +0.00049) in the pgfam arm and +0.00017 (+0.000001 to +0.00037) in the role arm. The population loses that gain to 39 newly abstained cells, which score 0.
- **The controls are clean.** The unfiltered recompute equals the stored benchmark for every query and cell, and unchanged cells are identical in both conditions.

The rule was fixed before scoring: `PREDECLARE.md`, written 12-24 at about 10:15 PM CST, amendment 1 at about 10:25 PM, amendment 2 on 12-25 at about 9:20 AM. PREDECLARE's outcome line "R2 or R3 fails: the default is NOT changed, and the harm goes to Andrew" applies.

**The label is fragile; the decision is not.** All 8 newly wrong archaeal cells come from 2 genomes. Leaving either genome out makes R3 hold in Archaea, and the label becomes "no measurable gain in gene content". The default would stay off either way, because R1 fails.

## Why Archaea lose (post hoc)

This section and the next were analysed after the verdict was seen. They are not part of the pre-declared rule.

The 52 changed archaeal cells fall into three classes.

| class | cells | share of the archaeal ΔF1 (pgfam) | what happens |
|---|---|---|---|
| (i) right domain, then abstains | 5 | 85% | The filter correctly decides Archaea and drops the rank-1 hit. That hit is a bacterial genome carrying an archaeal-like 16S (3024410.26 Syntrophobacteria bacterium, 2080303.83 *Ca.* Dadabacteria bacterium). The best archaeal hit left is 0.80–0.84, below the 0.865 family floor, so the query abstains and scores 0. The wrong-domain bacterium had earned EC F1 of 0.06–0.37 per cell (pgfam arm). |
| (ii) wrong domain | 8 | 15% | Two archaeal-labelled genomes (2250530.17 Archaeoglobi, 2830916.16 *Ca.* Freyarchaeota) carry a bacterial-like 16S. The filter follows the 16S (97–99 bacterial species against 1–3 archaeal) and drops their archaeal rank-1 hit, itself another archaeal genome with a bacterial-like 16S. |
| (iii) neighbour weights only | 39 | about 0 | The answer does not change. |

- **The genus hold-out causes 4 of the 5 class-(i) cells.** Two *Ca.* Bathyarchaeia genomes form one hold-out group; with its partner present, each amplicon would hit it at 0.949–0.964, above the floor.
  - The fifth cell (Nanobdellota) is decided by the floor: its own group-mate reaches only 0.80.
  - A Woesearchaeota genome from another fold-1 test group scores 0.873 by edlib. Whether it would clear the floor is untested.
- **Class (ii) and the 211 archaeal cells wrong in both conditions are not caused by the hold-out.** They come from mismatches between a genome's domain label and its 16S.
  - 40 of the panel's 1,113 archaeal-labelled genomes carry a bacterial 16S. This count is from one skeptic's cleaned exhaustive search only.
  - 36 of the 37 genomes behind the 211 cells do.
  - For 31 of the 37 the gene content is archaeal, so the 16S is likely a contaminant.
  - For 6 (44 cells) the gene content is bacterial too, so their domain label is what is wrong.
- **So the benchmark's archaeal truth contains contaminated and mislabelled genomes.** The filter decides by the 16S, which is right for the organism the amplicon came from but wrong against such a label.

## Does this transfer to the deployments? (post hoc)

A post-hoc check ran on the two depth-100 deployments that use the filter. Its per-ASV results are not included here, because both projects are unpublished. It compared the final function-string builds with the same role-keyed selection without the filter, and judged domains against the projects' MiDAS labels. MiDAS is also a sequence-based classifier, so agreement with it is agreement, not truth.

- **Every harm route touched a negligible share of either community.** This covers classes (i) and (ii) above, and the ASVs that newly abstain where a Bacteria decision drops an archaeal hit.
- **In one deployment the larger change ran in the correction direction:** ASVs that MiDAS places in one domain no longer hold a genome of the other. In the other deployment the filter changed little, and where MiDAS gives a domain the change agrees with it.
- **Deployment references sit much closer to their ASVs than the genus-held-out benchmark allows.** The benchmark's per-query median best identity is 0.9315.
- **None of this can be scored.** There is no gene-content truth for the deployments.

## Consequences

- **The package default stays off**, as the pre-declared rule says. Nothing is committed to `fv-domain`.
- **Whether the deployments keep the filter is Andrew's call.** PREDECLARE sends the result to him.
  - Status quo: both depth-100 function-string builds use it (the codiffusion build is uploaded, the EmilyKin build is held), as approved on 12-24.
  - Recommendation: keep it. On the benchmark, gene content is unchanged and bacterial wrong-domain answers fall from 235 to 3. In the deployments the harm routes are negligible.
  - A rebuild for the taxid or near-empty-record fixes would be the cheap moment to switch it off, if he prefers.
- **The stored benchmark is affected too (not acted on).** The 211 archaeal cells wrong in both conditions sit in the benchmark itself, with the filter or without it. Label and 16S mismatches in the panel truth therefore touch the benchmark numbers in the paper.
- **A cleaner fix for the cause** would flag reference genomes whose 16S disagrees with their domain label or gene content (about 40 archaeal-labelled panel genomes, and bacterial genomes that carry an archaeal-like 16S). That is a separate proposal; nothing was built.

## Verification

An independent workflow re-derived the result.
- **Recompute:** one agent recomputed every headline number without the scorer's code, from the stage-2 counts, the truth list and `ec_score.Boot`: 0 mismatches in 244 comparisons at each depth.
- **Referee:** a second agent checked the verdict logic against PREDECLARE and could not refute it. Its notes:
  - the label is fragile (above);
  - the corrections limb of R3 passes in Archaea (12 > 11), and the failure is the cell count;
  - the rule string in the outputs names only amendment 1, although the controls gate implements amendment 2.
- **Cause analysis:** a third agent explained the archaeal loss, and two skeptics re-derived it. Every count reproduced, with these amendments:
  - the contaminant-versus-mislabel split (31 and 6);
  - an untested 0.873 Woesearchaeota reference for the Nanobdellota cell;
  - small rounding fixes.

## Files

All under `funcvote_rast/deploy_fv/validate/bench2/` in this repository (see `funcvote_rast/deploy_fv/README.md`):
- `PREDECLARE.md` / `.pdf`: the rule and amendments 1–2.
- `code/`: `stage1_select.py`, `stage2_ec.py`, `score_dfv.py`, and the smoke and gate tests.
- `run_full.sh`: the full run, unit `prgr-dfv-bench2`, 9:16–9:37 AM CST.
- `out/`: `verdict_d100.json`, `scores_d100.json`, `REPORT_d100.md` / `.pdf`, and the same for d200.
- `sel/`, `stage2/`: the metadata of each stage-1 and stage-2 run.
- `smoke/`: the smoke runs, including the subsets that PREDECLARE amendment 2 lists as seen before the full run, a later scoring of their union, and the negative tests of the fail-closed gates.
- `verify/`: the referee's evidence (`rule/`), and the scripts and panel-only outputs of the recompute, the cause analysis and the two skeptics. Some skeptic outputs came from inline runs and have no script.

Not committed: the stage-1 selection dumps, the stage-2 per-cell tables, `out/cells_joined_d*.parquet` and other parquet files, the verify caches, the smoke selections and code patches, the logs, every output of the post-hoc deployment checks, and the skeptics' written verdicts (`RESULTS_skeptic1.json`, `CHECKS_skeptic2.json`, `RESULTS_skeptic2.json`), which mix panel checks with deployment checks. The run on FM made the run outputs; rerunning needs the inputs that the README lists. The skeptics' verdicts were written by hand, but the panel evidence behind each amendment above is committed.

Compute: everything ran on FM's CPU under nice 10. Selection, the vote and set arithmetic have no GPU path, and the alignment was not rerun. Stage 1 peaked at about 0.9 GB per fold. Each stage-2 run peaked at 9.85 GB in its parent process; its 10 workers peaked at about 5.5 GB at most, shared memory included.
