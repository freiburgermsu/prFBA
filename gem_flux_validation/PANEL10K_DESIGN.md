# GEM flux agreement over the whole 10,000-genome panel, with genus and family masks

Written 2026-12-20, ~8:50 PM CST, before any model of this extension was built.
Not blind: the 200-organism main run (DESIGN.md) and its results are known.

## Why

Andrew, 2026-12-20 (~8:30 PM CST): "the ideal structure for this test is that the glucose flux agreement for the
panel of 10k is run and aggregated into an average with error bars, both with self-inclusion and self-exclusion,
and then for same family and other phylum, each panel organism's genus or class, respectively, is excluded and
probabilistic genomes are determined in those high-level masked scenarios", documented in the manuscript and on the
figure's slide. His answers to the design questions (~8:45 PM CST):
- masks: the organism's **genus**, then its **family** (not class: "do a family mask instead of a class mask");
- abstention under a mask: as shipped (the family mask keeps most queries answerable, so no forced answer);
- inputs with masked arms: full-length and V4 16S (a MAG is placed by ANI, which cannot place it once its genus is
  gone);
- error bars: mean ± SD over organisms.

The two baseline rows of the 200-organism figure (one random genome of another genus in the family; one of another
phylum on the same template) are replaced by the two masked arms: the best PrGR can do when no relative of the
organism's genus (family) is in the reference.

## Population

The 10,000-genome stratified panel (`region_validation_d100/data/selection_10k.json`), bacteria and archaea. The
truth for each organism is a model built from its own BV-BRC (PATRIC) function set, on the template of its true
lineage (`phenotype_arm.template_for`), exactly as in the main run. An organism is scoreable when its truth model
passes `score.model_gates`; only scoreable organisms get arm models. Each arm is summarized over the scoreable
organisms for which it answers and whose model grows on glucose with the truth's (the readout is defined only
then); each arm reports its own n and answer rate. The 200 main-run organisms are part of the panel.

## Arms (per organism)

| Arm | Input | Reference regime |
|---|---|---|
| `s16_{fl,v4}_incl` | full-length / V4 16S | as searched: the source genome is in the reference (self-inclusion, the ceiling) |
| `s16_{fl,v4}_excl` | same | self-exclusion: the source genome, its taxon and every hit at 16S identity ≥ 0.987 removed |
| `s16_{fl,v4}_gmask` | same | genus mask: self-exclusion + every hit whose genome is in the source's genus |
| `s16_{fl,v4}_fmask` | same | family mask: self-exclusion + every hit whose genome is in the source's family |
| `mag_c100_incl` | synthetic MAG, 100% complete, 0% contaminated | skani hits as returned (self-inclusion) |
| `mag_c100_excl` | same | the source, its taxon and every reference at ANI ≥ 95 removed |

- **16S selections** (`scripts/p10k_select.py`): the depth-100 hit records the shipped benchmark's selections were
  made from (`region_validation_d100`), selected by the shipped selector (`select_references`, exact-tie union) as
  `plan.recompute_16s` runs it. The masks are the same post-hoc transform of the same hits as the self-exclusion
  (`score_genecap.exclude_self_record`, then the genus or family filter), with no new search. Genus and family
  are compared by normalized name between the source's NCBI lineage and each hit's record lineage. A source whose
  genus (family) is a placeholder or missing has no mask of that rank (`mask_undefined`, reported).
  - Checks: the include and exclude reps must equal `prfba_selection.json`'s for every record.
  - **Depth.** A masked record keeps only the survivors of the 100 retained hits. A masked record left with no
    survivor while its unmasked record held the full 100 is `depth_exhausted` (a non-masked relative may sit among
    the 400 shortlisted candidates below rank 100, which were not rescored). These are counted. If they exceed 2% of
    a masked arm's records, they are re-scored from the saved 500-candidate shortlist (`edlib_top500_shortlist.npz`,
    `gpu_scores.npy`) before any model is built; otherwise they stay abstentions and the count is reported.
  - **Outcome (2026-12-20, before any arm model was built).** The trigger fired in every masked arm. Depth-exhausted
    records at depth 100, as a share of each marker's records:
    - excl: 338 of 7,298 FL (4.6%) and 1,049 of 9,608 V4 (10.9%);
    - gmask: 413 FL and 1,015 V4;
    - fmask: 552 FL and 1,113 V4.

    The saved shortlist was not reused. Instead the affected amplicons were searched again with the panel's own
    search (`align_hits.py`: edlib prefilter, GPU Smith-Waterman scores, Biopython traceback), keeping more
    candidates, in two steps (`scripts/p10k_deep.py`):
    - **Depth 500** (1,155 amplicons, 1,714 records). The first 100 hits equal the stored record's in every record.
      This rescued 3,037 arm-records. Still exhausted: 92 FL and 380 V4 (excl), 105 and 366 (gmask), 118 and 382
      (fmask).
    - **Depth 5000** (300 amplicons, 504 records). This rescued 1,348 of the 1,443 remaining. Still exhausted:
      1 FL excl, 1 FL fmask, and 32, 29 and 32 V4 (excl, gmask, fmask). These stay abstentions, all under 0.4%.
    - **The 5000-hit check.** 438 of 504 records begin with the stored 100 hits. The other 66 hold every stored
      hit with the same score and identity, and score at least as high rank for rank. In 51 of them the order at
      the rank-100 tie differs. In 15, the wider prefilter shortlisted higher-scoring hits that the shipped edlib
      top-500 prefilter had not, mostly at or near 100% V4 identity, which the self-exclusion removes.
    - **Side finding about the shipped benchmark.** Its self-exclusion abstentions include these depth-exhausted
      records: 338 of 469 FL and 1,049 of 1,126 V4 abstentions come from depth 100 alone, not from a missing
      relative.
  - **`mask_undefined`:** a source whose genus (family) name is a placeholder has no defined mask of that rank and
    is left out of that arm, not counted as an abstention:
    - gmask: 1,607 FL and 2,354 V4 records;
    - fmask: 1,251 FL and 1,914 V4 records.

    The masked arms' populations are therefore the organisms with a named genus (family); the common-population
    sensitivity compares all four regimes on the organisms scored in every one of them.
- **MAG selections:** `plan.recompute_mag`'s code on the stored `c100_x0` panel skani hits for every panel genome
  with a draft (9,997), with and without `score_mag.exclude_hits`. Check: equal to `mag_cells_all.csv`'s anchor
  and count.
- **Gene content: the consensus vote**, PrGR's default gene-content rule. Andrew chose it for this panel at about
  9:00 PM CST on 12-20 ("Consensus vote (Recommended)"). At 9:34 PM CST he made it the default everywhere:
  "use the consensus as the default for probabilistic genome reconstruction, given its matched performance compared
  with PICRUSt". "Matched" means within the pre-set equivalence margin of PICRUSt2 on the cells both answer, and
  slightly below it there. PICRUSt2 still leads population F1 by 0.070, most of that from PrGR's abstentions.
  - **Code.** `scripts/p10k_vote.py` uses the shipped `consensus_vote.py` (the port, merged as 89face7).
  - **Neighbors.** They come from each arm's selection audit, the first 100 decisions. One neighbor is kept per
    species, up to 100, weighted exp(−Δidentity/0.02).
  - **Vote.** Only neighbors with a PGFam set count. A family enters at weighted share q ≥ 0.5.
  - **Function strings.** Each family's function strings come from the first carrier, in weight order, whose
    BV-BRC PATRIC genome has a feature in it. F2 adds the reps' functions that occur only on features with no PGFam.
  - **16S arms.** Stage 0 uses the 16S constants (`consensus_vote.vote_neighbours`).
  - **MAG arms.** Stage 0 uses the caller's ANI knobs (AF_query ≥ 0.15, ANI ≥ 83%), as the pre-declared MAG-arm
    vote test ran it (`VOTE_MAG_ARMS_PREDECLARE.md`). That test found no reason to keep MAGs on the union
    (`VOTE_MAG_ARMS_RESULT.md`).
  - **Fallback.** An arm whose vote has no usable neighbor, or yields no function, falls back to the union of its
    reps, as the builder does. These arms are counted.
  - **Pricing.** E3 pricing does not enter: a model depends on the template and the function set only.
  - **Checks.** Every recomputed selection must equal the stored one. Neighbor PGFam sets absent from the shared
    cache are fetched from BV-BRC into `data/panel10k/vote/pgfam_fetched.json` (never into the shared cache).
  - **Reported per arm:** how often the vote set equals the union set, and the fallback count.

## Models and readouts

- `run_models.build_model` unchanged (draft → ATP correction → gapfill on glucose → gates and readouts), pins as
  the main run: ModelSEEDpy c2e31a0, templates 21a8084, ModelSEEDDatabase e8446e3e, Gurobi on CPU, one thread per
  worker.
- **One model per distinct (template, function set)**, shared by every organism and arm that has it (the model is
  a function of the function set and template). pFBA runs on every medium where that model grows; FVA on glucose.
  prFBA objective readouts are not computed (weights only enter those).
- **Primary readout:** internal glucose pFBA flux agreement with the truth model (`flux_glc_internal`, Ruzicka),
  scored by `score.score_cell` unchanged. Exchange flux and Biolog Jaccard are reported alongside.
- **pFBA protocol (smoke tests, ~9:00 to ~9:20 PM CST, before the build).** Two main-run truth models rebuilt by
  `scripts/p10k_build.py` were structurally identical to the main run's records (`identity_control.compare`) with
  Biolog Jaccard 1.00, but solving glucose pFBA straight after the build gave `flux_glc_internal` 0.92 and 0.96
  against the same model's main-run record. pFBA has alternate optima, and Gurobi returns a vertex that depends on
  the previous solves (warm start; `pfba_fluxes` also adds exchange reactions for each medium it visits). Tests:
  - solving the rebuilt model's media in the main run's order (every growing medium, sorted, glucose last)
    reproduced the stored glucose and complete fluxes exactly (Ruzicka 1.0): the solve order is the cause;
  - **adopted protocol:** reset the Gurobi model (`solver.problem.reset()`) before each pFBA, glucose then the
    complete medium. The glucose fluxes were identical before and after 30 unrelated solves, on a fresh rebuild,
    and across two processes (376 of 376 fluxes equal), and 0.997 against the main-run record.
  So within this run identical models give identical fluxes and every model is solved the same way.
- **Identity control (revised for the above):** for the 200 main-run organisms, the models of the arms both runs
  define (truth, 16S include and exclude, MAG exclude) must be structurally identical to the main run's
  (`identity_control.compare`) with equal Biolog Jaccard. Their glucose fluxes are compared, not required equal:
  the distribution of `flux_glc_internal` between a main-run model and the same model here is reported as the
  solver's alternate-optimum floor, and read beside every arm's mean.

## Summary and figure

- Per arm: organisms with a record, answered, scored; mean ± SD (and median, IQR) of `flux_glc_internal`; the same
  for bacteria and archaea separately.
- The masked arms' answer rates are a result in themselves (as-shipped abstention when the genus or family is
  gone).
- Figure (overview slide 9 and the manuscript's GEM figure): one group per input (full-length 16S, V4 16S, MAG
  complete); bars for source kept (dashed outline), source removed, genus masked, family masked; mean ± SD error
  bars; n per bar in the notes and caption.

## Compute

About 10,000 truth models plus roughly 40,000–50,000 arm models before de-duplication, at ~2 CPU-minutes and ~2.5
GB each (main run: ATP correction ~31 s, gapfill ~80 s). Built on FM (idle at the time of writing) by a resumable
systemd user unit, sharded so TF or poplar can take shards when free. No GPU path exists for the LP/MILP steps; the
selection stage only filters stored hits.

**FM helps TF (2026-12-21, from 12:32 PM CST; Andrew asked to move TF work to FM).** At 12:18 PM FM's shard 0
had ~1 h left, while TF's shards 1 and 2 were half done with ~9 h left (TF builds each shard in ascending unit
order). `scripts/p10k_assist.py` builds the same units on FM from the other end, using `p10k_build.build_unit`
unchanged, so the two hosts meet in the middle. TF reproduces FM's models bit-exactly, so it doesn't matter which
host builds a unit.
- Units: `gemflux-p10k-assist-a` (10 workers from 12:32 PM) and `gemflux-p10k-assist-b` (28 workers, starts
  when the shard-0 unit ends). Claim files in `data/panel10k/assist_claims/` stop the two from building the same
  unit. A worker waits while MemAvailable < 30 GB. There is no cgroup memory cap (Andrew, 12-21).
- `gemflux-p10k-assist-watch` copies TF's record files to FM every 3 min. Once every unit of a TF shard has a
  record on FM, it stops that shard's TF unit, and when both shards are covered it stops the helpers. The chain
  then copies TF's models and scores as before. `p10k_score.py` stops if any unit still lacks a record.
- Logs: `assist_a.log`, `assist_b.log`, `assist_watch.log`. If a helper is restarted, first delete the claim
  files that have no record.

## Results of the first run (scored 2026-12-21, 6:07 PM CST): provisional

> **Provisional.** The ModelSEEDpy version this run was pinned to (c2e31a0) has a gapfilling bug, so the 1,840
> excluded organisms (18.4%) are a software fault, and the models that passed are affected too. See "Rebuild"
> below and `reports/ATP from nothing in panel models.pdf`.

**Run.**
- Truth phase finished at 3:40 AM. The arms phase ran 3:42 AM to 6:03 PM.
- The watcher found every TF unit covered at 6:03 PM and stopped TF. The chain synced and scored at 6:07 PM.
- Builds: 46,841 model records in all, 9,996 truth and 36,845 arms, the arms built only for organisms with a
  usable truth model. 0 build errors.
  - FM shard 0: 12,287 units, done 1:37 PM.
  - TF shards 1 and 2: about 19,200 units.
  - FM helpers: 5,358 of TF's units.
- The scorer's missing-record gate passed: 0 units without a record. Everything ran on CPU, since there is no
  GPU path for the LP and MILP steps.

**Identity control.**
- All 200 organisms of the main run, rebuilt here, gave structurally identical truth models, Biolog Jaccard 1.00,
  and glucose internal flux Ruzicka exactly 1.0 against the main-run records (200 of 200).
- So the solver's alternate-optimum floor for identical models is 1.0 under the reset protocol, and this run is
  directly comparable with the main run.

**Truth models.**
- 8,160 of the 10,000 organisms have a truth model that passes the gates. (The 10,000 organisms share 9,996
  distinct truth models.)
- 1,840 organisms (18.4%) fail `sanity_gate`: they make ATP or biomass from water and protons after the glucose gapfill.
  The main run had 31 of 200 (15.5%), and every gated main-run model's loop ran through reactions the glucose
  gapfill added.
- These organisms are not scoreable, so every arm below is scored over at most 8,160 organisms.

**Per arm (internal glucose flux, signed Ruzicka; answers as a share of the 8,160).**

| Input | Regime | Answers | Scored | Gated | Mean ± SD | Median [IQR] | Exchange mean | Biolog Jaccard mean (n) |
|---|---|---:|---:|---:|---|---|---:|---|
| Full-length 16S | source kept | 6,041 (74.0%) | 5,937 | 104 | 0.839 ± 0.197 | 0.925 [0.733, 1.000] | 0.941 | 0.810 (5,447) |
| Full-length 16S | source removed | 5,955 (73.0%) | 5,518 | 437 | 0.649 ± 0.216 | 0.657 [0.495, 0.830] | 0.836 | 0.464 (5,110) |
| Full-length 16S | genus masked | 4,787 (58.7%) | 4,444 | 343 | 0.602 ± 0.216 | 0.606 [0.443, 0.777] | 0.813 | 0.367 (4,191) |
| Full-length 16S | family masked | 5,051 (61.9%) | 4,682 | 369 | 0.555 ± 0.217 | 0.550 [0.392, 0.724] | 0.780 | 0.297 (4,371) |
| V4 16S | source kept | 7,875 (96.5%) | 7,623 | 252 | 0.747 ± 0.223 | 0.789 [0.598, 0.946] | 0.884 | 0.650 (6,800) |
| V4 16S | source removed | 7,789 (95.5%) | 7,130 | 659 | 0.599 ± 0.215 | 0.606 [0.438, 0.768] | 0.790 | 0.375 (6,392) |
| V4 16S | genus masked | 6,079 (74.5%) | 5,656 | 423 | 0.563 ± 0.214 | 0.561 [0.403, 0.737] | 0.774 | 0.305 (5,187) |
| V4 16S | family masked | 6,432 (78.8%) | 5,960 | 472 | 0.519 ± 0.212 | 0.515 [0.351, 0.672] | 0.741 | 0.244 (5,442) |
| MAG, complete | source kept | 8,158 (100%) | 8,151 | 7 | 0.993 ± 0.047 | 1.000 [1.000, 1.000] | 0.998 | 0.996 (7,237) |
| MAG, complete | source removed | 2,633 (32.3%) | 2,526 | 107 | 0.739 ± 0.214 | 0.780 [0.595, 0.927] | 0.868 | 0.653 (2,312) |

- The 95% bootstrap CIs of the means are all within ±0.009 (`summary.json`, `mean_ci`).
- **Gradient.** Within each 16S input, agreement falls with each step away from the source: kept > removed >
  genus masked > family masked, on internal flux, exchange flux and Biolog growth calls alike. The same order
  holds on each input's common population, the organisms every regime of that input scores:
  - full-length 16S, n = 4,087: 0.820, 0.668, 0.607, 0.563;
  - V4, n = 5,129: 0.734, 0.616, 0.569, 0.526;
  - the MAG, n = 2,525: 0.988 kept against 0.739 removed.
- **Inputs.** Full-length 16S is ahead of V4 in every regime, by 0.04–0.09. With the source removed the complete
  MAG is ahead of both (0.739 against 0.649 and 0.599), but on a different and smaller set of organisms, the 32%
  it answers.
- **The MAG kept arm is the ceiling by construction.** With its source present, the complete MAG gives the
  truth's own model for 7,763 of 8,151 organisms.
- **Domains.** Archaea score like bacteria under V4 (source removed 0.582 against 0.602, n = 893).
  - The full-length 16S archaea are too few to read (5–19 per regime).
  - The MAG removed arm is lower for archaea: 0.652 (n = 484) against 0.759.

**Answer rates.**
- Full-length 16S misses 2,119 organisms that have no full-length 16S record. V4 misses 285.
- The genus and family masks also drop organisms whose genus or family is unnamed (mask undefined):
  - full-length 16S: genus 1,216, family 935;
  - V4: genus 1,754, family 1,397.
  So the family-masked arms answer more organisms than the genus-masked ones.
- Abstentions after the mask: full-length 16S 38–86 per regime. V4 13–55, plus 29–31 per regime whose record
  stays empty at 5,000 hits (depth exhausted).
- The MAG removed arm abstains for 5,525 of 8,160. Removing the source's species at 95% ANI leaves no reference
  above the ANI floor for most panel genomes.

**Gene content.**
- 57,599 of the 57,627 scored arm cells use the consensus vote, and 28 its union fallback (24 of them in MAG kept).
- The vote's family set equals the union's in 268–1,566 cells per 16S arm (most often in full-length 16S kept,
  1,566 of 5,937), and in 1,825 (removed) and 7,744 (kept) MAG cells.

**Caveat on the spread.**
- The SD bars include some arbitrary choice among equally optimal pFBA solutions. Re-solving 40 saved truth models
  from their stored files gave mean Ruzicka 0.941 against their own stored fluxes; 8 of 40 were below 0.9.
- The cause is that the reloaded model lists its reactions in a different order.
- Every arm is solved the same way, so the comparisons between regimes and inputs are fair. The absolute values,
  though, are slightly conservative.
- Cobra's `loopless_solution` changed none of those 40 pFBA vectors, so infeasible internal loops are not part
  of this spread.

**Where the results go.** Overview slide 9 and `presentations/prFBA_gem_flux_self_inclusion.png` (chart of the
means ± SD), and the manuscript's GEM-flux section.

## Not changed

The main run (`data/main/`), Amendment 4 (`data/lowc/`) and the MAG self-inclusion addition (`data/mag_incl/`) are
not modified. Output: `data/panel10k/`.

## Rebuild with the repaired gapfiller (written 2026-12-22, before any rebuilt model was scored)

Andrew, 2026-12-22 ~12:57 PM CST: "yes, rerun the panel with the fixes. queue everything on FM for now because TF
will be migrated in 2 hours and shouldn't have open jobs on it until it is brought back online". And ~1:00 PM: "for
the L2 score, yes add it".

**Why.** The gapfiller screens candidate reactions for free ATP. In the pinned version that screen blocked only the
ATP test reaction itself, in all 84 models that were re-run with it recorded, 24 of which pass the gate. Energy loops
could therefore enter any model.

**What changes: ModelSEEDpy only.** `~/Documents/ModelSEEDpy-p10kfix`, commit 601c1ce = the pin c2e31a0 plus
1. the screen is never offered the test objective, biomass or a drain (fork 311f720);
2. `run_test_conditions` checks the solve after it blocks a direction (before, a failed solve was read as a solution);
3. a tolerance of 1e-6 on the ATP limits (before, an exact tie blocked thousands of harmless directions).

Fixes 2 and 3 have unit tests (`tests/core/test_gapfill_condition_tests.py`, 8 tests, all failing on the old code) and
are proposed upstream as cshenry/ModelSEEDpy#116.

**What stays the same.** Selections, vote function sets, templates (21a8084), database, medium, gates, pFBA protocol
and scoring. The first run's models stay in `data/panel10k/models`; the rebuild goes to `data/panel10k_fix/models`.

**Scope.** All 53,237 units of `units_vote.json`: 9,996 truth models and 43,241 arm models, including the arms of the
organisms the first run excluded.

**Order.** Organisms in a seeded random order (20261222), each with its truth model first. Whatever is finished at a
given moment is then a random sample of the panel, so interim means are unbiased. Interim numbers are reported as
interim, with their n; the final numbers are those of the complete run.

**Validation before launch.** 36 units of the ATP session's three-fix trial (`atp_loops/data/arms/A8_trial`, built on FM
with the same fixes as runtime patches) are built again with this clone and must be identical: reactions, gapfill,
growth, Biolog, ATP and pFBA fluxes. They include 12 in which fix 2 acted.

A speed-up of the screen (skipping solves whose answer is known) was tried and **not** used: it changed the gapfill of
2 of 19 models, to an equally good alternative, and saved 11% of the time.

**Readouts.**
- Primary, unchanged: internal glucose pFBA flux agreement (Ruzicka).
- **New, reported beside it: the same agreement on the minimum-L2 flux vector** (`scripts/p10k_l2.py`): among the
  vectors with maximal growth and minimal total flux, the one with the smallest sum of squares. It is unique, so it
  carries no solver noise. On 60 trial models with their reactions shuffled twice, a model agrees with itself at
  0.99997 on average (lowest 0.9993), against 0.90 (lowest 0.59) for pFBA. It is a numerical convention and not a
  model of how cells route flux; the literature does not support it as a biological principle
  (`reports/L2 tie-break and flux concentration.pdf`).
- Also reported: the share of organisms still excluded by the gate, and for each arm how many models were kept above an
  ATP limit (`resolve_log`).

**What would change a conclusion.** The slide 9 statements are that agreement falls from source kept, to source
removed, to genus masked, to family masked, for both 16S inputs, and that full-length 16S leads V4 in every regime.
Each is checked on the organisms that every regime of an input scores, with a paired bootstrap 95% interval of each
step. A step whose interval includes 0 is reported as not resolved.

**Also to rebuild, after the panel:** the 200-organism comparison of sec:gemflux (`data/main`), which used the same pin.

**Compute.** CPU only (these LP/MILP solves have no working GPU path), one thread and about 1.3 GB per worker,
`scripts/p10k_rebuild.py run`. The validation on FM was 36 of 36 identical (1:49 PM CST). The run started there and was
stopped at 1:55 PM with no record written, because Andrew gave FM to the function-string work and moved this to poplar
(12-22, ~1:50 PM). Poplar has the same versions of Python, Gurobi and numpy; it built the same 36 units identically to
FM, 36 of 36, at a median of 271 s each. The run started there at 2:14 PM CST: tmux `gemflux_p10kfix`, in
a scratch folder there, 80 workers at nice 19. `data/panel10k_fix/workers_max` and `thread_cap` are read
while it runs; a new worker starts only while all our running threads on poplar are under `thread_cap` (150; our
allowance there is 160). Poplar has no genome cache, so each truth
genome's function set was written to a file first (`units_rebuild.json`, `truth_sets/`), in the order the genome gives it.

**Trial of splitting multi-function annotations (2026-12-22, 4:17 PM CST).** ModelSEEDpy's
model builder looks up a gene's whole annotation, so a protein annotated "A / B", "A @ B" or "A; B" usually matches
neither function. The three-fix trial's 685 models (150 organisms) were built again with each part added beside the
whole string (`P10K_SPLIT=1`), truth and arms alike, and compared pairwise with the unsplit models
(`scripts/p10k_trial_compare.py`, `data/panel10k_fix/split_trial_compare.json`).

| | Whole strings | With parts added |
|---|---|---|
| Reactions with a gene, median | 708 | 801 |
| Reactions added by gapfilling, median | 133 | 100 |
| Growth on glucose, median | 0.336 | 0.379 |
| Biolog media with growth, mean | 14.4 | 17.5 |
| Pass every gate | 685 of 685 | 685 of 685 |
| Kept above an ATP limit | 24 | 33 |

| Flux agreement with the truth model (pFBA, n = 150) | Whole | With parts | Difference (95% CI) |
|---|---|---|---|
| Full-length 16S, source kept | 0.833 | 0.845 | +0.012 (-0.014 to +0.040) |
| Full-length 16S, source removed | 0.635 | 0.656 | +0.021 (-0.012 to +0.053) |
| V4 16S, source removed | 0.568 | 0.583 | +0.015 (-0.016 to +0.045) |
| Full-length 16S, family masked | 0.489 | 0.490 | +0.002 (-0.025 to +0.028) |

No arm's change is resolved at this sample size, and the three steps between arms stay clear of 0. Minimum L2 gives the
same picture (+0.013 to +0.024). The single models do change: the same model with and without the parts agrees with
itself at a median of 0.67.

**Changes to the plan (Andrew, 2026-12-22, 7:17 PM CST: "yes to both the panel-10k rebuild").**
1. **Multi-function annotations are split.** Each part of an "A / B", "A @ B" or "A; B" annotation is added beside the
   whole string, for truth and arm models alike (`P10K_SPLIT=1`). The unsplit run was stopped at 7:20 PM with 2,852
   models, which are kept in `models/` and not used.
2. **Truth models first.** The 9,996 truth models do not depend on how the vote is keyed. The 43,241 arm models wait
   until Andrew has chosen between PGFams and function strings for the vote, because that changes every arm's gene set.
   (Chosen on 12-23: function strings, below.)

**Where it runs.** Poplar builds 7 tenths of the units (7,025 truth models, from 7:20 PM CST, up to 80 workers) and TF 3
tenths (2,971, 32 workers), divided by a hash of the unit id (`--shard`). Output: `data/panel10k_fix/models_split` on each
host. TF starts only if 32 split models equal poplar's (`scripts/p10k_tf_rebuild.sh`). Nothing runs on FM (Andrew, 7:20 PM:
"since FM is basically full, maybe put these rebuilds all on TF").

**Truth models: done (2026-12-23, 4:50 AM CST).** All 9,996 were built with split annotations on poplar (from the start of
the list), TF and FM. Poplar was clear of the rebuild at 5:45 AM, as Andrew asked, and gets no more of it.

| | First run | Rebuild |
|---|---|---|
| Organisms with a usable truth model | 8,160 of 10,000 | 9,999 of 10,000 |
| Truth models that make ATP from nothing | 1,840 | 0 |
| Reactions with a gene, median | 650 | 745 |
| Reactions added by gapfilling, median | 132 | 111 |
| Growth on glucose, median | 0.528 | 0.310 |

- The share of leaky models fell from 18.4% to none in Gram-negatives, Gram-positives and archaea alike.
- Two things changed at once, the gapfiller and the splitting of annotations, so the table does not say which one caused a
  difference. In the trial above, splitting alone raised gene-backed reactions and growth.
- Growth fell most where the first run made free ATP. Medians over the same models, first run to rebuild: 0.765 to 0.182 in
  the 1,840 that leaked, 0.469 to 0.382 in the 8,155 that did not. Gene-backed reactions rose in both groups (563 to 642 and
  678 to 772).
- The medians in the table are over the 9,995 models built in both runs, leaky ones included.
- 377 models were kept although they exceed an ATP limit on some medium (fix 2); none of them makes ATP from nothing.
- One model fails every time (`grampos_246030a4401ebc7f`): its gapfill needs an exchange, EX_cpd00300_e0, that the
  integrated model lacks, and `gf_core.gapfill` refuses it. Its one organism is left out.

**Arm models: function-string vote (Andrew, 2026-12-23, 9:38 AM CST: "yes, proceed with the rebuild with the function
strings").** Session "Function-string vote and model building" ran the vote on FM at Andrew's request (10:34 AM) and started
the models at 11:32 AM CST.

- **The vote** (`scripts/p10k_vote_strings.py`, code pinned to `fv-strings` 39f27fb, output `data/panel10k_fix/vote_strings`).
  Neighbors, weights and the 0.5 cut are those of the first run's PGFam vote. What is counted is a genome's function strings,
  whole and in parts, matched on `normalize_role`, the key the model builder uses. All 73,142 arms were voted, none fell back
  to the union. A plain recount of 300 random arms gives the same functions in all 300.
- **Spelling.** An entry is written in a spelling whose parts were voted in too; otherwise the builder would add functions that
  were not voted ("A/B" and "A / B" share a key, and only the second is split). 30 entries, in 30 arms, had no such spelling
  and are left out.
- **Models to build:** 42,762 (43,241 with the PGFam vote). 15,789 arm cells reuse a truth model because their functions equal
  that genome's own, nearly all in another spelling (15,454). "Equal" is judged on the keys, after the parts are added. Test on
  TF: 64 truth models built again from an arm's spelling were identical to the stored ones, 64 of 64.
- **Left out:** the 10 arms of the organism whose truth model fails (`grampos_246030a4401ebc7f`).
- **First start, stopped:** the arm models began on TF and FM on 12-23 at 11:32 AM CST with the templates used until then
  (21a8084) and were stopped at 12:37 PM, 507 models in, because Andrew chose the corrected templates (next section). Those
  models, and the 9,995 truth models above, stay in `data/panel10k_fix/models_split` and are not scored.

**Corrected templates (Andrew, 2026-12-23).** ~12:36 PM CST: "yes, i think the edited templates should be used if they are
improved and correct known issues that would be propagated to the current models". ~11:50 PM: "with respect to the nine
reactions, you can make them one-way if that is supported by literature and/or the pilot results", and poplar could be used again (at most
160 running threads).

- **Set `curated`** (`scripts/p10k_templates.py`, written to `~/Documents/ModelSEEDTemplates-panel-curated`; `edits.json` there
  names the source of every edit): ModelSEEDTemplates main 2294299 + every open pull request (#9, #11 to #22) + nine close
  relatives of #22's reactions tested in `atp_loops`, with these changes:
  - `rxn13150` removed: #14 flips it, and 9 of 260 trial models then use it to make ATP from O2.
  - `rxn54366` (#20) left out: its role carries RefSeq's name, found in 0 of 9,996 truth genomes. BV-BRC's name ("K(+)-stimulated
    pyrophosphate-energized sodium pump") is in 1,272 of them, so these genomes lack a reaction they have a gene for. A limit.
  - `sul00002` keeps its present direction ('<') with #14's corrected equation: opened, it raises the ATP yield of sulfate
    respiration several-fold in the core template. In 40 rebuilt carriers the difference is small (7 change by more than 1%).
  - **Nine more reactions limited to forward:** `rxn00606`, `rxn48586`, `rxn48583`, `rxn09487`, `rxn00145`, `rxn06798`, `rxn02798`,
    `rxn02444`, `rxn00925`. Evidence: `data/tpl_review/nine_evidence.json`, `review_results.json`, and the paper's table on
    reaction directions.
- **Why.** 9,740 of the 9,995 truth models built with 21a8084 run at least one reaction in a direction `curated` forbids, on
  glucose (median 0.1% of a model's internal flux, at most 21%).
- **Trials.** 260 truth models (200 random, 60 more archaea) with the pull requests and relatives: all grow, no free ATP, but 118
  still run one of six reactions backwards. With the limits none can. 169 further models (40 carriers of `sul00002`, 6 with a possible
  ATP loop, 123 random) also all grow without free ATP. 301 of the 429 have the first six limits, 128 all nine.
- **Cost.** Of 97 models that grew on thiosulfate as the only sulfur source, 17 no longer do (12 carry a gene for `rxn05733`,
  which assimilates it); growth on tetrathionate goes from 22 models to 0.
- **Limits.** 837 reactions stay reversible although the pinned database (e8446e3e) makes them one-way; database directions are not
  reliable enough to apply unseen (for `rxn13150` the database's direction is the one that makes ATP from O2). `rxn01780` and `rxn09188` still run backwards in some models; their energies allow it. 13 pairs of
  reactions are now exact duplicates, so scores are also computed with each pair's fluxes summed.
- **Machines agree:** FM = TF 11 of 11 and poplar = TF 16 of 16 models with `curated`, fluxes included.
- **Run.** Started 12-23, 11:53 PM CST, on TF (32 workers) and FM (up to 36, into free threads); poplar since 12-24, 12:03 AM (up
  to 155 workers, at most 160 of our running threads). Truth models first, then the arm list is written again against the new
  truth models, then the arms. `scripts/p10k_watch.py curated`; log `data/panel10k_fix/watch_tpl-curated.log`; output
  `data/panel10k_fix/models_split_tpl-curated`. TF goes to 28 workers on 12-29 at 5:45 PM CST by a timer.
- **Truth models done (12-24, 4:54 AM CST):** 9,995 of 9,996 pass every gate, so 9,999 organisms can be scored. The one that fails
  is `grampos_9435d85d15e604f1`: its gapfill is infeasible, on two builds alike. The unit that failed before now builds. 42,761 arm
  models started at 4:57 AM; 15,791 arm cells reuse a truth model.

## Results of the rebuild (scored 2026-12-25)

The arm models were finished at 3:34 AM CST. Of 9,999 organisms with a usable truth model, every arm model could be built except 13 cells
(10 models: 8 infeasible gapfills and 2 whose gapfill needs an exchange, EX_cpd11573_e0, that the integrated model lacks; both failures
repeat on every rebuild). The 8 organisms of these cells, and the one whose truth model fails, are all Lachnospiraceae. Not yet in the paper or on slide 10.

**A fault in the genus and family masks, found by the check of the first scores and repaired (2026-12-25).** The hit records take their
lineages from an NCBI taxdump without `merged.dmp`, so a genome whose taxon number NCBI has merged into another has no lineage: 1,800 of
the 76,622 genomes that vote. Such a genome passed every mask. Shares of arms that kept a voter of the masked taxon: 19.0% (full-length,
genus), 33.7% (full-length, family), 15.9% (V4, genus), 33.0% (V4, family). The first run has the same fault.

- **Repair:** `p10k_select.rank_name` looks up the present number (`merged.dmp` of the same dump). Selections, deep searches, plan and
  neighbors again (`p10k_remask.sh`, `data/panel10k_mm`), vote (`p10k_remask_vote.py`, `vote_strings_mm`), 4,574 models.
- **Checks:** no masked arm keeps a genome that this taxonomy places in the masked taxon; source kept and MAG arms are identical to before.
  A record that a mask empties is searched deeper for source removed, genus and family alike (the rule of `p10k_deep.py`), which changed the
  vote of 215 source-removed arms and their means by less than 0.001.
- **Effect:** family masked 0.526 to 0.495 (full-length) and 0.497 to 0.479 (V4); genus masked 0.579 to 0.566 and 0.544 to 0.537.
- **Limit that stays:** genomes without a name at the masked rank pass the masks. 31% of voters have no genus and 23% no family at NCBI; they hold
  30 to 35% of the vote's weight in the masked arms, so these means are probably too high.

| Input | Regime | n | Flux (pFBA), mean ± SD | Exchange | Biolog | Flux (minimum L2) |
|---|---|---|---|---|---|---|
| Full-length 16S | source kept | 7,297 | 0.838 ± 0.218 | 0.926 | 0.795 | 0.866 |
| Full-length 16S | source removed | 7,162 | 0.625 ± 0.253 | 0.779 | 0.478 | 0.650 |
| Full-length 16S | genus masked | 5,624 | 0.566 ± 0.245 | 0.739 | 0.366 | 0.587 |
| Full-length 16S | family masked | 5,945 | 0.495 ± 0.234 | 0.687 | 0.276 | 0.510 |
| V4 16S | source kept | 9,606 | 0.740 ± 0.253 | 0.856 | 0.646 | 0.765 |
| V4 16S | source removed | 9,495 | 0.571 ± 0.249 | 0.730 | 0.407 | 0.589 |
| V4 16S | genus masked | 7,204 | 0.537 ± 0.238 | 0.710 | 0.324 | 0.555 |
| V4 16S | family masked | 7,631 | 0.479 ± 0.224 | 0.665 | 0.247 | 0.492 |
| MAG, complete | source kept | 9,996 | 0.993 ± 0.054 | 0.997 | 0.995 | 0.994 |
| MAG, complete | source removed | 3,140 | 0.730 ± 0.239 | 0.853 | 0.667 | 0.766 |

**Steps, on the organisms that all regimes of an input score** (mean difference, 95% interval over organisms; all also clear of 0 when whole
families are resampled, a check that is in no released file, and with minimum L2):

| Step | Full-length 16S (n = 5,394) | V4 (n = 6,930) | MAG (n = 3,140) |
|---|---|---|---|
| Source kept to removed | +0.170 (0.164 to 0.177) | +0.135 (0.130 to 0.141) | +0.260 (0.252 to 0.269) |
| Removed to genus masked | +0.089 (0.083 to 0.095) | +0.061 (0.057 to 0.066) | |
| Genus to family masked | +0.068 (0.063 to 0.073) | +0.058 (0.054 to 0.062) | |

- **Full-length 16S minus V4**, on the organisms both score: +0.096, +0.046, +0.028, +0.015 (kept, removed, genus, family). More organisms
  have a V4 record (9,608 against 7,298), and only 35 with a full-length record are archaea.
- **Averages, not rules:** agreement never rises over the four regimes in 43% (full-length) and 37% (V4) of organisms.
- **Source kept is a ceiling:** the arm's model is the truth model itself in 2,070, 1,155 and 9,506 cells (full-length, V4, MAG).
- **Baseline, added after the scores had been read** (`p10k_baselines.py`): the truth model of a random other panel genome on the same template
  agrees at 0.62 (same genus), 0.53 (same family, another genus), 0.39 (same phylum, another family) and 0.30 (another phylum). With the
  source removed, on shared organisms: MAG 0.74 against 0.65, full-length 0.67 against 0.63, V4 0.60 against 0.62 for the same genus.
- **Against the first run**, same organisms: the six arms without a mask change by at most 0.006, a balance of opposite changes (Gram-negative
  down, Gram-positive up). It is no evidence that the first run was unbiased.
- **Duplicate reactions:** summing the flux of the 13 pairs with one equation changes no mean by more than 0.0001.
- **Near-empty genomes:** BV-BRC gives 143 of the 10,000 genomes fewer than 200 functions, and one (1503470.4) none, so their truth models are
  mostly gapfilled. Leaving the 143 out changes no mean by more than 0.002.
- **Verified** twice with independent code (2026-12-25): all 73,100 scored cells, means, steps, baselines and masks.

In the repository: `data/panel10k_release` (inputs, templates and scores, with a guide to regenerating the models; the final masks in its folder `gtdb`). On FM:
`data/panel10k_fix/scores_mm` (summary, cells, steps, baselines, context, unnamed, l2); `data/panel10k_fix/scores` holds the scores before the mask
repair and is not to be used. Everything is recomputed by `scripts/p10k_finish.sh`.

**Masks by GTDB names as well:** see the last section.

## 200-organism comparison, built again (written 2026-12-26, before any of its rebuilt models was scored)

Planned since 12-22. `scripts/main200_rebuild.py`: the plan, selections, weights, media and readouts of `data/main` are unchanged; only the
model building changes to the panel's (ModelSEEDpy 601c1ce, split strings, templates `curated`). Output: `data/main_curated`. On FM (CPU; the
solves have no GPU path).

- **Check:** the 200 truth models must equal the panel's truth models in reactions, gapfill, growth, Biolog, ATP and glucose fluxes.
- **Scoring:** `score.py` and `tables.py` unchanged, with the readouts and decision rules of DESIGN.md. Both runs are reported, the first as
  provisional. The gene content stays the union of the selected genomes, as published. The vote models of these 200 organisms are in
  `region_validation`/funcvote runs and are not part of this.
- **What would change a conclusion:** that only full-length 16S and the complete MAG beat both baselines on every primary readout.
- **Not repaired here:** the selections were made with hit records that lack a lineage for merged taxon ids (session prFBA's result of
  12-25). They are kept so that only the model building differs from the published run.

### Result (built 2026-12-26, 6:45 to 9:46 AM CST; scored 9:46 AM)

- **Check passed:** all 200 truth models equal the panel's, glucose fluxes included.
- **All 200 organisms can be scored** (169 in the published run), and no model of any arm is gated (88 arm models of those 169 before).
- **The published conclusion holds:** of full-length 16S, V4 and the complete MAG, only full-length 16S and the MAG beat both baselines on every
  primary readout. 44 of the 45 declared tests reach the same call. 43 find the arm ahead; the other two are V4 against the same-family
  baseline, on internal fluxes (the one call that changed) and on exchange fluxes (q = 0.072, not resolved in the published run either).

| Arm (median) | Growth sets, published | rebuilt | Glucose fluxes, published | rebuilt |
|---|---|---|---|---|
| Full-length 16S, source removed | 0.58 | 0.50 | 0.70 | 0.69 |
| V4, source removed | 0.37 | 0.35 | 0.58 | 0.54 |
| Complete MAG, source removed | 0.69 | 0.67 | 0.79 | 0.85 |
| Same family, another genus (baseline) | 0.29 | 0.28 | 0.53 | 0.53 |
| Another phylum (baseline) | 0.09 | 0.09 | 0.28 | 0.27 |

- On the organisms both runs score, no method arm's mean changes by more than 0.033, and no change is resolved.
  Three baseline means do change: growth sets +0.039 (same family; 95% interval 0.014 to 0.068) and +0.022 (another phylum; 0.006 to
  0.040), and exchange fluxes of another phylum -0.062 (-0.096 to -0.028).
- **V4 against the same-family baseline on internal fluxes is no longer resolved** (mean +0.027, -0.018 to +0.070, q = 0.15; published +0.061,
  q = 0.010). It is still ahead on growth sets (+0.077, q = 0.018).
- Exploratory: with the repaired models the released probabilities lower full-length 16S's internal-flux agreement in selections of two or more genomes
  (-0.043, -0.075 to -0.014, 31 organisms; published -0.022, -0.057 to +0.011, 26 organisms).

Files: `data/main_curated` (rows, models, cells.csv, summary.json, numbers.json, table_gemflux.tex). Not yet in the paper.

## Masks by GTDB names as well (declared 2026-12-30, before any selection with them)

Andrew, 2026-12-30 ~9:20 PM CST, to "Should I also mask the panel by GTDB names?": "yes perform this job and then compare the results".

**Why.** NCBI leaves 31% of the voting genomes without a genus and 23% without a family. They pass the masks whatever they are, and hold 30 to
35% of the vote's weight in the masked arms. GTDB names more than half of them.

**Rule.** A hit is masked when its NCBI genus (or family) is the source's, as before, **or** when its GTDB genus (or family) is the source's.

- GTDB r232 taxonomy of all 901,341 genomes (`reference_maps/raw/clearinghouse_r232_twins`), joined to BV-BRC genomes by assembly number in
  BV-BRC's genome table of 2026-12-17; GenBank and RefSeq copies and versions of one assembly count as one. GTDB names are compared exactly,
  suffixes included. A genome that GTDB does not have, source or hit, is judged by its NCBI name alone.
- **Same organisms as before.** An arm has a mask only where NCBI names the source's genus (family). GTDB could define 4,919 more arms, for
  sources that NCBI leaves unnamed; they are counted here and not built, so that the two maskings can be compared on one population.
- **Everything else is unchanged:** hits, depths, deep-search rule, selector, vote on function strings, templates `curated`, ModelSEEDpy
  601c1ce, scoring. Only function sets that no finished model has are built.

**Known when this was written:** counts only. In the present masked arms GTDB places this share of the vote's weight in the masked taxon:
15.4% (full-length, genus), 27.5% (full-length, family), 8.2% (V4, genus), 19.3% (V4, family), over sources with a GTDB name. 1,971, 3,022,
2,036 and 3,662 arms would lose at least one voter. No flux or gene content of the new arms has been computed.

**Checks before scoring.** (1) Source kept and MAG arms: selections, neighbors and voted sets identical to the present ones. (2) Source removed:
identical, except for records that the new masks empty, which the design searches deeper for all three regimes. (3) No neighbor of a masked arm has the
source's masked name in either taxonomy. (4) New models built on more than one machine are identical; FF, a new machine, first repeats 36 finished
models.

**Readouts.**

1. Means of the four masked arms on all organisms they score, and the paired change on the organisms both maskings score (95% interval over
   organisms, and with whole families resampled).
2. The steps source removed to genus to family masked, as in the table above, with pFBA and minimum L2.
3. Each masked arm against a random genome of the same family (genus masked) or phylum (family masked), as in `baselines.json`.
4. The vote's weight that neither taxonomy can place: a voter without an NCBI name at the masked rank and without a GTDB name on its own or the source's side.
5. Sensitivity: only sources with a GTDB name; only arms where that unplaced weight is under 5%.

**Expected:** the masked means fall, the family mask more than the genus mask and full-length more than V4, and the order of the regimes stays.

**What would change a conclusion.** The statement "agreement falls at every step" is dropped for a step whose interval includes 0. If a masked arm
no longer beats its baseline, that is said wherever the arm is shown. The new masks replace the present ones in slides and paper whatever they show;
the present values stay in the repository and are quoted once for comparison.

### Results (scored 2026-12-31, 4:45 AM CST)

**The masked scores fall, as expected, and with the genus masked little is left of the lead over a random relative.** These masks replace the earlier ones.

| Arm | NCBI names | NCBI and GTDB names | Change on the same organisms | Families resampled | Models that differ |
|---|---|---|---|---|---|
| Full-length 16S, genus masked | 0.566 | **0.548** | -0.019 (-0.022 to -0.016) | -0.019 (-0.025 to -0.014) | 1,962 of 5,616 |
| Full-length 16S, family masked | 0.495 | **0.458** | -0.036 (-0.040 to -0.033) | -0.036 (-0.044 to -0.029) | 2,858 of 5,890 |
| V4 16S, genus masked | 0.537 | **0.525** | -0.012 (-0.014 to -0.010) | -0.012 (-0.016 to -0.008) | 2,007 of 7,202 |
| V4 16S, family masked | 0.479 | **0.453** | -0.026 (-0.029 to -0.024) | -0.026 (-0.033 to -0.020) | 3,597 of 7,625 |

- **Checks:** all four passed. Source kept and MAG arms are identical. 100 source-removed arms were searched deeper, 82 votes among them changed, and their means moved by less than 0.001. No
  voter shares the masked name in either taxonomy. FF repeated 36 of 36 models, and all 819 of the 8,023 new models that two machines built are identical. 9 models cannot be built or gapfilled, all of the kinds seen before.
- **The same direction in the other readouts:** exchange fluxes fall by 0.008 to 0.029 and Biolog growth sets by 0.019 to 0.042, and minimum L2 keeps the order.

**The steps get larger and stay clear of 0** (organisms that all four regimes score; n = 5,347 and 6,925 now):

| Step | Full-length, NCBI | Full-length, both | V4, NCBI | V4, both |
|---|---|---|---|---|
| Source removed to genus masked | +0.089 (0.083 to 0.095) | +0.107 (0.101 to 0.113) | +0.061 (0.057 to 0.066) | +0.074 (0.069 to 0.079) |
| Genus to family masked | +0.068 (0.063 to 0.073) | +0.087 (0.082 to 0.092) | +0.058 (0.054 to 0.062) | +0.071 (0.067 to 0.076) |

**Against a random relative** (truth model of a random other panel genome, same template). The relatives had been drawn by NCBI names, so 166 of the 6,159 genomes "of another genus" and 69 of the
7,788 "of another family" were in the source's own GTDB genus or family. They were drawn again (or left out where no other was available) after the first comparison had been read, so that the
baseline follows the same rule as the masks; both versions are given.

| Arm | Baseline, a random genome of | Means now | NCBI masks, draws by NCBI names | NCBI masks, draws by both | New masks, draws by NCBI names | New masks, draws by both | the same, families resampled |
|---|---|---|---|---|---|---|---|
| Full-length 16S, genus masked | another genus of the family | 0.557 against 0.534 | +0.039 (0.032 to 0.046) | +0.041 (0.034 to 0.048) | +0.020 (0.013 to 0.027) | +0.023 (0.016 to 0.030) | +0.023 (0.003 to 0.041) |
| V4 16S, genus masked | another genus of the family | 0.536 against 0.529 | +0.017 (0.011 to 0.023) | +0.019 (0.013 to 0.025) | +0.005 (-0.002 to 0.011) | +0.007 (0.001 to 0.014) | +0.007 (-0.012 to 0.025) |
| Full-length 16S, family masked | another family of the phylum | 0.459 against 0.389 | +0.106 (0.099 to 0.113) | +0.107 (0.100 to 0.114) | +0.069 (0.062 to 0.076) | +0.070 (0.063 to 0.077) | +0.070 (0.045 to 0.095) |
| V4 16S, family masked | another family of the phylum | 0.453 against 0.388 | +0.091 (0.085 to 0.097) | +0.092 (0.086 to 0.098) | +0.065 (0.059 to 0.071) | +0.065 (0.059 to 0.071) | +0.065 (0.045 to 0.085) |

- **With the genus masked, little is left of the lead over a random genome of another genus of the family.** With the same random genomes on both sides it falls from 0.041 to 0.023 for full-length 16S and
  from 0.019 to 0.007 for V4. **V4's lead is not established:** its interval excludes 0 over organisms with one set of draws and not with the other, and includes it when families are resampled; on the sources
  that GTDB lists, where the new mask can act, it is +0.004 (-0.003 to 0.011, n = 4,644), against +0.019 (0.006 to 0.033, n = 1,277) on the others. Full-length 16S keeps a narrow lead there too: +0.022
  (0.014 to 0.030, n = 3,685). On the organisms whose voters can all be placed neither input leads (full-length -0.004 (-0.018 to 0.010), n = 1,325; V4 -0.014 (-0.028 to 0.000), n = 1,205). So with the
  genus gone, the prediction is worth about one random relative of the family.
- **With the family masked, both inputs still beat a random genome of the phylum.**
- **Full-length 16S against V4** on shared organisms: +0.022 with the genus masked and +0.008 with the family masked (0.028 and 0.016 before).

**What limits the masks now.**

| Share of the vote's weight, mean over arms | Full-length, genus | Full-length, family | V4, genus | V4, family |
|---|---|---|---|---|
| Placed by neither taxonomy: NCBI masks | 16% | 20% | 16% | 17% |
| Placed by neither taxonomy: new masks | 18% | 27% | 17% | 21% |
| Without an NCBI name (the 30 to 35% quoted before): NCBI masks, new masks | 33%, 31% | 35%, 33% | 30%, 29% | 30%, 28% |
| Not in GTDB: new masks | 36% | 53% | 33% | 44% |
| Arms whose source is not in GTDB | 19% | 20% | 21% | 22% |
| Arms whose voters end within 0.02 identity of the best one | 38% | 50% | 38% | 44% |

- **Too lenient:** relatives that neither taxonomy can place still vote, and sources or voters that GTDB lacks are masked by NCBI's names alone. This would make the masked means too high.
- **Too strict:** a hit goes when either taxonomy places it in the taxon, also when the other places it elsewhere. By the check below, 20 to 34% of the drop comes from arms that lost only such voters.
- **Cut short:** only records that a mask emptied were searched deeper, so where the other lists end early the vote sees fewer relatives than a full search would give. The drop is there without these arms too
  (-0.040 to -0.054 by the check below), so this affects the levels, not the drop.
- **The sum of these errors is not known.** Where under 5% of the weight is unplaced, the family-masked means are lower (0.431, n = 2,282, and 0.427, n = 2,800) but the genus-masked ones higher (0.560, n = 2,404,
  and 0.541, n = 2,695); those are other organisms, so neither is a correction.

**Verified** with independent code (2026-12-31): the 818,405 GTDB names, no leak in 26,344 masked arms, the reason for every voter that vanished, all 26,338 masked fluxes with their means and n, the changes, the steps,
both sets of random genomes and the weights above. The drop grows with the weight removed, is about 0 where no voter was lost, does not come from worse voters, shows in minimum L2 and in the overlap of reactions, and
all 626 new models built on both FF and poplar are identical. Not repeated: building models from their function sets, and the
scores of the source-kept arms, which were checked on 2026-12-25 and taken as they stand. The corrections of that check are in the text above.

Scores: `data/panel10k_release/gtdb` (on FM `data/panel10k_fix/scores_gtdb`); the comparison: `scripts/p10k_gtdb_compare.py`, `against_ncbi_masks.json` there.

