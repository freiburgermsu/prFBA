# Pre-declaration: consensus vote vs union on the GEM harness's MAG arms

Written 2026-12-17 (CST) by the taxfold session, before any MAG-arm vote genome was built or scored.
Uncommitted; its sha256 was sent to the MAG-pipeline owner session as a timestamp witness.

## Why

Andrew, 2026-12-17: the consensus vote applies to "every implementation of prFBA, including the MAG pipeline,
unless there is compelling evidence to selectively apply this approach to some applications versus others".
The vote was benchmarked only on 16S queries. This test asks whether MAG inputs give such evidence.

## Population

The GEM flux harness (`gem_flux_validation/`, `scripts/plan.py`) MAG arms:

- `mag_c100_excl`: synthetic MAG, 100% complete, 0% contamination, references at ANI >= 95 excluded;
- `mag_c50_excl`: the same at 50% completeness.

Organisms are those scoreable per metric in `RESULTS.md` (174 and 169 overall).
Records are score_mag's ASV-schema records (`mag_validation/score_mag.py` `build_record`) from the stored panel skani hits.
The union arm is the harness's stored MAG arm (k/n, `pfunc=None`, as the MAG pipeline ships).

## Arms

- **union**: the stored harness arm, unchanged.
- **vote (primary)**: the frozen vote rule (`consensus_vote.py`: K 100, tau 0.02 on identity = ANI/100, one
  neighbour per species, `reps_first=False`, THR 0.5 - 1e-12, TOPC 8, donor walk-down, F2 = reps).
  - Stage 0 uses the caller's selection knobs (`mag_skani_hits.ANI_KNOBS`), not the 16S constants:
    AF_query >= 0.15 (`cov_min`) and ANI >= 0.83 (`family_floor`); no SW-edlib check (`edlib_identity` is None).
  - synth.py's majority filter is not applied. The harness MAGs carry 0% contamination, so the filter is moot here.
  - Fallback when nothing survives: the selected reps at w = 1, as in the port.
- **Exploratory only (not part of the decision):**
  - (e1) stage 0 with the 16S constants as the port ships (coverage >= 0.90, floor 0.865);
  - (e2) tau 0.05.
- **Pricing (primary):** p = 1 for every feature in both arms, the content contrast at matched pricing used by the
  16S GEM run. The MAG arms' k/n is 1 at n = 1.
- **Runner:** the same as the 16S vote GEM run (`region_validation/shared_reference/picrust2_matching_review/consensus/flux_gem.py`):
  the same gapfill, objective and media, and the same scoring (`flux_gem_score.py`).

## Contrasts

- **Primary:** four paired contrasts, vote - union, paired Wilcoxon, BH over the four:
  - Biolog Jaccard and internal glucose-flux Ruzicka;
  - each in both `mag_c100_excl` and `mag_c50_excl`.
- **Secondary:** mean PGFam F1 against the truth genome per arm, with an organism-bootstrap 95% CI.
- **Descriptive:**
  - the number of organisms per arm whose vote family set differs from the union's;
  - the mean number of families added and removed;
  - the share of records with no stage-0 survivor.

## Decision rule (fixed before scoring)

- **Compelling evidence against the vote for MAGs** is either of the following:
  - **H:** any primary contrast with BH q < 0.05 and a negative mean difference;
  - **G:** the secondary PGFam F1 difference with its whole 95% CI below 0, in either arm.
- **If H or G holds:** report it to Andrew with a recommendation that the MAG pipeline keep the union.
- **Otherwise:** the vote applies to the MAG pipeline, Andrew's default. That includes the case where nothing is
  significant.
- **Low power:** if fewer than 20 organisms in an arm have a vote set that differs from the union's, report that arm
  as low-powered. It counts as no evidence either way, not as evidence for or against.
- The exploratory arms (e1, e2) are reported but cannot trigger H or G.
