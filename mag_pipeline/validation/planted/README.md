# Planted-contaminant benchmark of steps 2–5 (`validation/planted/`)

Implements mag_pipeline DESIGN.md section 6: chimeras with known contig origin are audited with
the pipeline's own step 1 and contig_audit code, and the pre-declared criterion picks the
default contamination rule. Frozen modules (`common`, `refs`, `runs`, `synth`, `contig_audit`,
`qc`, `refine`) are imported read-only. Work outputs live in `work/` (gitignored).

**Writes.** Nothing here writes under `mag_pipeline/runs/` (the orchestrator's live runs and the
pilot), the rollout, `bvbrc_cache/`, `reassembly_2026/` or `unassembled_nt_lca/`. Deletes,
links, renames, copies and directory creation go through `plib.checked`
(`common.check_writable`, plus a refusal of anything under `runs/` and of any ancestor of
`runs/` or of a forbidden root, so no recursive delete can reach them). Files are written by
common's atomic writers, which call `common.check_writable`; the `runs/` refusal reaches them
through `plib.guard_work`, which every CLI of the package calls on its work or output directory
before writing (every output lies below it); `panel_run.py` also refuses the pipeline cache
`cache/` and its ancestors (`panel_run.checked`). The one exception, `gunc_rescore.py`, is not an
entry point: it runs in the GUNC env (no `common`), and `run_planted gunc` and `panel_run gunc`
write its job file and make and check every directory it writes into before calling it. skani, minimap2, GUNC
and CheckM2 write only into directories made or checked this way.

```
plib.py            ids, relation classes, lineages, sample helpers, work layout, write guards
make_chimeras.py   real-chimera arm generator (FASTAs, manifest, truth)
run_planted.py     protocol driver: sample-step1, search, gunc, gunc-check, evidence, fidelity,
                   fidelity-compare
gunc_rescore.py    GUNC 1.1.1 run_gunc() on assembled DIAMOND hits (runs in the GUNC env)
score_planted.py   metrics, baseline exclusion, parameter grid, default-rule criterion,
                   panel-scope comparison
checkm2_subset.py  CheckM2 before/after removal on a subset of real chimeras
panel_arm.py       panel arm generator (synth_mags copy, dose fixed), plan, the exclude filter
panel_run.py       panel arm driver: search, gunc, refs, evidence, score (clean truth and
                   panel_summary.json for score_planted --panel-summary), status
gate_check.py      QC gate on panel-arm bins (keyed staging, CheckM2 before/after, GUNC
                   clause from panel_run, qc.gate)
run/               full-run scripts (systemd user units; full_run.sh real-chimera arm,
                   panel_gate.sh panel arm and gate); not launched by the author
../../tests/test_planted.py
```

## Real-chimera arm

**Recipients** are the HQ bins of `keep/bins.tsv` (`quality == HQ`, re-checked as CheckM2 ≥ 90 /
< 5 and GUNC pass). **Donors** are the other HQ bins of the same sample.

**Relation source.** Classes (same_genus, same_family, same_phylum = different family same
phylum, diff_phylum; `unknown` when a needed rank is missing) use the GTDB-Tk R232
classifications of these exact bins (`rollout_final/results/bins_all.tsv`). Every HQ bin was
checked byte-identical (sha256) to the FASTA GTDB-Tk classified (`rollout_mags_kept`); a
mismatch would drop the lineage (class unknown). Both pair members come from one release and
one classifier, which the production step-1 path cannot give: step 1 places a MAG by its skani
anchor in GTDB r226, which gives no species for a genus-tier anchor and no genus for a
family-tier one, and no lineage at all for an abstained MAG (in the pilot sample 1 of 3
recipients and 1 donor abstained). The r226 anchor lineage (truncated at the anchor's tier) is
kept per pair as `relation_r226` for a cross-check. Limits: R232 and r226 can name taxa
differently (genus splits); GTDB-Tk lineages of novel MAGs are placements, not ANI-level
identity, so `same_genus` pairs can include two strains of one species (relation does not split
them; such a donor is a contaminant by truth but its contigs align to the recipient's own
species reference, so the rules keep them, which lowers recall, not precision).

**Donor choice.** Per recipient and class, the brief's rule: CRC32(`<recipient>|<class>`)
modulo the number of sorted candidates of that class (`--donor-pool all`, the default). Opt-in
`--donor-pool reachable` instead draws among the candidates whose contigs ≥ 1 kb reach the band
of the 30% dose (at least 27% of the recipient's bp), when any can. In the full plan it changes
no donor (0 of 336 pairs), and the pilot's 6 pairs are the same under both.

**Doses.** 5, 10, 20 and 30% of recipient bp, whole donor contigs ≥ 1 kb, plus dose 0 per pair
(the recipient alone, audited with that pair's donor absent). The donor's usable contigs are put
in the pair's CRC32(`<recipient>|<donor>|<contig>`) order. Rule `nested_band_to_target`
(`plib.DOSE_RULE`, tolerance `plib.DOSE_TOL` = 0.10, `make_chimeras.take_doses`): the four doses
are built in ascending order, each starting from the previous dose's set; the order is walked
from its start, and every unused contig is added whose length keeps the total at or below the
band's top (dose × 1.1 of the recipient's bp, in whole bp) until the total reaches the target
(dose × recipient bp). A dose is emitted when its total lies in the band dose × (1 ± 0.1);
otherwise it is skipped, as `shortfall` (the donor's usable bp is below the band) or
`off_target` (the walk ends outside it). So the realized dose is at or above the target unless
no unused contig fits under the band's top, and never above the top; the doses are nested and,
the bands being disjoint, no two doses share a contig set; at 30% the band's top (0.33) is a
donor share of 24.8% of the chimera, below contig_audit's 25% per-iteration removal cap, so one
audit can remove every planted contig. A contig too long for a low dose's band waits for a
higher dose; the cost is a mild length bias at 5%: in the full plan the mean planted contig is
15.1 kb at 5% vs 16.5, 17.4 and 17.6 kb at 10, 20 and 30% and 17.7 kb over all usable donor
contigs (medians 7.7-7.8 kb throughout), and 51, 43, 28 and 16% of the sets are not a prefix of
the pair's order. The brief's minimal-prefix rule ("until the dose is reached") was replaced
because, in the full plan, it overshot (5%: median 1.10× the target, 49 of 336 above 1.5×, up to
4.7×), made 23 dose > 0 chimeras byte-identical to a lower dose of their pair, and put 41
chimeras (39 at 30%) over the 25% removal cap.

Headers `<chimera>|<original contig>` with chimera id `<recipient>__pl_<class>_dNN`; recipient
contigs in file order, then the donor contigs in the pair's order. Truth: `truth.tsv` (chimera,
contig, length, origin, donor_mag, relation, dose_target, dose_realized); the manifest
`chimeras.json` keeps per chimera the donor contigs, realized dose, band, status and FASTA
sha256, and the doses not made under `skipped` with their reason. The dose sets are always
planned over the full design and the donor choice depends only on the sample's HQ bins, so a
pilot chimera (`--recipients`, `--classes`, `--doses` subsets) is byte-identical to the same
chimera of the full run.

Full plan (13 samples with ≥ 2 HQ bins, 153 HQ bins; no `unknown` pairs: all have R232 lineages
and are byte-identical to the classified FASTAs): 336 pairs (diff_phylum 153, same_phylum 105,
same_family 56, same_genus 22), 1,679 chimeras (765 / 525 / 279 / 110, incl. 336 at dose 0),
6.44 Gbp. One dose is not made: `off_target`, R2_C_H2O__maxbin2.Bin.047 same_family at 5% (the
walk ends below its 36.5-44.6 kb band); none for `shortfall`. Realized doses (min / median /
max): 0.0476 / 0.0517 / 0.0550, 0.0956 / 0.1028 / 0.1100, 0.1990 / 0.2041 / 0.2198 and 0.2718 /
0.3044 / 0.3299, i.e. median 1.035, 1.028, 1.021 and 1.015 × the target; below the target in
2, 3, 1 and 4 of the 335-336 chimeras per dose (lowest 0.906 × the target). Planted contigs
summed over dose > 0 chimeras: 21,914 / 14,235 / 5,304 / 2,772 (diff_phylum / same_phylum /
same_family / same_genus), so every class clears the criterion's 20-contig floor.

**Reruns.** The manifest records its settings (relation source, donor-pool rule, dose rule and
tolerance, minimum donor contig, design doses); `make_chimeras` refuses a manifest made with
other settings before writing anything, unless `--rebuild` (the sample is then planned afresh).
A chimera FASTA is kept only when its manifest entry has the same donor and donor contigs and
the file still has the recorded sha256 (otherwise it is rewritten); entries of the requested
scope that the current plan no longer emits are pruned with their FASTAs. `truth.tsv` is
rebuilt from the manifest and checked against the FASTAs' sha256.

**Step 1 on the chimera.** `run_planted search` runs `synth.skani_search` (vs GTDB r226, top 100)
on at most 50 chimeras per call, each call in its own directory (`work/search/<batch>/c<NNN>/`):
with more than 50 query files skani 0.3.2 builds its full marker index (~38 GB, ~5 min; measured
2026-12-03: 50 files none, 51 files index, although its help text says 100), a mode
production step 1 never uses, and every call's log is checked for it ("Full index option
detected" stops the stage). Then `refs.translate_hits` and `synth.select` with the production
knobs (majority-aware anchor). The records (`work/<S>/step1/<cid>.json`, with the sha256 of the
FASTA searched) are written after each call, so an interrupted search resumes with the chimeras
that lack a current record. Check: every dose-0 chimera's skani record equals its recipient's
record from the sample's own step 1 (pilot 6/6); `search` and `evidence` stop otherwise.

**Sample step 1.** The other bins' records come from step 1 of every DAS Tool bin of the
sample: for R2A_B_H2O copied read-only from the orchestrator's `runs/R2A_B_H2O/iter0` and
re-translated/re-selected with the current code (identical for all 28 bins); for the other
samples `run_planted sample-step1` runs `runs.init_run` + `synth.run_step1` under
`work/<S>/sample_run`.

**Audit with the donor absent.** The sample set is every DAS Tool bin except the recipient and
the donor, plus the chimera (MAG records are dropped, not genome ids: another bin that shares the
donor's reference keeps it). Evidence uses contig_audit's own functions: `build_panel`,
`_minimap2` (production flags `-c -x asm20 --secondary=yes -N 50 -p 0.5`), `parse_paf`,
`gather_evidence` with the sample's real depth tables (`load_depth(depth_dir)`, own library =
the sample) and the chimera's own GUNC output, then `decide`. As `audit_iteration` does since
the orchestrator's Batch A, a chimera whose own-reference DNA could not be fetched is refused
(`contig_audit.check_own_dna`), and a panel competitor without DNA is dropped.

**Panel scope** (`evidence`, `fidelity` and `score_planted` take `--scope`). `chimera` (the
default; DESIGN 6 and the brief): only the chimera is audited, so its panel is
`build_panel([chimera], ...)`: its own references, its hit-list competitors and `other_mag_ref`
= the own references of all other bins. `sample`: the panel of the production iter-0 audit of
that sample set, `build_panel(every MAG of the set)`, which adds the other bins' hit-list
competitors (role `panel` in the chimera's evidence). Outputs are kept apart (`evidence/`,
`fidelity/`, `score/` vs `evidence_sample/`, `fidelity_sample/`, `score_sample/`);
`score_planted --compare-scopes` reports, per rule at the production defaults, the contig
decisions that differ between the scopes (by origin, transition and the competitor's role) and
the pooled metrics and criterion under each. Pilot (18 chimeras, `work/scope_compare_pilot/`):
sample-scope panels hold 63-72 genomes (114-139 Mbp) against 21-24 (~40 Mbp). At the production
defaults 3 / 2 / 3 contig decisions change under competitive / combined / literal: two donor
contigs (73 kb) become REMOVE_COMPETITOR through another bin's hit-list competitor (from
KEEP_NO_EVIDENCE under competitive, from REMOVE_TAXONOMY under combined), one recipient contig
(15 kb) goes from KEEP_NO_EVIDENCE to KEEP_GUARD (competitive), and under literal the cap's
order shifts (a 36.7 kb donor contig is removed instead of an 11.8 kb donor contig and a 4.6 kb
recipient contig, which become KEEP_CAPPED). Pooled bp-recall moves 0.306 -> 0.318 (competitive)
and 0.489 -> 0.493 (literal), combined stays 0.718, bp-precision is unchanged, and the criterion
picks the same grid point. The full run scores scope `chimera` on every sample and adds scope
`sample` for `SCOPE_SAMPLES` (stage `scope`, default R2_A_H2O); which scope decides the default
rule is the orchestrator's call.

**Batching (exact).** One minimap2 run is shared only by chimeras with an identical target set
(the sorted panel, or the own-reference list); a query's alignments do not depend on the other
queries. `run_planted fidelity` re-does a chimera the production way — `runs.init_run` of a mini
run (every bin but recipient and donor, plus the chimera), `synth.run_step1` (skani served from
the stored records: `synth.skani_search` is swapped for a function returning the stored raw
records for the duration of the call, so translate, select, build and DNA fetch run unchanged
without a second search), the chimera's GUNC dir as `iter0/qc/gunc`, then
`contig_audit.audit_iteration(mags=[chimera])` (scope `sample`: every MAG of the mini run)
under each rule — and compares every evidence cell and decision; `run_planted
fidelity-compare` re-checks the saved direct audits, separating evidence cells, decisions as
written, and both TSVs replayed. Results: see Pilot. In the full run `full_run.sh fidelity`
first puts in place the genome features the mini runs build their MAGs from (`score_planted
--fidelity-genomes`: the own references of every bin of the sample's step 1 but recipient and
donor, and of each chimera's step-1 record in the canonical hit order; BV-BRC, 3 attempts, into
`mag_pipeline/cache/genomes`; report `work/<S>/fidelity_genomes.json`): a chimera whose
references cannot be built is 'failed' in its mini run but 'built' in the batched evidence, so
this step exits 2 naming any genome still without features (`postmerge_chain.sh` runs it,
`full_run.sh fidelity-genomes`, before any stage). It then runs both commands on the same
chimeras in both scopes and gates (`score_planted --check-fidelity`): the stage fails, naming
each file and flag, unless report.json and compare.json of both scopes exist, are readable JSON
objects of that scope and sample, cover exactly those chimeras and show equal cells and
decisions (every rule audited directly).

**GUNC.** Each chimera gets its own GUNC dir in the formats `qc.parse_gunc` and
`qc.gunc_contig_taxonomy` read. Cheapest faithful route: GUNC calls genes per contig (Prodigal
`-p meta`, gene ids `<contig>_<n>`) and DIAMOND reports at most one line per gene, so a chimera's
gene calls and DIAMOND hits are those of its contigs in the sample's GUNC run on the HQ bins
(R2A_B_H2O: the pilot's iter0 GUNC, read only), concatenated in the chimera's contig order with
the exact gene count, and scored by GUNC 1.1.1's own `run_gunc()` in the GUNC env
(`gunc_rescore.py`, `--contig_taxonomy_output --detailed_output` defaults as `qc.run_gunc`).
`run_planted gunc-check` runs `gunc run` directly on 3 chimeras and compares (see Pilot).

**Freshness.** Every stage checks that a chimera's FASTA still has its manifest sha256. Step-1
records and GUNC outputs (`gunc/<cid>/rescore.json`) keep the sha256 of the FASTA they were made
from: `search` and `gunc` redo stale ones and `evidence` refuses them. The evidence key (schema
3, in `evidence*/<cid>.json`) holds the panel scope, the target and own-reference lists, the
FASTA, GUNC and step-1 hashes, the audit parameters and the sha256 of `contig_audit.py` and
`qc.py` (the code that makes the rows): `evidence` redoes every chimera whose key differs
(alignments come from the PAF cache when targets and query are unchanged), and `fidelity` and
`score_planted` refuse evidence of another FASTA, schema or code version. `score_planted`
(`load_sample`: score, `--compare-scopes`, `checkm2_subset`, `beside`) also refuses evidence
whose key does not record the canonical hit order of the step-1 records it was made from
(`raw_hit_order`, `(-ani, -af_query, -af_ref, genome_id)`), and evidence gathered while panel
genomes had no reference DNA (a non-empty `panel_missing_dna`), naming the files and genomes:
fetch the DNA (`run_planted prefetch-refs`), then rerun `evidence`, which redoes those records
by itself (their key holds the panel without those genomes; deleting them first is optional).
The PAF cache is keyed as production keys its own (target list, query sha256, preset, minimap2
arguments), so a new minimap2 binary would not invalidate it.

## Scoring and the criterion (`score_planted.py`)

Every rule and grid point is replayed with `contig_audit.decide` on the stored evidence rows.
Positive = donor contig; removal = `REMOVE_*` after caps and guards; pre-cap flag = `REMOVE_*` or
`KEEP_CAPPED` or `KEEP_GUARD`. Baseline: recipient contigs flagged (pre-cap) at dose 0 of the
same pair (donor absent, same rule and grid point) are excluded from false positives at every
dose of the pair and reported separately (`baseline.tsv`, `baseline_*` columns).
Cells: rule × grid point × class × dose × anchor AF_query stratum (`<30`, `30-60`, `>=60`,
`abstained`) of the RECIPIENT's step-1 anchor (from the per-sample step 1; constant over a
pair's doses, so a stratum's dose response compares the same recipients): contig and bp
precision/recall of removal and of pre-cap flags, genuine bp lost, contaminant bp left,
baseline bp removed, guard trips (MINORITY_ANCHOR, IDENTITY_CONFLICT, FLOOR), `n_reanchored`
(chimeras whose own step-1 anchor differs from the recipient's) and the realized-dose range.
`chimeras.tsv` lists every scored chimera with the recipient's and its own anchor.

Inputs are refused when evidence was made from another FASTA, by another evidence schema or by
another version of `contig_audit.py`/`qc.py`, and when a chimera's realized dose lies outside
its recorded band (a manifest of an older dose rule). Missing evidence stops scoring unless
`--allow-partial` (the report then says PARTIAL); the report lists the doses `make_chimeras`
did not make, by reason. `--scope sample` scores `evidence_sample/` into `work/score_sample/`.

Grid (fixed in code before any evidence was scored; only thresholds that `decide` alone reads;
own_aligned, min_len_comp_cov, tax_min_genes, informative_depth and the panel/minimap2
parameters are baked into the evidence and not varied): literal `literal_own_frac` ∈ {0.1,
0.3, 0.5}; competitive `comp_frac` ∈ {0.3, 0.5} × `delta_id` ∈ {0.03, 0.05} × `delta_matches`
∈ {0.10, 0.20} × `noown_median_slack` ∈ {0.02, 0.05}; combined = each competitive point ×
`tax_max_frac` ∈ {1/3, 0.2} × (`tnf_z` = `cov_z` = `cov_profile_z`) ∈ {3, 4}. The first point of
each rule is the production default.

Criterion, verbatim from DESIGN 6, applied as: eligible rules are competitive and combined
(DESIGN 4.4: `literal` is the baseline, never the default; it is scored and reported); pooled =
bp sums over dose > 0 chimeras of the four known classes (`unknown` reported separately); a grid
point that removes nothing has undefined precision and cannot qualify or be "most precise"; a
class with ≥ 20 planted contigs and no removals has no false removal (clause met, listed as
`vacuous`); ties: higher pooled bp-precision, then competitive before combined, then grid
order. Outputs `work/score/{cells.tsv, pooled.tsv, baseline.tsv, chimeras.tsv, criterion.json,
REPORT.md}`.

## CheckM2 before/after on a subset (`checkm2_subset.py`)

DESIGN 6 asks for CheckM2 before/after on a subset. After `score`: `stage` takes the dose > 0
chimeras of the four known classes in CRC32(chimera id) order, the first `--per-cell` (default
3) of every class × dose cell, replays each chimera's rows under each rule's production default
and (with `--criterion`) the chosen grid point, and stages, as `qc.stage_input` does (original
contig ids): the chimera (before), the chimera minus each distinct removal set (after), and the
pair's dose-0 chimera (the recipient alone). The rows are the evidence of `--scope` (default
`chimera`; `full_run.sh` stages `sample`, which decides, with `--criterion
work/score_sample/criterion.json`), and `stage` refuses, before writing anything, a
criterion.json whose `scope` (written by score_planted; absent counts as `chimera`) differs.
`checkm2` runs `qc.run_checkm2` (production settings, CPU) on them once at least 60 GB is
available (`wait_for_memory`, as `need_free` in the run scripts: a shortfall stops at once, or,
with `NEED_FREE_WAIT_MIN` set, after polling every `NEED_FREE_POLL_S` (60) s for up to that many
minutes; a stop exits 3); `report` gives per chimera × setting the completeness and
contamination before, after and of the recipient, after − before, after − recipient, and
`qc.gate(before, after)` (GUNC clause inactive), with means and gate acceptance per setting ×
class × dose (`report.tsv`, `summary.json`). Freshness: `subset.json` keeps a key (each staged
genome's source sha256 and removed contigs, and the settings) and the scope; `stage` recomputes
the key on every call and restages when it or the scope differs, `checkm2` reuses a report only
when `checkm2/subset_key.json` equals it, and `report` refuses a report made for other genomes.
Pilot: `stage` picked all 12 dose > 0 chimeras (2 classes x 2 doses x 3) and staged 42 genomes
(12 before, 24 distinct after, 6 recipients; 111 MB) for 4 settings (the three defaults and the
pilot's chosen combined:021) in `work/checkm2_subset_pilot/`; `checkm2` was not run here (about
15 GB, over this run's 3 GB cap).

## Panel arm (`panel_arm.py`, `panel_run.py`)

DESIGN 6: "the panel arm's precision is reported beside [the criterion] as the clean-truth
check"; reference availability is its question (regimes `include`/`exclude` × donor
references present/absent).

**Generator (`panel_arm.py`).** Copied from `mag_validation/synth_mags.py` (not imported or
edited): `fragment` and `take_to_fraction` (verified identical to the original by test),
`|s<i>`/`|x<i>` headers. The CORRECTIONS.md first-fragment floor is fixed there already
(allow_empty mode); the copy keeps it and adds: dose = donor bp / retained source bp with
dose_realized recorded (synth_mags' share donor/(source+donor) kept as `contamination_share`);
no silent cap or zero graft (status `shortfall`); donor pieces < 2.5 kb never grafted; nested
doses on one retained source per (source, completeness). Donors: same genus (other species) /
same family / cross-phylum from the panel genomes' GTDB r226 lineages (accession map → GTDB
taxonomy), CRC32 per `<gid>|<class>`. 4,530 of the 9,997 panel genomes have a GTDB r226 lineage
through the accession map; all of them are GTDB r226 species representatives, so a source's own
reference is in the skani database (under `include` a MAG's anchor is normally its source
genome itself). `make` keeps a panel made with the same settings whose FASTAs still have the
sha256 recorded in panel.json (`settings`, per-entry `fasta` and `sha256`); otherwise it removes
panel.json, rewrites every MAG deterministically, removes FASTAs of other settings and writes
panel.json last. `plan` gives, in memory, the MAGs, planted contigs and bp per class × dose ×
completeness that `make` would write (used to size the full run).

**Driver (`panel_run.py`)**, mirroring production as `run_planted.py` does:

* `search`: one production step-1 skani search (`synth.skani_search`, GTDB r226, top 100,
  `--min-af-search 0`) over every panel MAG with dose status ok (dose 0 included) and the intact
  sources and donors (upper-cased copies of `mag_validation/contigs/<gid>.fna` under
  `run/genomes/`, queries `panel__genome_<gid>`), in calls of ≤ 50 queries
  (`run_planted.MAX_SEARCH_QUERIES`: from 51 query files skani 0.3.2 builds its ~36 GB full
  index; `run_planted.chunks`; every call's log is checked for skani's full-index mode,
  `run_planted.assert_non_indexed`; `--chunk` above 50 is refused before anything runs). Raw
  records are stored per query with the sha256 of the FASTA searched
  (`run/step1/<query>.json`): an interrupted search resumes, a rebuilt MAG is searched again.
  `step1_checks.json`: intact genomes and dose-0 MAGs whose best hit is their own GTDB
  accession.
* Regimes, per audit unit, computed from the raw records exactly as production step 1 picks
  references from a database without some species. A genome's species in the database is its
  GTDB accession(s) and every reference ≥ 95% ANI to the intact genome (`exclusion_set` over
  the intact genome's raw record). `include` uses the raw record; `exclude` first removes the
  source's species (`exclude_hits`; the donor genome's record gets the same exclusion: a
  database without the source's species); then `refs.translate_hits` and `synth.select` with
  `synth.knobs_with(None)` (majority-aware anchor). Donor regimes: `donor_present` (the donor's
  species is in the database, and the donor genome's own step-1 references enter the
  competitor panel as `other_mag_ref`: a sample in which the donor organism was binned too)
  and `donor_absent` (the donor's species is removed from the MAG's hits before translation,
  as `exclude` removes the source's, so no reference of it can be the MAG's anchor, a
  hit-list competitor or an `other_mag_ref`: DESIGN 6's "donor references ... excluded from
  the competitor panel"; under `exclude` both sets are removed). The donor's set never removes
  the source's own accessions (an overlap would be kept and recorded as `donor_overlap`).
  Before anything is aligned, every `donor_absent` panel is checked for a genome of the
  donor's species (the donor genome and the BV-BRC ids of the removed accessions in the donor
  genome's translated record); one found stops `evidence` (and `score`). Regime names
  `<include|exclude>.<donor_present|donor_absent>`.
* Audit units: every scored MAG with dose > 0 under each regime; each dose-0 MAG once per
  class under every regime (`<mag>__as_<class>`), in that class's database (that class's donor
  binned beside it under `donor_present`, its species removed under `donor_absent`). A unit's
  re-anchoring reference and anchor AF_query stratum are its dose-0 MAG's step-1 anchor in the
  unit's database. Shortfall MAGs are not scored.
* `gunc`: per-MAG GUNC directories `run/gunc/mags/<mag>/` in the layout `qc.parse_gunc` and
  `qc.gunc_contig_taxonomy` read, with `gunc.json` holding the FASTA sha256. The real-chimera
  arm's DIAMOND re-use from intact genomes does not apply (fragmentation cuts genes). Mode
  `direct`: `gunc run` with `qc.run_gunc`'s flags on the MAGs themselves (staged as
  `qc.stage_input` stages, batches of `--max-genomes`), each MAG's outputs split into its own
  directory. Mode `pooled` (default): one `gunc run` (same flags) on one genome per source that
  holds every distinct contig sequence of that source's MAGs once (`h<sha1>` names); each
  MAG's gene calls and DIAMOND lines are those of its own contigs' sequences, renamed to its
  contig ids in its contig order with the exact gene count, and scored by GUNC 1.1.1's own
  `run_gunc()` (`gunc_rescore.py`). Prodigal `-p meta` calls genes per sequence and DIAMOND
  reports per gene, so no gene is cut differently from a direct run; `--check N` stages N
  MAGs directly in the same GUNC call and compares their direct outputs with the pooled ones
  (`run/gunc/check.json`; maxCSS rows by value and by text, since a multi-genome call writes a
  CSS of 0 as 0.0). A GUNC call is reused only for the same staged content; a MAG's GUNC
  output is redone when its FASTA changed or it was made in the other mode. Pooled mode is a
  deviation from "a direct `gunc run` per panel MAG", made because the pilot's 21 MAGs exceed
  the 16 allowed in one direct pilot run and the full run's 936 MAGs would cost about 9× the
  DIAMOND work; `PANEL_GUNC_MODE=direct` runs the direct mode in the full run.
* `refs`: the reference DNA of every unit's panel, read only from `mag_validation/contigs`,
  this arm's store `run/ref_contigs/` or the pipeline cache `cache/ref_contigs/` (never
  written: `panel_run.checked` adds a refusal of `cache/` to `plib.checked`); anything else is
  fetched from BV-BRC (`genome_sequence`, the format `refs.ensure_ref_contig` writes) into
  `run/ref_contigs/`.
* `evidence`: per unit, the sample set is the panel MAG alone (plus the donor genome under
  `donor_present`); `contig_audit.build_panel([mag], ...)`, `_minimap2` with the production
  flags (one run per exact target set, own references separately; a query's alignments do not
  depend on the other queries), `parse_paf`, `gather_evidence` and `decide`, as
  `run_planted.evidence` does. A unit whose own-reference DNA is missing is refused
  (`contig_audit.check_own_dna`; `run/evidence/refused.json`); a competitor without DNA is
  dropped (`--no-fetch` never fetches). **No read depths**: `cov_own`, `cov_z` and
  `cov_profile_z` are empty, so the
  combined rule's comp-cov channel (`REMOVE_COMP_COV`) cannot fire; its taxonomy channel needs
  GUNC to fail the MAG. Key per unit (`run/evidence/<regime>/<unit>.json`; one function,
  `plan_units`, builds it for `evidence` and `score`): schema, regime, sha256 of
  `contig_audit.py` and `qc.py`, targets with the sha256 of each target's DNA, own references,
  FASTA sha256, GUNC output sha256 and mode, the raw skani record's hash, exclusion set and
  selection of the MAG, of its dose-0 MAG in the same database and of the donor genome, the
  donor exclusion set, and the audit parameters; units whose key differs are redone (PAF caches
  keyed by targets, target DNA, query sha256 and minimap2 preset/arguments are reused; query
  FASTAs and concatenated targets are removed after each alignment), and the evidence files of
  units that are not planned now (another unit layout) or are refused are removed.
  `--jobs` alignment groups at a time.
* `score`: truth from the headers (`|s` source = genuine, `|x` donor = planted), checked
  against truth.tsv. Every rule and point of `score_planted.GRID` is replayed with
  `contig_audit.decide` on the stored rows (`score_planted.decide_chimera`, `chimera_counts`,
  `finish`); no baseline is excluded (clean truth). Cells: rule × grid point × regime × class ×
  dose × completeness × anchor AF_query stratum (`<30`, `30-60`, `>=60`, `abstained`: the
  dose-0 MAG's anchor in the unit's database, constant over a pair's doses as the real-chimera
  arm's recipient stratum; DESIGN 6) with roll-ups (`cells.tsv`, column `stratum`, `all` = every
  stratum): contig- and bp-level precision and recall of removal and of pre-cap flags, genuine
  bp lost, contaminant bp left, guard trips; pooled rows per regime and over all regimes (dose >
  0, the three classes; class bp-precision of every class with ≥ 20 planted contigs; dose-0
  false removals beside them with the number of dose-0 audits, since every regime audits each
  dose-0 MAG once per class; `strata`, the same per stratum as JSON; `pooled.tsv`); `units.tsv`
  (anchor, anchor = source or donor, the dose-0 MAG's anchor and the stratum, re-anchoring,
  panel size, donor exclusion, donor references in the panel and their roles, GUNC mode and
  verdict); `anchors.tsv` (per regime × class); `REPORT.md` (with a table per stratum and the
  units whose removals differ between `donor_present` and `donor_absent` at each rule's
  default, `donor_regime_diff`); and `panel_summary.json` in the format `score_planted
  --panel-summary` renders (`score_planted.PANEL_SUMMARY_FORMAT`): the panel arm's pooled
  bp-precision, bp-recall, precision and class bp-precision per regime for the chosen grid
  point and every rule's default, beside the criterion (other JSON is printed as given, as
  before; the strata ride along under each regime). `score` rebuilds every unit's key as
  `evidence` would now and refuses evidence of another FASTA, schema or code version (with that
  reason) or whose key differs in anything else (step-1 records and exclusions, targets and
  their DNA, GUNC output and mode, parameters: "stale"), and missing units unless
  `--allow-partial`. GUNC modes are counted per distinct MAG from the evidence meta;
  `run/gunc/check.json` is reported only when it compared the GUNC batch the scored pooled
  outputs come from.
* `status`: what is current (no writes).

**What the donor regimes measure here.** Panel donors are GTDB r226 species representatives,
so the donor's species is in the skani database unless a regime removes it. `donor_present`:
the donor organism was binned beside the MAG (its step-1 references are `other_mag_ref`
competitors) and its species is in the database (the MAG's own step 1 can select a reference
of it or bring one in as a hit-list competitor). `donor_absent`: the donor's species is not in
the database, so the planted contigs can meet only more distant relatives of the donor (the
real-chimera arm's donors are bins of the same sample, whose species may or may not be in the
database). This replaces the first version of `donor_absent` (pilot evidence of 6:04 PM CST,
2026-12-03), which only left out the donor genome's `other_mag_ref` references: the donor's
references still reached 16 of 18 dose > 0 panels through the MAG's own step 1, and the two
donor regimes differed in 2 of 18 units. That reading (donor not binned, its species in the
database) is not built; it is `donor_present` without the `other_mag_ref` role. The note
`donor_regimes` of `panel_summary.json`, `anchors.tsv` and the REPORT's donor-regime table
give the counts of every run.

## QC gate on panel-arm bins (`gate_check.py`)

Panel MAGs at 50–70% completeness, dose > 0 (the first `--max-mags` in CRC32 order): `before` =
the planted MAG, `after` = the same MAG minus exactly its `|x` contigs, which is byte-for-byte
its dose-0 MAG (checked at staging), so one CheckM2 run per (source, completeness) serves all
classes and doses. Staged as `qc.run_qc` stages (`qc.stage_input`), CheckM2 by
`qc.run_checkm2` (`--allmodels`, CPU), rows by `qc.qc_rows`, decision by
`qc.gate(before, after)`. GUNC clause: when `panel_run gunc` has written a current GUNC output
for both MAGs of a pair (`--gunc-dir`, default `<panel>/run/gunc/mags`; `gunc.json` must hold
the MAG's FASTA sha256 now), their maxCSS rows go to `<side>/gunc/`, which `qc.qc_rows` reads,
and the clause (pass True → False) is active for that pair; otherwise it is inactive
(`gate_summary.json` says which, and counts True → False transitions). Freshness, as
`checkm2_subset.py`: `pairs.json` keeps a key (sha256 of panel.json, panel path, max_mags,
completeness range, the pairs, the sha256 of every staged FASTA); `stage` recomputes it on
every call and, when it differs, checks every FASTA against panel.json, removes pairs.json,
`before/` and `after/` and restages (pairs.json written last); `checkm2` reuses a side's report
only when `<side>/checkm2/stage_key.json` equals the key; `gate` refuses staging that is stale
against the panel as it is now and CheckM2 reports made for other inputs (the CLI stops with
the reason, exit 1).

## Pilot (R2A_B_H2O; correctness only)

Run 2026-12-03 (CST) on FM at <= 4 threads; outputs in `work/R2A_B_H2O/`, `work/search/`,
`work/score_pilot/`, `work/score_pilot_sample/`, `work/scope_compare_pilot/`,
`work/checkm2_subset_pilot/`, logs `work/*_pilot4.log`. Sanity check only: one sample, two
classes, 12 planted chimeras. Chimeras, chimera step 1 and GUNC re-scoring from 4:24-4:25 PM
CST (current dose rule; `synth.py`, `refs.py` and `qc.py` unchanged since); evidence (both
scopes), fidelity, scores, scope comparison and CheckM2 staging redone 4:54-4:59 PM CST with the
current `contig_audit.py` (sha256 822452ec..., the end of the orchestrator's Batch A, whose fixes
landed one at a time until 4:29 PM CST) and `qc.py` (82ddffec...).

* **Sample step 1**: copied read-only from `runs/R2A_B_H2O/iter0` (28 DAS Tool bins);
  translate + select re-applied with the current code: identical for all 28.
* **Chimeras**: 7 HQ bins give only same_phylum and diff_phylum pairs. Recipients
  metabat2.bin.004 (species anchor, AF_query 78.9), maxbin2.Bin.036 (genus anchor, 45.7),
  concoct.bin.090 (abstained) x 2 classes x doses 0, 10, 30 = 18 chimeras; realized doses
  0.1003-0.1066 (8-14 donor contigs) and 0.3033-0.3219 (13-45). R232 and r226 relations agree
  for the 3 pairs where both are known (r226 unknown for the other 3: the abstained
  concoct.bin.090 and the abstained donor metabat2.bin.045).
* **Step 1 on chimeras**: one skani call for the 12 dose > 0 chimeras, 44 s, 11.3 GB RSS (the
  search loads the r226 sketches; over this run's 3 GB cap); dose-0 records equal the
  recipients' 6/6. At dose 30 the majority-aware selection avoided a minority anchor for
  metabat2.bin.004 (both donors), while the abstained concoct.bin.090 and the genus-tier
  maxbin2.Bin.036 re-anchored on their same_phylum donor metabat2.bin.004's species reference
  (AF_query 19.7 and 18.7); the audit then trips MINORITY_ANCHOR and removes nothing under all
  three rules (their recipient contigs are flagged and held by the guard).
* **GUNC re-use vs direct `gunc run`** (concoct.bin.090 diff_phylum d10, maxbin2.Bin.036
  same_phylum d10, metabat2.bin.004 diff_phylum d30; one run, 4 threads, 24 min, 8.9 GB RSS,
  over the cap): maxCSS rows, all_levels and contig_assignments files byte-identical, gene calls
  per contig and DIAMOND lines identical, parsed `qc` views equal: 3/3. All 12 planted
  chimeras fail GUNC (CSS 0.54-0.98), all 6 dose-0 chimeras pass.
* **Evidence**: scope chimera 10 panel + 2 own alignment groups (panels of 21-24 genomes), scope
  sample 11 + 2 (63-72 genomes). The 12 new chimeras' alignments took 20 s and 1.5 GB (scope
  chimera) and 69 s and 2.7 GB (scope sample), with an intermediate `contig_audit.py` (Batch A
  was landing); the 4:54 PM redo reused every alignment (7 and 12 s). Against that 4:14-4:25 PM
  evidence only the `evidence` column (channel list) differs, in 362 of the 2,282 rows of each
  scope; no other cell and no decision changed.
* **Fidelity (batched vs direct audit_iteration)**, scope chimera: 6 chimeras covering species,
  genus and abstained recipients, doses 0/10/30, both classes and both re-anchored dose-30
  chimeras. Mini-run step-1 selection equal to the batched sample set 6/6; every evidence column
  equal and decisions equal under literal, competitive and combined 6/6 (63-221 contigs each);
  replaying both TSVs gives equal decisions and reasons (the earlier unformatted z-scores in
  `reason` are gone with Batch A's 6-decimal rounding). 3 min, 1.9 GB
  (`work/R2A_B_H2O/fidelity/{report,compare}.json`). Scope sample, on the re-anchored
  maxbin2.Bin.036 same_phylum d30 (`audit_iteration` over all 27 MAGs of the mini run, panel
  of 72 genomes as batched): selection, every evidence cell (221 contigs) and decisions under
  all three rules equal, replays equal; 103 s, 3.1 GB (`work/R2A_B_H2O/fidelity_sample/`).
* **Scores (pooled, dose > 0, baseline excluded; production defaults)**: literal bp-precision
  1.000 / bp-recall 0.489 (not eligible), competitive 1.000 / 0.306, combined 0.995 / 0.718.
  Per class at defaults, competitive recall is 0.19-0.21 for diff_phylum (the donor is absent,
  so its contigs have no competitor; DESIGN's intended hard case) and 0.87 for same_phylum at
  dose 10; combined reaches 0.93-1.00 for diff_phylum through GUNC and composition evidence; at
  same_phylum dose 30 every rule recovers only 0.26-0.28 (the two re-anchored chimeras).
  Criterion on the pilot: combined:021 (tax_max_frac 0.2, z 3; bp-precision 0.997, bp-recall
  0.718); all 80 eligible grid points qualify. Baseline flags at dose 0 under the defaults:
  literal only, 10 contigs (114.8 kb) of maxbin2.Bin.036 and 9 (47.8 kb) of metabat2.bin.004.
  Pre-cap bp-precision 0.37-0.45 shows how much the guards hold back. The numbers equal those of
  the 4:29 PM scoring of the same chimeras and are within 0.016 of the first pilot's (2:35 PM,
  pre-fix `contig_audit.py` 9f58b640..., minimal-prefix doses: bp-recall 0.495 / 0.322 / 0.722),
  whose dose > 0 sets differ; its six dose-0 chimeras, the only ones both runs share, differ in
  match counts, aligned fraction and reason text but in no decision. Not a basis for the
  default: the full run decides.

## Panel-arm pilot (correctness only)

Run 2026-12-03 (CST) on FM at 4 threads; outputs in `work/panel_pilot/` (logs in
`work/panel_pilot/logs/`; the fix round's reruns of refs, evidence, score and beside, 7:31-7:34
PM CST, in `*_fix.log`). Three sources, the first three of the full run's CRC32 order
(2509362.3, 1273541.6, 2268180.20), completeness 0.6, the three classes, doses 0, 0.10 and
0.30: 21 MAGs (18 planted, 3 dose-0, no shortfall; made 5:28 PM CST), 202 planted contigs per
regime. Correctness only: three sources, one completeness, two of the four doses. Evidence
and scores with `contig_audit.py` 822452ec... and `qc.py` 82ddffec... (the versions the
real-chimera pilot's evidence used).

* **Step 1** (5:42-5:43 PM CST): 33 queries (21 MAGs and 12 intact genomes: 3 sources, 9
  donors) in one skani call (no full index), 67 s, 162 CPU-s, 11.8 GB RSS (the one allowed
  search). Intact genomes and dose-0 MAGs have their own GTDB accession as best hit: 12/12 and
  3/3 (`run/step1_checks.json`).
* **Reference DNA** (5:45 PM CST): 21 panel genomes, 16 from `mag_validation/contigs`, 5
  fetched from BV-BRC into `run/ref_contigs/` (2.5 s, 0.3 GB). Fix round (7:32 PM CST): with
  the donor's species removed under `donor_absent` the panels need 26 genomes (19 from
  `mag_validation/contigs`, 5 from the store, 2 more fetched; 2.6 s, 0.3 GB).
* **GUNC, pooled** (5:43-6:01 PM CST): one `gunc run` on 3 pools (325 distinct contigs,
  6.81 Mbp, 7,216 genes) and 12 MAGs staged directly for the check (15.8 Mbp, 17,039 genes):
  Prodigal 41 s, DIAMOND 17 min 7 s, scoring 5 s; 18 min wall, 3,600 CPU-s, 8.7 GB max RSS
  (the one allowed GUNC run); re-scoring the 21 MAGs from the pools took about 8 s. Check,
  direct vs pooled, 12 MAGs: gene calls per contig, DIAMOND lines, contig-assignment and
  all-levels files identical 12/12; maxCSS rows equal in value 12/12 and in text 11/12 (the
  dose-0 MAG of 1273541.6 has CSS 0 at every level: `0.0` in the multi-genome table, `0` when
  scored alone); parsed `qc` views equal 12/12. GUNC fails 8 of the 18 planted MAGs (all six
  diff_phylum, CSS 0.63-1.00, and 2509362.3 same_family d10/d30, CSS 0.80/0.90) and passes the
  six same_genus MAGs and the three dose-0 MAGs.
* **Evidence** (fix round, 7:32-7:33 PM CST: `donor_absent` without the donor's species,
  dose-0 audits per class in every regime): 108 units (18 planted MAGs × 4 regimes + 3 dose-0
  MAGs × 3 classes × 4 regimes), 39 competitor and 11 own alignment groups, panels of 1-6
  genomes, 52 s wall, 147 CPU-s, 1.8 GB max RSS, no refusal; the 12 evidence files of the six
  dose-0 units of the old layout were removed. The 54 `donor_present` evidence tables are
  byte-identical to those of the first version (6:04-6:05 PM CST: 96 units, 72 s, 1.7 GB;
  redos from the PAF cache at 6:10 PM CST and, `--jobs 4 --threads 1`, at 6:25 PM CST wrote
  byte-identical evidence; `--jobs` > 1 has not run with new alignments). `donor_absent`
  removed the donor's accession alone (18 units per source regime) or 3, 4 or 22 accessions
  (3 units each); no `donor_overlap`; none of the 54 `donor_absent` panels holds a genome of
  the donor's species.
* **Scores** (fix round, 7:33 PM CST; 13.5 s, 0.4 GB). Pooled (dose > 0, three classes, 202
  planted contigs per regime) at the production defaults, bp-precision / bp-recall:

  | rule | include.donor_present | include.donor_absent | exclude.donor_present | exclude.donor_absent | all |
  |---|---|---|---|---|---|
  | literal | 1.000 / 0.779 | 1.000 / 0.779 | 0.697 / 0.243 | 0.743 / 0.421 | 0.898 / 0.555 |
  | competitive | 1.000 / 1.000 | 1.000 / 0.183 | 0.957 / 0.421 | 0.859 / 0.199 | 0.972 / 0.451 |
  | combined | 1.000 / 1.000 | 1.000 / 0.545 | 0.948 / 0.421 | 0.925 / 0.460 | 0.976 / 0.606 |

  The `donor_present` rows equal the first version's at all 83 grid points. Under `include` the
  source genome anchors every MAG (species tier; AF_query stratum >= 60 for all 18 dose > 0
  units) and no genuine contig is removed. Without the donor's species the planted contigs lose
  their nearest competitor: competitive bp-recall falls from 1.000 to 0.183 under `include`
  (diff_phylum 0.270, same_family 0.005, same_genus 0.272), while combined keeps diff_phylum at
  0.977 through GUNC and composition. Under `exclude.donor_present` the dose > 0 MAGs have genus
  (10) or species (5) anchors and 3 abstain; the donor's reference anchors 7 of the 18 (5
  re-anchored at dose 0.30, and 2509362.3 same_genus d10/d30, whose same-genus donor 1330700.6
  is the genus anchor already at dose 0). Under `exclude.donor_absent` no MAG anchors on the
  donor or re-anchors (genus 12, abstained 6), and same_genus has class bp-precision 0.000
  under every rule: none of its 46 planted contigs is removed (1273541.6's two same_genus MAGs
  abstain, the other four have genus-tier anchors) while genuine contigs are (74 kb under
  competitive and combined). Strata of the dose > 0 units, per donor regime: `include` 18 >= 60;
  `exclude` 6 >= 60, 6 30-60, 6 abstained. Removals differ between the donor regimes in 16
  (competitive), 12 (combined) and 0 (literal) of the 18 dose > 0 units under `include` and in
  13, 12 and 4 under `exclude` (dose-0 audits: 0 of 9 under `include`, 1-2 of 9 under
  `exclude`); the first version's donor regimes differed in 2 of 18. Dose-0 false removals: none
  under `include`; under `exclude`, over 9 audits each, literal 36 contigs (296.6 kb) with the
  donor present and 39 (330.0 kb) without, competitive and combined 7 (43.1 kb) and 6 (45.0 kb).
* **Beside the criterion** (fix round, 7:34 PM CST): `score_planted --scope sample
  --panel-summary` on the R2A_B_H2O pilot (`--allow-partial`: 18 of the sample's 60 chimeras
  have evidence; its chimera, cell, pooled and baseline tables are byte-identical to the first
  version's; `work/panel_pilot/beside_R2A_B_H2O/REPORT.md`) shows the panel arm for the pilot's
  criterion point combined:021 (all regimes 0.976 / 0.606; `exclude.donor_absent` 0.927 /
  0.460) and for each default.
* **Gate**: `gate_check stage` on the pilot (18 pairs, 3 dose-0 MAGs) took 0.6 s; a second
  call found the staging current (0.1 s); `gate` stops without CheckM2 reports. CheckM2 was not
  run (about 15 GB, above the pilot's 3 GB cap), so the gate itself is untested on real CheckM2
  output. The GUNC clause's inputs are ready: the 21 MAGs' GUNC views are current, and pass.GUNC
  goes False → True for 8 pairs and True → True for 10 (no True → False).
* **Thread cap**: the 2.5 s `refs` call (5:45 PM CST) and runs of the test suite overlapped the
  4-thread GUNC call (5:43-6:01 PM CST), so more than 4 threads were busy for part of it. The
  fix round's steps ran one at a time (refs with 4 workers, evidence with 4 minimap2 threads,
  score, beside); the full test suite after them (7:34-7:36 PM CST) averaged 4.6 busy cores,
  and was rerun pinned to 4 cores (`taskset -c 0-3`, 7:42-7:43 PM CST: 720 passed, 2 skipped,
  23 xfailed).

## Full run (not launched)

Commands (run from `~/Documents/prFBA`; each stage resumable; the orchestrator launches them):

```
mag_pipeline/validation/planted/run/launch_full.sh step1      # then, in order:
mag_pipeline/validation/planted/run/launch_full.sh chimeras
mag_pipeline/validation/planted/run/launch_full.sh search
mag_pipeline/validation/planted/run/launch_full.sh gunc
mag_pipeline/validation/planted/run/launch_full.sh evidence
mag_pipeline/validation/planted/run/launch_full.sh score
mag_pipeline/validation/planted/run/launch_full.sh scope      # after score: scope `sample`
mag_pipeline/validation/planted/run/launch_full.sh fidelity-genomes  # BV-BRC; fidelity reruns it
mag_pipeline/validation/planted/run/launch_full.sh fidelity   # after score: 2nd sample
mag_pipeline/validation/planted/run/launch_full.sh checkm2    # after score
mag_pipeline/validation/planted/run/launch_full.sh panel            # panel arm, independent
mag_pipeline/validation/planted/run/launch_full.sh panel-search     #   of the stages above;
mag_pipeline/validation/planted/run/launch_full.sh panel-gunc       #   in this order
mag_pipeline/validation/planted/run/launch_full.sh panel-refs
mag_pipeline/validation/planted/run/launch_full.sh panel-evidence
mag_pipeline/validation/planted/run/launch_full.sh panel-score
mag_pipeline/validation/planted/run/launch_full.sh gate             # after panel-gunc
mag_pipeline/validation/planted/run/launch_full.sh beside           # after score + panel-score
```

(`panel-all` runs the six panel stages in one unit.) `beside` re-runs the deciding
real-chimera score (scope `sample`, `PLANTED_SAMPLES`) with `--panel-summary`, into
`$PLANTED_WORK/panel/run/beside` by default (`BESIDE_OUT`), so the criterion report
shows the panel arm's precision for the chosen point and each default; it does not touch
the score stage's own output.

Each is a transient `systemd-run --user` unit (`-p LimitNOFILE=1048576`, `-p MemoryMax` at
least 2× the peak below, `nice -n 10`) running `run/full_run.sh <stage>` or
`run/panel_gate.sh <stage>`; heavy stages stop (exit 3) if `free -g` shows < 60 GB available
(evidence and scope: < 50 GB), at once or, with `NEED_FREE_WAIT_MIN` set (postmerge_chain.sh
sets it to its WAIT_MIN), after polling every `NEED_FREE_POLL_S` (60) s for up to that many
minutes. Resuming: `step1` keeps a sample's `sample_step1.json` only when
`run_planted.load_sample_step1` accepts it (derived in the canonical hit order) and derives it
again otherwise; `score` and the comparison of `scope` rewrite their outputs, and `fidelity`
redoes its mini runs on every run. A transient unit does not inherit the caller's environment,
so `launch_full.sh` passes the overrides that are set (`PLANTED_WORK`, `PLANTED_THREADS`
(default 16), `PLANTED_SAMPLES`, `FIDELITY_SAMPLE`, `SCOPE_SAMPLES`, `CHECKM2_PER_CELL`,
`NEED_FREE_WAIT_MIN`, `NEED_FREE_POLL_S`, `PANEL_SOURCES`
(default 24), `PANEL_COMPLETENESS` ("0.5 0.6 0.7"), `PANEL_DOSES` ("0.05 0.10 0.20 0.30"),
`PANEL_GUNC_MODE` (pooled; or direct), `PANEL_GUNC_CHECK` (12 MAGs run directly beside the
pools), `PANEL_GUNC_BATCH` (direct: 240 MAGs per GUNC call), `PANEL_JOBS` (4 alignment groups
at a time, `PLANTED_THREADS / PANEL_JOBS` threads each), `GATE_MAX_MAGS` (240), `BESIDE_OUT`)
with `--setenv`; `PLANTED_DRY_RUN=1` prints the command instead. Data gravity
keeps it on FM (rollout bins and depth tables, the 57 GB GTDB skani DB, the GUNC DB and the
reference cache are local).

Scale: 13 samples with ≥ 2 HQ bins (153 HQ bins), 336 pairs, 1,679 chimeras (6.44 Gbp; 15-295
chimeras per sample; 18 done in the pilot). Estimates from the pilot rates on a loaded FM, 16
threads:

| stage | runtime | peak RAM | disk |
|---|---|---|---|
| step1 (12 samples computed, R2A_B_H2O copied) | 0.5-1 h (skani ~1 min + build per sample; new BV-BRC DNA fetches add time) | ~12 GB (skani) | < 1 GB + reference cache |
| chimeras | 5-10 min | < 2 GB | 6.5 GB FASTA |
| search (~34 skani calls of ≤ 50 chimeras, `run_planted.MAX_SEARCH_QUERIES`) | 20-30 min (pilot: 6.7 thread-s per query + ~25 s marker load per call) | ~12-15 GB | ~0.2 GB |
| gunc (GUNC on HQ bins per sample, then re-scoring) | 1.5-2.5 h (5-13 min per sample; re-scoring ~15 min) | ~9-10 GB | ~3-5 GB |
| evidence | 1-3 h (pilot: new alignments for 12 chimeras in 20 s at 4 threads, 6 panel + 2 own groups, ~40 Mbp panels; larger samples have larger panels) | 2-8 GB | ~5 GB PAF cache |
| score | ~5-10 min (83 grid points) | 1-2 GB | < 0.5 GB |
| scope (scope `sample` on 1 sample + comparison) | 10-30 min (pilot: 69 s, 2.7 GB for 12 chimeras at 4 threads with 63-72-genome panels; R2_A_H2O has 145 chimeras) | 4-8 GB | ~1 GB |
| fidelity-genomes (source genomes of the fidelity mini runs: 16 for R2_A_H2O's 8 chimeras, 15 in the cache on 2026-12-04) | seconds when all are present; BV-BRC fetches for the rest | < 1 GB | ~0.7 MB per genome (`mag_pipeline/cache/genomes`) |
| fidelity (8 chimeras of R2_A_H2O, scope chimera then scope sample, then the gate; mini runs of 26 MAGs: its 27 step-1 bins minus recipient and donor, plus the chimera) | ~20 min (extrapolated from the pilot R2A_B_H2O, whose mini run held 27 MAGs: 6 chimeras in 3 min at scope chimera, 103 s per chimera at scope sample) | ~3 GB (pilot: 1.9 GB at scope chimera, 3.1 GB at scope sample) | ~0.5-1 GB |
| checkm2 (48 chimeras: before, after per setting, recipient; <= 288 genomes) | 20-40 min | ~15 GB | ~1 GB |
| panel arm and gate | see the next table | | |

Total about 6-10 h of wall time and ~20-25 GB under `work/` for the real-chimera arm.

**Panel arm, proposed size.** 24 sources (the first 24 GTDB-mapped panel genomes in CRC32
order; the pilot's three are the first three) × completeness 0.5, 0.6, 0.7 × (dose 0 + 3
classes × doses 0.05, 0.10, 0.20, 0.30) = 936 MAGs (864 planted, 72 dose-0; `panel_arm plan`:
no shortfall), 1.87 Gbp; every regime scores all 864 planted MAGs: 2,994 diff_phylum, 3,238
same_family and 2,491 same_genus planted contigs, at least 245 per class × dose and at least 69
per class × dose × completeness (the ≥ 20 rule is met in every class × regime cell, and in
every finer cell). 12 sources would already give ≥ 34 per finest cell (432 planted MAGs); 24
are proposed because a class × regime cell then rests on 24 independent source-donor pairs
per completeness: in the pilot the same_genus `exclude` cells rest on three sources, one of
which abstains (1273541.6) and one of which (2509362.3) has its same-genus donor as genus
anchor under `exclude.donor_present`. 40 sources: 1,439
planted MAGs (one shortfall), about 1.7× the cost. Audit units: 180 per source = 4,320
(48 planted MAG-regime units and 12 dose-0 audits, one per class and regime, per source and
completeness).

Estimates for 24 sources at 16 threads on FM, scaled from the panel-arm pilot (above):

| stage | size | runtime | peak RAM | disk |
|---|---|---|---|---|
| panel | 936 MAGs, 1.87 Gbp | 2-5 min (generating all 936 in memory takes 12 s) | < 1 GB | 1.9 GB |
| panel-search | 1,072 queries (936 MAGs, 136 intact sources and donors; 2.36 Gbp) in 22 skani calls of ≤ 50 (`run_planted.MAX_SEARCH_QUERIES`) | 20-30 min (pilot: 2.3 CPU-s per Mbp + ~25 s database load per call) | ~12 GB (skani) | 0.5 GB genome copies + 0.1 GB |
| panel-gunc, pooled | one `gunc run`: 24 pools (5,893 distinct contigs, 190 Mbp) + 12 MAGs directly (~25 Mbp); then 936 re-scorings | 0.5-1.5 h (pilot: 22.6 Mbp in 18 min at 4 threads, DIAMOND 95%; its scaling with size and threads is not measured) + ~6 min re-scoring | ~10-15 GB (pilot 8.7 GB at 4 threads) | 1-2 GB |
| panel-gunc, direct (`PANEL_GUNC_MODE=direct`) | 936 MAGs, 1.87 Gbp, 4 calls of ≤ 240 | 3-8 h | ~10-15 GB | ~5 GB |
| panel-refs | reference genomes not in `mag_validation/contigs` or the cache (pilot: 7 of 26) | 5-15 min (BV-BRC, 4 workers) | < 1 GB | ~0.5-1 GB |
| panel-evidence | 4,320 units, 4 jobs × 4 threads | 0.5-1 h (pilot: 0.48 s per unit at 4 threads, 108 units in 52 s; MAGs here are 1.5× larger) | 6-10 GB (MAG sequences in memory, 4 minimap2) | ~0.3 GB |
| panel-score | 4,320 units × 83 grid points (cells also per AF_query stratum; every key rebuilt first) | 10-20 min (pilot: 13.5 s for 108 units) | 1-3 GB | < 0.2 GB |
| gate | CheckM2 on 240 planted + their dose-0 MAGs (≤ 72) | 1-1.5 h (not measured: CheckM2 did not run in the pilot) | ~15 GB | ~1 GB |
| beside | the deciding score again | < 5 min | < 2 GB | < 0.1 GB |

Panel stages about 2-3.5 h with pooled GUNC (direct GUNC: 5-10 h), the gate 1-1.5 h more;
about 5-7 GB under `work/panel/` and `work/gate/`. The stages run one after another, so the
peak is that of one stage (skani ~12 GB, GUNC ~10-15 GB, CheckM2 ~15 GB).
