# mag_pipeline design (contracts v1, frozen 2026-12-03)

This document fixes the on-disk contracts, decision codes and pre-declared validation criteria of
the MAG refinement pipeline. Code must follow it; change it here first (with a dated note) when a
contract has to move. Times are US Central (CST).

## 1. What the pipeline does

| Step | User's step | Module | One line |
|---|---|---|---|
| 1 | synthetic probabilistic genome per MAG | `synth.py` | skani vs GTDB r226 → BV-BRC ids → ANI_KNOBS selection → `build_for_asv` |
| 2 | align each contig against the genome that represents it | `contig_audit.py` | minimap2 of every contig against a reference panel (the MAG's own references + competitors) |
| 3 | decide which contigs are contaminants | `contig_audit.py` | evidence table → rule → decision code per contig |
| 4 | rebuild the MAG, rerun step 1 | `refine.py` | prune flagged contigs, re-search and rebuild the changed MAGs |
| 5 | loop 2–4 until nothing is flagged; check QC improves | `refine.py`, `qc.py` | CheckM2 (all models) + GUNC each iteration, CheckM1 at start and end |
| 6 | recruit unbinned contigs and reads to the best MAG | `recruit.py` | `mag_read_lca` build/classify (CPU) against MAGs + grouped species references |
| 7 | own genomes for long-enough fragments | `fragments.py`, `validation/length_study/` | length study sets L*; fragments ≥ L* that resolve get their own genome |
| 8 | cluster the rest by top hits | `cluster.py` | top-hit vectors → spherical k-means (cosine) |
| 9 | one genome per cluster from its most conserved hits | `cluster.py` | consensus references by member support → `build_for_asv` |

Entry point: `~/Documents/py_venv/bin/python -m mag_pipeline <command>` from `prFBA/`. Every
stage module exposes `add_cli(subparsers)`; `__main__.py` discovers them.

## 2. Conventions

* **MAG id** `<sample>__<bin>` (e.g. `R2A_B_H2O__maxbin2.Bin.033`); FASTA `<mag>.fa`.
* **Contig name** `<mag>|<original contig id>` in every FASTA the pipeline writes
  (`common.contig_name/split_contig_name`; the original id is the source header's first word and
  may itself contain `|`). Unbinned contigs are `<sample>__unbinned|<original id>`. A contig
  recruited into a MAG in step 6 is renamed `<mag>|<original id>` and flagged `recruited` in
  membership tables.
  *Exception (2026-12-03):* the QC input FASTAs (`iter<k>/qc/input/<mag>.fa`,
  `final/qc/input/`, the CheckM1 copies) keep the original contig ids. CheckM2, GUNC and CheckM1
  then see the same names as the rollout's own QC, and the audit joins GUNC's per-contig output
  on the original id, which is unique within a sample.
* **Reference contig** `<bvbrc genome id>|<accession>` (`cache/ref_contigs/<gid>.fna`, sidecar
  `<gid>.json` with n_contigs, bp, sha256, fetch time).
* **Run directory** `mag_pipeline/runs/<run_id>/` (gitignored):

```
run.json                 inputs (paths + stamps), settings, code provenance
refine_state.json        the refine loop's state and its settings (rule, parameter and gate
                         overrides, max_iter, GUNC on/off); run.json `settings` stays as init
                         wrote it (2026-12-03)
iter<k>/bins/<mag>.fa     every MAG as it stands at iteration k (unchanged MAGs hard-linked)
iter<k>/membership.tsv    mag, contig, original_contig, length
iter<k>/skani/            step-1 search of the MAGs (re)searched in k (fresh dir, never --resume):
                          up to 50 MAGs in one mag_skani_hits call in the dir itself, more in
                          calls of at most 50 in c000/, c001/, …; the top-level
                          mag_top<topk>_skani_hits.gtdb_r226.json holds every record in the
                          canonical hit order, skani_calls.json lists the calls (section 3,
                          item 1; 2026-12-03)
iter<k>/hits_mapped.json  {mag: skani record with BV-BRC ids} (all MAGs; carried ones copied)
iter<k>/selection.json    {mag: select_representatives record} (all MAGs)
iter<k>/synth/            build_for_asv outputs of the (re)built MAGs; manifest.json covers all
iter<k>/step1.json        what step 1 did, with its code provenance and input stamps (below)
iter<k>/qc/               qc.py outputs for the MAGs changed in k (all MAGs at k = 0): input/,
                          checkm2/, gunc/, (checkm1/) and qc.tsv. Each tool dir holds
                          qc_input_stamp.json, written once the tool finished: the staged MAG
                          list and the sha256 of each staged file (section 5.3; 2026-12-03)
iter<k>/audit/            contig_audit.py outputs (section 4)
iter<k>/refine.json       the step-4/5 decision for iteration k (section 5)
final/                    the accepted MAGs, their synthetic genomes, summaries (section 5.5)
recruit/                  step 6 (section 7)
fragments/                step 7 (section 8)
clusters/                 steps 8–9 (section 9)
```

* **Initialisation** (`runs.init_run`; the `init` command, whose `--force` and `--reset` are
  `force=True` and `reset=True`; 2026-12-03). `init` refuses, before anything changes:
  1. an existing `run.json` without `--force`. The message names the remedy that fits the run
     dir (`runs.py`, 2026-12-04): `init --force`; `init --force --reset` when it holds a loop's
     state (item 3); a new run dir or `clone-run`, with no init command, when it holds outputs
     of the later stages (item 2), whether or not it also holds a loop's state;
  2. the outputs of the stages after the loop: `recruit/`, `fragments/`, `clusters/`, or a
     `pipeline.json` that records a stage other than init as done (an unreadable one counts
     too). This refusal (FileExistsError) applies with or without `--force` or `--reset`; the
     remedy is a new run dir or `clone-run`;
  3. a refine loop's state (`refine_state.json`, `iter<k>` with k ≥ 1, `final/`) without
     `--reset`. The message names the leftovers and offers a new run dir, `clone-run`, or the
     command that fits the run dir, with its `runs.init_run(...)` form: `init --force --reset`
     when `run.json` exists, `init --reset` when it does not;
  4. a `bins_src` that staging refuses (missing, no FASTAs, two FASTAs that map to one MAG id),
     or that lies in what the call deletes: a leftover, or the iter0 it replaces (ValueError).

  * `--reset` deletes exactly the loop-state leftovers (a symlinked one is unlinked and its
    target left alone) and replaces iter0, also without `--force` when there is no
    `run.json`. It does not lift the `run.json` check: re-initialising a run dir that holds
    `run.json` and a loop's state is `init --force --reset`. `logs/` and every other file stay.
  * `--force` and `--reset` replace an existing iter0 whole, its `qc/` and `audit/` records
    included. Unless an existing iter0 is staged in place (below), the new iter0 (bins and
    `membership.tsv`) is staged in a hidden sibling, `.iter0.new.<pid>`, and `run.json`'s
    record is built before anything is deleted, so a failed staging (a duplicate contig, an
    I/O error, an interrupt) changes nothing. Then the leftovers are deleted,
    `refine_state.json` last; the old iter0 is moved to `.iter0.old.<pid>`, `run.json` is
    written, the new iter0 is moved in and the old one removed. An error before `run.json` is
    written moves the old iter0 back.
  * Without `--force` or `--reset`, an existing iter0 (no `run.json`, no loop state) is staged
    in place, as before, and keeps its other files (step-1, `qc/` and `audit/` records). The
    next refine may reuse them (its step-1 phase checks only the MAG names) or refuse them
    (`qc.run_qc`, section 5.1); use `--reset` when they belong to other bins.
  * *Decisions (orchestrator, 2026-12-03, about 10:35 PM CST; accepted as built):* a reset
    refuses, and does not delete, the later stages' outputs (deleting them would need the
    driver, which plans from `pipeline.json` before it spawns init); that refusal applies to
    every init; a reset replaces iter0 also without `--force` when no `run.json` exists.
    Known residual: a SIGKILL can leave `.iter0.new.<pid>` or `.iter0.old.<pid>`, which are
    neither loop state nor iter0. A later init with the same pid removes the first when it
    stages a new iter0, and the second only when it replaces an existing iter0; nothing else
    sweeps them. A kill between the two moves leaves no iter0, and refine then fails.
* **Caches** `mag_pipeline/cache/genomes/<gid>.json` (source genome dicts; a symlink when the
  genome is already in prFBA's shared `bvbrc_cache`, which is read-only here) and
  `cache/ref_contigs/`. Both are shared by all runs and written atomically.
* **Writes** go through `common.atomic_open/write_json/write_tsv/write_fasta`, which refuse any
  path under `rollout/` (incl. `qc/new/`, `mags_kept/`), `prFBA/bvbrc_cache/`,
  `salterns/reassembly_2026/` or `unassembled_nt_lca/` (`common.check_writable`).
  *2026-12-03:*
  * `check_writable(path, in_place=False)` judges a write by `common.physical_path(path)`: the
    parent directory resolved as the OS resolves it (symlinks first, then `..`), with the name
    kept. An atomic writer (a temp file, then `os.replace`) replaces a symlink at the name, so
    the link is judged where it lives. An in-place writer (append, or a copy or write onto the
    name) passes `in_place=True` and is refused when the name is a symlink.
  * `atomic_open` checks the target, and its temp name in place, before it creates the
    directory. `common.run` appends its log with `in_place=True` and `O_NOFOLLOW`. Deletions of
    outputs and leftovers in `runs` and `qc` (`runs._remove`, `qc._remove_output`) go through
    `check_writable` and unlink a symlink, never its target; the temp names a call created
    itself (the staging dir, a carry tmp, CheckM2's and CheckM1's `/tmp/ro_<hex>` dirs,
    GUNC's `<out>/tmp`) are removed directly; so is a carry tmp that a crashed carry of the
    same pid left, after `check_writable` of its destination.
  * In-place writers elsewhere (2026-12-04): `pipeline.run_stage` checks its append-mode stage
    log with `in_place=True` before it creates `logs/`, and `fragments._append_progress` checks
    its progress log the same way (tests in test_pipeline.py and test_fragments.py). Still
    open, among others: `fragsearch`'s append-mode log, left unedited on purpose (fragsearch.py's
    sha256 is bound into the cluster rule's calibration and tuning record,
    `cluster.fragsearch_sha256`); `cluster`'s append-mode tool log (`_run_measured`) and build
    progress log (`_append_build_progress`), checked without `in_place=True`;
    `refine.checkm1_fixed`'s `bins/` links or copies and `rmtree`s (no `check_writable`);
    cluster_sim's `sim.py` copies and `prereg.py`'s two appended logs
    (`PREREGISTRATION_HISTORY.jsonl`, `VERDICTS.jsonl`; frozen for the tuning study); and, in
    the planted benchmark's work dir, `plib.copy2` and `gunc_rescore.py`'s GUNC table.
* **TSV cells**: `None` → empty; booleans → `1`/`0`; floats rounded to 6 digits; lists joined
  with `;`. Every TSV named below has the column order given here, no extra columns.
  `common.read_tsv` reads cells verbatim (`csv.QUOTE_NONE`), the mirror of `write_tsv`
  (2026-12-03).
* **FASTA and staging** (2026-12-03): a header's first word (the contig id) ends at any
  whitespace, a tab included, and sequence lines lose all whitespace (`common.read_fasta`).
  `runs.stage_bins` refuses two source FASTAs that map to one MAG id (`b1.fa` and `b1.fna`, or
  `b1.fa` and `b1.fa.gz`) instead of letting the second overwrite the first.
  `runs.carry_forward` replaces each destination atomically (a link or copy to a temp name,
  then `os.replace`): a failure leaves the previous file, and a symlink there is replaced,
  never written through.
* **Logging** `[magp <CST time> <stage>]` on stderr; long jobs run as `systemd-run --user`
  units with `-p LimitNOFILE=1048576` and `--nice`. Every `common.log` call in the package
  passes a stage (192 calls, checked 2026-12-04). `common.run`'s `run: ...` line carries the
  caller's `stage` (default `run`; no caller passes one yet), the reference loaders log as
  `refs`, and init logs `reset <run_dir>: deleted <leftovers>` (stage `init`) when a reset
  deletes loop state (2026-12-03).
* **Provenance**: every stage summary JSON carries `common.code_provenance()` (git head, dirty
  flag, sha256 of every package module and the prFBA modules it imports) and input stamps.
  *2026-12-03:*
  * `code_provenance()` records `files` (the package's modules and the prFBA modules it
    imports, `pfunc_estimator.py` included) and `external_modules`: `{module: {path, sha256}}`
    for modules outside prFBA that those import. Today that is `bvbrc_to_kbase_genome` from
    `~/Documents/codiffusion_bioreactor`, imported by `build_synthetic_genomes`. The path is
    the file the process imported, else the expected one (`MAGP_KB_CONVERTER` overrides it),
    and sha256 is `missing` when there is no file. External modules carry no git status and do
    not set `dirty`.
  * `run.json` `input_stamps` (`runs._stamp`): a file has `common.file_stamp` (size and mtime
    only above 500 MB). A directory keeps `{path, n_files, files: {name: sha256}}` for its
    top-level bin FASTAs and adds `other_files` (`{relative path: {size, mtime_ns, sha256}}`
    for every other regular file at most 2 levels down; symlinked directories are not entered;
    sha256 null above 256 MB), `n_other_files` and `truncated` (the walk stops after 20,000
    files). So a depth directory's `<lib>.d1000.txt` and the baseline QC's `checkm1/qa.tsv`
    are stamped.
  * `iter<k>/step1.json` carries `code` and the `input_stamps` of the files the iteration read:
    `bins` (`common.file_stamp` of each bin FASTA it searched; a carried MAG is stamped in the
    iteration that searched it), `acc_map` (the GTDB → BV-BRC accession map) and
    `gtdb_taxonomy` (the two GTDB r226 taxonomy files). `acc_map` and `gtdb_taxonomy` are None
    when the iteration searched no MAG. The GB-scale skani database is not hashed; the
    manifest's `_meta.db` names it. `refs.acc_map` is cached per process, so the stamp is of
    the file on disk when `step1.json` is written.
  * `final/manifest.json` `_meta` carries `code`: the code that wrote final/.
  * `audit/audit.json` carries `input_stamps` (section 4.3), with whether each PAF was reused
    (section 4.2).

## 3. Step 1: synthetic genome (`synth.py`; implemented)

1. `mag_skani_hits.py search` of the iteration's (re)searched MAGs vs GTDB r226
   (`--topk 100 --min-af-search 0`), into a fresh `iter<k>/skani/`.
   *Calls and hit order (2026-12-03, `synth.skani_search`; section 6, skani mode):*
   * *Decision (orchestrator, 2026-12-03, about 10:35 PM CST):* production step 1 searches in
     calls of at most 50 MAGs and merges their hits in the canonical order, as below.
   * The search runs in calls of at most 50 MAGs (`synth.SKANI_MAX_QUERIES`): above 50 query
     files skani 0.3.2 builds its full marker index, which also changes very-low-AF hits
     (section 6).
   * Up to 50 MAGs run as one call in `skani/` itself, as before. More run as calls in
     `skani/c000/`, `c001/`, … with the MAGs in sorted order. Each call dir holds its `query/`
     links, `search.log` and mag_skani_hits' outputs.
   * A call fails (RuntimeError) when one of its `*.log` files holds skani's full-index line
     (`Full index option detected`, `synth.SKANI_FULL_INDEX_MARK`).
   * The records are merged into `skani/mag_top<topk>_skani_hits.gtdb_r226.json`, keyed in
     sorted MAG order, with their hits in the canonical order (−ANI, −AF_query, −AF_ref, genome
     id; `synth.canonical_record`) and ranks renumbered from 1. For one call this replaces
     mag_skani_hits' own JSON there. `skani/skani_calls.json` lists the calls (dir, n_queries,
     mags), the chunk size and the hit order.
   * mag_skani_hits sorts hits by ANI alone, and skani lists exact-ANI ties in a run-dependent
     order, so only the order within exact-ANI ties and the ranks change. The record's best hit
     (the first AF-passing hit, else the first hit) is re-derived in that order: `best_ref` can
     name another genome of the tie, while `best_ani`, `af_pass` and `best_identity` stay.
   * Selection takes the exact-tie union, so it does not depend on this order.
     `contig_audit.build_panel`'s pick among equal-identity hit-list competitors of one genus
     does (a stable sort by identity); the canonical order makes it reproducible.
   * MAGs missing from `iter<k>/bins` are refused before anything is created. Each call's side
     outputs (raw TSV, summary CSV, run_stats, query list) stay as mag_skani_hits wrote them, in
     skani's order; nothing in mag_pipeline reads them.
   * A step 1 that died between calls leaves a partial `skani/`. A direct rerun refuses it (the
     dir is not empty); refine's step-1 phase removes it and searches again.
2. **Translation** (`refs.translate_hits`): each hit's GCA/GCF accession → BV-BRC genome id via
   `reference_maps/gtdb_r226_acc_to_bvbrc.tsv.gz`; `taxon_id` = `gtdb_ncbi_taxid`. Ids not
   matching `^\d+\.\d+$` are dropped to `unmapped_hits` (with match_type); `best_identity` is
   recomputed over the kept hits with mag_skani_hits' AF-aware rule (AF_query ≥ 15%); flag
   `best_hit_unmapped` when the search's best exceeded the kept best by > 0.005.
   *2026-12-03:*
   * The gap is rounded to 6 decimals first: `round(best_identity_search − best_identity, 6) >
     refs.TIE_BAND` (0.005). Identities have 4 decimals, so a gap of exactly 0.005 is a tie (in
     floats, 0.9583 − 0.9533 = 0.0050000000000000044). The flag is also set when the search had
     an AF-passing best hit and no kept hit passes (`best_identity` None).
   * Step 7 flags its E2 fragments with the same band, rounded the same way: `fragments.TIE_BAND`
     is `refs.TIE_BAND` (`fragments.select_e2`).
   * `unmapped_hits` entries carry `match_type` (the map's match_type, or `not_in_map`). The
     former key `reason` is still written with the same value. `fragments.translate_skani`
     reads `match_type` and falls back to `reason` for older records, so the alias can go
     (open; `refs.py`).
3. **Majority-aware anchor** (added 2026-12-03 after the pilot): before selection, hits whose
   AF_query is below max(15, `anchor_af_rel` × the largest AF_query among hits ≥ 83% ANI) are
   set aside (`anchor_af_rel` = 0.5, a MAG-only knob). The selector's highest-ANI rule otherwise
   anchors a contaminated MAG on its minority organism: in the pilot, maxbin2.Bin.054_sub
   picked a 98.0% ANI reference covering 23% of the MAG over a 97.4% one covering 68%, and
   maxbin2.Bin.072_sub a 96.0%/20% one over 95.9%/74%. The set-aside hits stay in
   `hits_mapped.json` (competitor candidates); the selection record gains
   `anchor_af_threshold`, `n_minority_hits`, `minority_best`, `minority_anchor_avoided`.
4. **Selection**: `select_representatives(rec, knobs=ANI_KNOBS)` (cov_min 0.15, tiers
   0.95/0.85/0.83, exact-tie union, species dedup). The builders' `--hits` path is never used
   (it re-selects with the 16S DEFAULT_KNOBS). `--knob NAME=VALUE` overrides are off by default
   and recorded (`knob_overrides`).
5. **Build**: `build_for_asv(mag, rec, builder="fast", pfunc=None)` in `iter<k>/synth/`
   (cwd switch scoped by a context manager). Source genomes are BV-BRC PATRIC features only.
6. **Probabilities**: k/n over the n selected references. Against GTDB species representatives
   n = 1 for every pilot MAG, so every feature has p = 1.0. E3 is not applied (needs n ≥ 2 and is
   16S-calibrated). This is reported, not hidden: a MAG's "probabilistic" genome is its closest
   reference's PATRIC annotation unless a wider selection is requested.
7. **Reference DNA**: the selected references' contigs are fetched into the reference store.
   They are the genome's nucleotide stand-in in steps 2, 6 and 9 (whole contigs, intergenic
   regions included).
   *Gene DNA (since 2026-12-10).* Andrew asked on 2026-12-10, about 9:50 PM CST: "yes, add DNA to
   all generated probabilistic genomes".
   - `synth.build`, which builds the step-1 MAG genomes and the step-7 fragment genomes, fetches
     every source missing from the shared store first (`gene_seqs.ensure`, `common.GENE_SEQS_STORE`,
     /mnt/hot/mag_gene_seqs).
   - It then builds under `gene_seqs.patch`, so each feature carries its source gene's DNA and
     protein.
   - Functions, aliases and k/n are unchanged, as checked on all 909 built MAG genomes in
     `analysis/gene_dna`.
   - The entry's `gene_dna` records per-source counts, sources still missing, and the object's
     coverage.
   - Step 7's build key includes it, so earlier fragment genomes are built again with DNA.
   - Genomes built before this change resolve to their verified DNA versions (`common.GENE_DNA_REBUILDS`)
     in `cluster_pool`. final/ is never rewritten.
8. **Carry-forward**: in iteration k > 0 only changed MAGs are searched and built; the others'
   records are copied from k−1 with `carried_from`.

Manifest entries add `genome_path`, `provenance_path`, `genome_object_path` (absolute),
`own_refs` and `ref_contigs`. Abstained MAGs (`tier` below, no reference ≥ 83% ANI with
AF ≥ 15%) have `{"status": "abstained"}`.

## 4. Steps 2–3: contig audit (`contig_audit.py`)

### 4.1 Reference panel (per iteration)

`audit/panel.tsv` columns: `gid, role, owner_mags, gtdb_accession, gtdb_lineage, bp, n_contigs`.

* `own`: every built MAG's selected references.
* `competitor`: for each MAG (built or abstained), from its translated hit list (all hits,
  including those set aside by the majority-aware anchor rule), the best hit of each GTDB genus
  other than the MAG's anchor genus, plus the best hit of the anchor's genus other than the
  anchor's species, with AF_query ≥ 1%, up to 8 genera per MAG (`--comp-genera`,
  `--comp-af-min`, or `--param`; section 4.4); plus every other MAG's own references (a
  contig of MAG B's organism sitting in MAG A is placed on B's reference).
* A reference can be `own` for one MAG and `competitor` for another; `role` is per
  (gid, MAG) in the evidence, the panel row lists all owners.

### 4.2 Alignment

`minimap2 -c -x asm20 --secondary=yes -N 50 -p 0.5 -t T panel.fna contigs.fa` over the contigs of
the MAGs audited in this iteration (`audit/contigs_vs_panel.paf.gz`). Per (contig, genome): the
union of aligned query intervals over all blocks (`aln_frac` = union bp / contig length), the
matches-weighted identity (`sum matches / sum block length`, PAF columns 10/11), and
`matches` = matching bases after greedily removing query-overlapping blocks (best block first).

*2026-12-03 notes.* (1) Block rule as implemented (`contig_audit.parse_paf`): blocks are taken
best first by matches; a block is dropped when it overlaps the union of the blocks already kept
by more than 10% of its own span (the tolerance keeps the few shared bases of split alignments);
a kept block counts only its matches on its uncovered part (`matches × uncovered / span`), so
`matches` never exceeds the contig length; identity is over the kept blocks; `aln_frac` is the
union over all blocks, dropped ones included. Until 2026-12-03 `aln_frac` was the union of the
kept blocks only, the overlap was a sum of pairwise overlaps (double-counting where kept blocks
overlap each other), and kept blocks counted all their matches; on the pilot's iteration 0 this
changed one decision. (2) The panel alignment gives only the competitor (`comp_*`) evidence. The
own (`own_*`) evidence comes from a second alignment per MAG against its own references alone
(`audit/own/<mag>.paf.gz`, same preset and arguments, `-t min(T, 8)`), so a better competitor
never suppresses the own alignment through minimap2's secondary-alignment cut.

*PAF reuse (2026-12-03).* `contig_audit._minimap2` reuses an existing PAF when its
`<paf>.key.json` equals the call's key: the target gids, the query's sha256, the preset and
`mm_args`. The key holds no reference content, so a reference FASTA that changed after the PAF
was written would not force a realignment. `audit.json` records every PAF it parsed under
`input_stamps.alignments[<paf>]`: whether it was reused, and stamps of the PAF and its key
(section 4.3), so such drift can be detected later.
* *Decision (orchestrator, 2026-12-03, about 10:35 PM CST):* the key stays without the
  references' sha256, so existing runs are not realigned. The references are BV-BRC genome
  ids whose contig FASTAs `refs.ensure_ref_contigs` writes atomically (`common.write_fasta`)
  and never rewrites once present.
* On the pilot the gap is latent: in all 20 audits of the four runs, no panel FASTA
  (`cache/ref_contigs/<gid>.fna`) is newer than a PAF of its audit (checked 2026-12-04; the
  `.v2` runs' iteration-0 PAFs are hard links of the 1:18 PM CST ones). No stored `audit.json`
  has `input_stamps` (all 20 predate the merge), so the reuse record starts with audits written
  by the merged code.

### 4.3 Evidence table (frozen): `audit/contig_evidence.tsv`

One row per (MAG, contig) audited in the iteration:

```
iteration mag contig length mag_status anchor_gid anchor_genus
own_gid own_aln_frac own_identity own_matches
comp_gid comp_role comp_owner comp_shared_rank comp_aln_frac comp_identity comp_matches
delta_identity delta_matches_frac
gc gc_z tnf_dist tnf_z
cov_own cov_logratio cov_z cov_profile_z
gunc_level gunc_mag_pass gunc_n_genes gunc_contig_clade gunc_mag_clade gunc_clade_source
gunc_frac_mag_clade gunc_frac_contig_clade
evidence decision rule reason
```

* `mag_status`: `built` or `abstained` (step 1). `anchor_*`: the MAG's first selected reference.
* `own_*`: best own reference (empty for abstained MAGs). `comp_*`: best non-own panel genome by
  `matches`; `comp_role` `other_mag_ref` | `hitlist` | `panel` (entered the panel through
  another MAG's hit list); `comp_owner` the MAG(s) whose own reference it is, if any; `comp_shared_rank` the deepest GTDB rank shared by comp and anchor (`species` …
  `domain`; `none` when both lineages are known but share no rank, e.g. an archaeal competitor
  of a bacterial anchor; empty when either lineage is unknown). *2026-12-03: `none` added; until
  then a cross-domain competitor was written as empty and the no-own branch below treated it as
  same-family: on the pilot's iteration 0, 4 contigs of Bin.020 and Bin.066_sub placed on archaea were kept; 34 of the 37 cross-domain contigs are removed now.*
* `delta_identity` = comp_identity − own_identity (own_identity 0 when unaligned);
  `delta_matches_frac` = (comp_matches − own_matches) / length.
* Composition: `gc` and `gc_z` (robust z against the MAG's contigs: median, 1.4826·MAD) for
  every contig; for contigs ≥ 2,500 bp, `tnf_dist`, the distance of the contig's 136-dim
  canonical tetranucleotide profile (CLR) to the MAG's coordinate-wise median profile, and
  `tnf_z`, the robust z of that distance among the MAG's contigs.
* Coverage (when the run has depth tables; contigs ≥ 1 kb): `cov_own` depth in the sample's own
  library; `cov_logratio` log2(cov_own / MAG median); `cov_z` robust z of log cov_own;
  `cov_profile_z` robust z, among the MAG's contigs, of the RMS log2 ratio between the contig's
  depth and the MAG's median depth over the libraries where the MAG is covered (median ≥ 1×).
  (Changed 2026-12-03 from a Pearson r across all libraries: on the pilot every water contig
  correlated at r ≈ 1 because the water/sediment contrast dominates the profile.)
* GUNC (when `iter<k>/qc/gunc` has `--contig_taxonomy_output`; GUNC 1.1.1 writes
  `gunc_output/<mag>.contig_assignments.tsv` with columns contig, tax_level, assignment,
  count_of_genes_assigned): `gunc_level` the MAG's maxCSS level and `gunc_mag_pass` its
  `pass.GUNC`; genes on the contig assigned at that level (`gunc_n_genes`), the contig's
  plurality clade, the MAG's clade and the contig's fraction of genes in the MAG's clade. The
  MAG's clade is anchor-consistent: the plurality clade of the genes on contigs placed on the
  MAG's own reference (`own_aln_frac ≥ 0.10`, ≥ 3 genes; `gunc_clade_source` = `own_contigs`),
  else the plurality of all its genes (`gene_majority`).
* `evidence`: `;`-joined channels that fired (`own`, `comp`, `tax`, `comp_cov`), for audit.
* `decision`, `rule`, `reason`: section 4.4.

Companion outputs: `audit/mag_summary.tsv` (one row per audited MAG:
`iteration mag mag_status n_contigs bp own_explained_frac median_own_identity n_flagged bp_flagged n_removed bp_removed frac_bp_removed guard status`;
`own_explained_frac` = share of the MAG's bp in contigs with `own_aln_frac` ≥ 0.10. A built MAG
whose own reference explains < 50% of its bp and less than either the best single competitor
or the unexplained remainder (contigs with neither own nor competitor placement) gets status
`MINORITY_ANCHOR`: its anchor is not the plurality organism, so it is reported, its synthetic
genome is flagged, and it is not pruned. Pilot case: metabat2.bin.023_sub, whose 98.1% ANI
anchor explains 40% of the MAG while 58% matches nothing and looks the same by composition and
coverage)
and `audit/audit.json` (settings, rule parameters, panel stats, provenance).
*2026-12-03:* "its synthetic genome is flagged" is done in final/ (section 5.5): the
`final/selection.json` and `final/manifest.json` entries of MAGs whose final status is
`MINORITY_ANCHOR` or `IDENTITY_CONFLICT` carry `audit_status` and the flag
`audit_status:<status>`. `audit.json` carries `audit_version` (`contig_audit.AUDIT_VERSION`) and
`input_stamps` of the files the audit reads, all but the reference sidecars (below):
* `run` (run.json), `selection` and `hits_mapped` (the iteration's step-1 records), `bins` (the
  audited MAGs' FASTAs), `depth` (the depth tables by library, `<lib>.d1000.txt`), `gunc` (the
  GUNC files read: the maxCSS table and the per-contig assignments) and `ref_contigs` (the
  panel's reference DNA by gid);
* `alignments`: for each PAF parsed (`contigs_vs_panel.paf.gz`, `own/<mag>.paf.gz`), whether it
  was reused from an earlier run (section 4.2), with stamps of the PAF and of its key file.

Stamps hold sha256 up to 256 MiB, only size and mtime above (`contig_audit.input_stamp`). The
audit's own intermediates (`audited_contigs.fa`, `panel.fna`, `own/<mag>.refs.fna`) and the
reference sidecars `<gid>.json` are not stamped.

### 4.4 Decisions

Decision codes (frozen):

| code | meaning |
|---|---|
| `KEEP_OWN` | own reference explains the contig as well as any competitor |
| `KEEP_NO_EVIDENCE` | no positive foreign evidence (an unaligned contig stays) |
| `KEEP_AMBIGUOUS` | foreign and own evidence within the margins |
| `KEEP_SHORT` | shorter than `min_len` (1,000 bp), checked before any channel (see the note below the rules) |
| `KEEP_CAPPED` | flagged, but the per-iteration removal cap was reached (re-audited next iteration) |
| `KEEP_GUARD` | flagged, but the MAG tripped the majority guard (section 4.5) |
| `REMOVE_COMPETITOR` | positive nucleotide placement on a competitor (rule `competitive`) |
| `REMOVE_TAXONOMY` | protein-level (GUNC) clade disagrees with the MAG's clade, no own support |
| `REMOVE_COMP_COV` | composition and coverage both outlying, no own support (rule `combined` only) |
| `REMOVE_UNALIGNED` | own aligned fraction < 0.10 (rule `literal`, a baseline only) |

Rules are pure functions of the evidence table plus a parameter JSON (`contig_audit.RULES`),
so W3 can replay any rule on a stored table without realigning:

* `literal` (the user's literal reading; baseline, never the default): `REMOVE_UNALIGNED` if
  `own_aln_frac < 0.10`.
* `competitive`, `REMOVE_COMPETITOR` in two branches (positive evidence only):
  * contig aligned to its own reference (`own_aln_frac ≥ 0.10`): `comp_aln_frac ≥ 0.30` and
    `delta_identity ≥ 0.03` and `delta_matches_frac ≥ 0.10`;
  * contig with no own alignment (`own_aln_frac < 0.10`): `comp_aln_frac ≥ 0.30` and either the
    competitor lies outside the anchor's family (`comp_shared_rank` not species/genus/family,
    `none` included; an empty rank, i.e. an unknown lineage, is not outside)
    or `comp_identity ≥ median_own_identity − 0.02` (the MAG's median own identity over its
    own-aligned contigs). A same-family competitor at ~80–90% identity is not evidence: the
    MAG's own novel genes align to relatives at that level too.
  * abstained MAGs (no own reference): `comp_identity ≥ 0.95` and `comp_aln_frac ≥ 0.50`.
* `combined`: `competitive` ∪ `REMOVE_TAXONOMY` (the MAG fails GUNC, ≥ 3 GUNC genes,
  `gunc_frac_mag_clade ≤ 1/3`, the contig's own plurality clade differs from the MAG's and holds
  ≥ 1/2 of its genes (`gunc_frac_contig_clade`; positive evidence of a coherent alternative, not
  the scatter a novel lineage shows across reference clades), `own_aln_frac < 0.10`; in a MAG that passes GUNC a discordant
  contig is more likely a novel gene or a mis-annotation than a contaminant) ∪ `REMOVE_COMP_COV` (`tnf_z ≥ 3`, one-sided since 2026-12-03 because `tnf_z` is the z of a distance to the MAG's TNF centroid (no pilot row had `tnf_z ≤ −3`), and (`|cov_z| ≥ 3` or
  `cov_profile_z ≥ 3`), length ≥ 2,500, `own_aln_frac < 0.10`).
* A competitor of the anchor's own GTDB species (`comp_shared_rank` = species) is never
  contamination evidence (strain-level difference): `KEEP_AMBIGUOUS`.
* `KEEP_OWN` overrides every remove when `own_aln_frac ≥ 0.50` and
  `own_identity ≥ comp_identity − 0.01`.
* *Short contigs (2026-12-03, records the code as built):* `min_len` = 1,000 bp
  (`DEFAULT_PARAMS`) is checked first, under every rule but `literal`. A contig below it is
  `KEEP_SHORT` before any channel is evaluated. The composition-coverage channel has its own,
  higher minimum (`min_len_comp_cov` = 2,500 bp). A contig between the two minimums for which only
  that channel would fire is not flagged; it gets the decision of the other channels, usually
  `KEEP_NO_EVIDENCE`.

The numbers above are starting values. The default rule and its parameters are chosen by the
planted-contaminant benchmark (section 6) under the pre-declared criterion there, then frozen
in `contig_audit.DEFAULT_RULE` with a note in this file.

*Parameters on the command line (2026-12-03).*
* `audit` takes `--comp-genera N` and `--comp-af-min PCT` (shortcuts for `comp_genera` and
  `comp_af_min`, section 4.1), `--param KEY=VALUE` (repeatable) and `--params-json FILE`.
  Precedence: the shortcuts override `--param` (the last of a key wins), which overrides
  `--params-json` (`contig_audit._cli_params` applies them in the reverse order).
* `--params-json` takes a JSON object of `DEFAULT_PARAMS` keys, or any JSON whose `params` value
  is one: a stored `audit.json`, or a replay's `<out>.json`, whose non-null `evidence_params`
  are merged back. Only the parameters are taken; the rule comes from `--rule`.
* `replay` takes `--param` and `--params-json` too, for decision parameters only. `replay
  --param` refuses the evidence-only parameters (`comp_genera`, `comp_af_min`, `preset`,
  `mm_args`, `informative_depth`; `contig_audit.EVIDENCE_ONLY_PARAMS`), which no rule reads.
  Given in `--params-json`, they are recorded in `<out>.json`, not applied.
* `refine --param` is validated the same way (`contig_audit.parse_params`; section 5.1).

*Validation (2026-12-03; `contig_audit.check_params`):*
* An unknown key is refused.
* Each value is coerced to the type of its `DEFAULT_PARAMS` default.
* A list parameter (`mm_args`) takes a shell-quoted string (`shlex.split`) or, when it starts
  with `[`, a JSON list of strings.
* An int parameter must be integral and ≥ 0 (counts and lengths): `1e5` is accepted for
  `floor_bp`, and `3.0` is read as 3.
* A float parameter must be finite: NaN and inf are refused. Booleans are refused for numbers.
* A string parameter (`preset`) must be one non-empty word.
* There are no other range checks: `guard_frac` 2.0 switches the majority guard off, and
  `cap_frac` 1.0 the cap (section 4.5).
* Validation runs at the command-line boundaries only: `audit --param/--params-json`,
  `replay --param/--params-json` and `refine --param`. `audit_iteration`, `decide` and
  `replay()` merge the dict they are given, so a caller that takes parameters from users should
  call `check_params` first.

*Replay output and limits (2026-12-03).*
* `replay --evidence T --out X` writes X: the stored table with `evidence` (the channels that
  fire) and `decision`, `rule` and `reason` recomputed under the replay's rule and parameters.
  Every other column is as stored (`contig_audit.replay`).
* It also writes `X.json` (`contig_audit._cli_replay`):
  * `created`, `audit_version` and `rule`;
  * `params`: the decision parameters applied;
  * `evidence_params`: the evidence-only parameters as `--params-json` gave them, null when not
    given (never assumed to be the defaults);
  * a `note`;
  * `evidence`: a stamp of T, taken before anything is written, so an in-place replay stamps
    the table it read;
  * `decisions` (counts), `summaries` (per MAG) and `code` (provenance).
* A replay cannot change what shaped the evidence: the evidence-only parameters, and the
  gather-time side of `min_len_comp_cov`, `own_aligned` and `tax_min_genes` (which contigs have
  TNF values, and each MAG's GUNC clade; `contig_audit.gather_evidence`).
* A replay applies the current code, so it can differ from the stored decisions. The nine stored
  audits written before `audit_version` existed (`R2A_B_H2O` iterations 0-4 and
  `R2A_B_H2O.combined` iterations 0-3; 37,924 rows) were replayed on copies under their stored
  rule and parameters (`--params-json` their `audit.json`; 2026-12-04, 12:44 AM CST):
  * `tax` and `comp_cov` now appear in `evidence` where they fire: 1,623 rows (487 in each
    iteration 0);
  * `decision` differs in 13 rows of 3 tables, all now `KEEP_CAPPED` under the prefix cap
    (section 4.5): 5 and 6 rows in the two iteration 0s (2 MAGs each) and 2 in `R2A_B_H2O`
    iteration 1 (maxbin2.Bin.055);
  * `reason` differs in 2,458 rows: fuller wording (the shared rank, the median bar, the cap)
    and 6-decimal numbers;
  * every other column is as stored.
* refine reuses a stored audit only when its `audit_version` is the current one and its
  parameters, MAGs and rule match (`refine._phase_audit`; section 5.1).

### 4.5 Caps and guards (per MAG, per iteration)

* **Removal cap**: at most 25% of the MAG's bp is removed per iteration; flagged contigs are
  removed strongest evidence first (by `delta_matches_frac`, then length); the rest become
  `KEEP_CAPPED`. *2026-12-03:* the cap is a prefix: at the first flagged contig that would take
  the removed bp past 25%, it and every weaker one are `KEEP_CAPPED` (until then a capped
  contig was skipped and weaker, smaller ones were still removed, first fit; 2 pilot MAGs per
  rule changed at iteration 0). The cap does not apply to a MAG's first removal of an audit: a
  single flagged contig above 25% (and under the majority guard) is removed, its reason
  prefixed `cap exemption`, so every audit makes progress and the QC gate judges the result
  (before, such a contig was `KEEP_CAPPED` with nothing removed and the MAG was reported
  `CONVERGED`; it never happened on the pilot). So `KEEP_CAPPED` implies a removal in the same
  MAG and audit, and the loop refuses an audit table where it does not.
* **Majority guard**: if flagged bp ≥ 50% of the MAG's bp, nothing is removed, every flagged
  contig becomes `KEEP_GUARD` and the MAG is `IDENTITY_CONFLICT` (its reference probably
  describes the contaminant, not the MAG; reported for review, frozen).
  *2026-12-03:* like a `MINORITY_ANCHOR` MAG's, its genome is flagged in final/: its entries
  carry `audit_status` and the flag `audit_status:IDENTITY_CONFLICT` (section 5.5).
* **Floor**: a removal that would leave < 100 kb is not made (`KEEP_GUARD`, status `FLOOR`).
  The floor is per removal; a MAG with no removal and a floor-blocked one gets
  `mag_summary.status` = `FLOOR` (*2026-12-03*; before, the status said `AUDITED` and only
  `guard` said `FLOOR`).

## 5. Steps 4–5: refinement loop (`refine.py`, `qc.py`)

### 5.1 Loop

```
iter0: bins = every DAS Tool bin of the sample (kept and dropped)
for k = 0, 1, ...:
    step 1 for the MAGs changed in k (all at k = 0)
    QC (CheckM2 --allmodels, GUNC --contig_taxonomy_output --detailed_output) for those MAGs
    QC gate for MAGs changed in k (5.2); a rejected MAG reverts to its k-1 version, frozen
    audit (section 4) of the active MAGs (not frozen, not converged)
    if no REMOVE_* decision: stop (converged)
    iter<k+1>/bins = pruned MAGs + hard links of the rest; k += 1 (stop at --max-iter, default 5)
```

A contig removed from a MAG never returns to that MAG in the loop, so the loop terminates. Each
MAG ends in one status: `CONVERGED` (its last audit removed nothing), `FROZEN_QC` (gate
rejected; reverted), `IDENTITY_CONFLICT`, `MINORITY_ANCHOR` (section 4.5), `FLOOR`, `MAX_ITER`
(still flagged when the last iteration was audited), `ABSTAINED_NO_CHANGE` (no reference and
never pruned).

Implementation (`refine.py`, 2026-12-03): five phases per iteration (step1, qc, gate, audit,
prune) with the state in `<run>/refine_state.json`, written after every phase, so a killed run
resumes where it stopped; a resumed run must use the same settings (rule, parameter, gate and
knob overrides, max iterations, GUNC on/off, topk), else it refuses (`clone-run` copies
iteration 0 by hard links into a new run dir to try other settings). A rejected proposal is
reverted in place: `iter<k>/bins/<mag>.fa` becomes a hard link to the accepted version, the
proposal and its step-1 records move to `iter<k>/rejected/`, and the entries of
`selection.json`, `hits_mapped.json` and `synth/manifest.json` are restored with
`reverted_from`, so `iter<k>` is always a consistent snapshot of the accepted MAGs (the audit's
panel and the next iteration's carry-forward read it). `iter<k>/gate.json` records each gate
decision. Fixture tests: `tests/test_refine.py`.

*Initialisation (2026-12-03):* `init`'s refusals, `--force` and `--reset` are in section 2
(Initialisation).

*Settings (2026-12-03).* `refine --param` is validated by `contig_audit.parse_params`, the one
rule set of `DEFAULT_PARAMS` (section 4.4), so `refine --param` and `audit --param` accept the
same values. `--gate` keys must be keys of `qc.GATE`, with finite numbers
(`refine._typed_overrides`). Both are checked before refine records anything (also with
`--report-only`), and a refusal names the key. `refine_state.json` `settings.params` holds the
validated overrides only, so a run without overrides records `{}` (all four pilot runs). The
audit phase reuses `iter<k>/audit/audit.json` only when its params equal `DEFAULT_PARAMS` plus
those overrides and its rule, audited MAGs and `audit_version` also match. A resume is compared
on the validated values, so `min_len=3.0` and `min_len=3` are the same setting.

*QC records are not restaged (2026-12-03).* Once a record of iteration k has used
`iter<k>/qc` (`qc.QC_USED_BY`: `iter<k>/gate.json` for k ≥ 1, `iter<k>/audit/audit.json`,
`iter<k>/refine.json`), `qc.run_qc` refuses any call that would restage it: other bins content,
another `--mags` set, or a plain call at k ≥ 1, where the bins hold every MAG while QC ran on
the proposals. It raises RuntimeError before touching anything and names the records and the
differing MAGs. A call with the same staging is still served.
* Why: the gate decided on the proposals' QC and then reverted a rejected proposal's FASTA
  (the proposal is in `iter<k>/rejected/bins`); the audit read `qc/gunc`; the pruning and every
  later gate read `qc.tsv`.
* `clone_run`'s `iter0/audit` (PAFs, no `audit.json`) does not count. `--force` and `--reset`
  replace iter0 whole, records included. The loop calls `run_qc` at k only before k's gate,
  audit and pruning, so a fresh or re-initialised run never meets the refusal; only an iter0
  restaged in place over old records does.
* *Decision (orchestrator, 2026-12-03, about 10:35 PM CST):* `run_qc` keeps refusing, not
  rerunning, a restage once a record has used `iter<k>/qc`. Known residual: with a record
  present and the staging unchanged, an output that does not match that staging (a stamp
  mismatch, a stamp-less table of another MAG set, an unreadable table or stamp) is still
  removed, and rerun when its tool is asked for.
* Pilot (read-only replay of `run_qc`'s decisions with the merged `qc.py`, 2026-12-04): of the
  20 iterations of the four pilot runs, the 8 with a reverted proposal (9 MAGs) are refused.
  The other 12 (the four iteration 0s and 8 gated ones) are served and reuse all 24 stamp-less
  CheckM2 and GUNC outputs: 0 cases of the residual.

### 5.2 QC gate (pre-declared)

For a MAG changed from accepted version v to proposed v+1, compare like with like: the same
CheckM2 model on both sides (the model CheckM2 chose for v, from `--allmodels` output). Accept
v+1 when all hold:

* contamination rise ≤ 1.0 point;
* GUNC `pass` does not go from True to False;
* completeness drop ≤ 2.0 points, **or** the quality score Q = completeness − 5 × contamination
  does not fall. (In an incomplete, contaminated bin the contaminant's genes can prop up
  completeness, so a correct removal may cost more than 2 points; the Q clause accepts it when
  contamination falls at least a fifth as much. Section 6 checks this on planted bins at
  50–70% completeness.)

Improvement is reported, not required: removing a small contaminant can be below CheckM2's
resolution (MAE about 1–3 points). Because CheckM2 and GUNC drive this gate, they are not the
only evidence of improvement: CheckM1 (iter0 and final, out of the loop) and the planted
benchmark (section 6) are the independent checks.

### 5.3 QC table (frozen): `iter<k>/qc/qc.tsv`

```
iteration mag n_contigs bp n50
checkm2_model checkm2_completeness checkm2_contamination
checkm2_general_completeness checkm2_specific_completeness
gunc_pass gunc_css gunc_contamination_portion gunc_rrs gunc_level
checkm1_completeness checkm1_contamination
keep hq
```

CheckM2 1.1.0 `--allmodels` reports `Completeness_General`, `Completeness_Specific`,
`Completeness_Model_Used` and a single `Contamination` (no per-model contamination; checked on
the pilot 2026-12-03). `checkm2_model` is `general` or `specific` (the model CheckM2 chose) and
`checkm2_completeness` that model's value. The gate (5.2) compares completeness with the model
chosen for the accepted version v on both sides, and the one contamination value.

`keep` = completeness ≥ 50 and contamination < 10 and GUNC pass (the rollout KEEP rule,
rolib.py); `hq` = keep and completeness ≥ 90 and contamination < 5. CheckM2 runs with
`CUDA_VISIBLE_DEVICES=-1` and a short `TMPDIR=/tmp/ro_<hash>`.

*CheckM1 floor (Andrew, 2026-12-24 1:09 AM CST: "the mild rule sounds fine to keep"):* a kept MAG
must also be at least 30% complete by CheckM1 (`qc.KEEP_MIN_CHECKM1_COMPLETENESS`). CheckM2 alone let
fragments and probable phage DNA through: in the refine-first pilot, 14 genomes passed CheckM2 at
53-68% with almost no marker genes. The floor is applied where a MAG's CheckM1 is known, in refine's
summary (`qc.checkm1_floor` on `keep_0`/`hq_0` and `keep_final`/`hq_final` of
`final/refine_summary.tsv`, the table that A1's credit, `cluster_pool`, `novel_db` and the holdout
read). A MAG that passes CheckM2 + GUNC but has no CheckM1 value yet (the first `finalize()`, before
`checkm1-final`) gets an empty, undecided `keep_final`, which no reader counts as kept; the log and
REPORT.md say so, and REPORT.md names the MAGs the floor took out. `keep_0` with no iteration-0
CheckM1 (nothing fills it later) stays the CheckM2 + GUNC flag, and REPORT.md counts those MAGs, so
the KEEP crossings from iteration 0 to final stay comparable. Measured on the final bins, before
recruitment, like the CheckM2 limits. Not applied to: the iteration QC tables (`qc.tsv`, mostly without
CheckM1), recruit's `keep_before`/`keep_after`, and the pooled greedy genomes (9.1), which keep the
CheckM2 + GUNC rule. The strict option (50% complete and under 10% contaminated by CheckM1) was not
chosen. `final/manifest.json` `_meta.keep_rule` records the floor of the summary beside it. Summaries
written before 2026-12-24 have no `keep_rule` and do not apply the floor: on the 39 salterns runs it
takes out 3 of 1,054 kept MAGs (R2A_B_H2O maxbin2.Bin.005, SF2_B_H2O maxbin2.Bin.006, SF2_C_H2O
metabat2.bin.058; 15-19% by CheckM1). Their re-finalize waits on Andrew (it changes final/ and the
later steps of those samples).

*Reuse of QC outputs (2026-12-03; `qc.run_qc`):*
* `qc/input` is compared with `iter<k>/bins` by content (contig ids and sequences, in order),
  not only by names. Only the files that differ are restaged.
* Each tool run leaves `qc/<tool>/qc_input_stamp.json` once it finished: the staged MAG list and
  the sha256 of each staged file (section 2). An existing output is reused (for a tool not asked
  for: read) only when its stamp matches the current staging.
* An output without a stamp was made before the Batch B merge (2026-12-03, 10:26 PM CST), such
  as the pilot's hand-run iteration-0 QC, or by a tool run that did not finish (the stamp is
  written after the tool returns). It is reused only when it has a readable result table whose
  MAG set is the staged set, and the staging did not change in this call.
* Every other output is removed (a stamp-less one before the staging changes), and rerun when
  the tool is asked for. So `qc/` never holds an output of other inputs: `contig_audit` reads
  `qc/gunc` and refine reads `iter0/qc/checkm1` directly. Each case is logged.
* Once a record of the iteration has used `qc/`, a restage is refused (section 5.1).

### 5.4 Refine record: `iter<k>/refine.json`

`{iteration, audited, removed: {mag: [contigs]}, bp_removed, gate: {mag: {accepted, deltas}},
statuses, stop_reason}`.

*2026-12-03:* `statuses` holds every MAG that finished in iteration k, including the gate's
`FROZEN_QC` (rejected and reverted in k; `refine._phase_prune`). So once the loop has finished,
each MAG appears in exactly one iteration's `statuses`. Records written before the Batch B merge
(2026-12-03, 10:26 PM CST) lack the `FROZEN_QC` entries: 2, 3, 2 and 2 MAGs in the pilot's
`R2A_B_H2O`, `.combined`, `.v2` and `.v2.combined`, whose `refine_state.json` holds them (their
records list the other 26, 25, 26 and 26 of the 28 MAGs, each once; read 2026-12-04).

### 5.5 Final outputs

`final/bins/<mag>.fa` (accepted version of every MAG), `final/membership.tsv`,
`final/selection.json`, `final/manifest.json` (paths into the iteration that built each
genome, plus `accepted_iteration`), `final/removed_contigs.tsv` (`mag contig length iteration
decision rule reason`: removals whose proposal passed the gate), `final/unapplied_removals.tsv`
(the same columns plus `why` = `gate_rejected` | `max_iter` | `capped`; `capped`, added
2026-12-03, lists the `KEEP_CAPPED` contigs of each MAG's last audit, i.e. the audit at its
accepted iteration: flagged, held back by the cap, never re-audited), `final/trajectory.tsv` (one row
per QC'd version: iteration 0 and every proposal, accepted or not), `final/refine_summary.tsv`:

```
mag status iterations n_contigs_0 bp_0 n_contigs_final bp_final n_removed bp_removed
ref_0 ref_final tier_0 tier_final checkm2_model_0
checkm2_completeness_0 checkm2_contamination_0 checkm2_completeness_final checkm2_contamination_final
gunc_pass_0 gunc_pass_final gunc_css_0 gunc_css_final
checkm1_completeness_0 checkm1_contamination_0 checkm1_completeness_final checkm1_contamination_final
keep_0 keep_final hq_0 hq_final
```

(`checkm2_completeness_final` is read under `checkm2_model_0`, the model CheckM2 chose for the
iteration-0 version, like with like) and `final/REPORT.md`: per-MAG trajectories, counts crossing KEEP/HQ, median deltas with
bootstrap CIs, a paired Wilcoxon test, and every delta compared with estimator error (|Δ| < 2
points flagged "within error").

*Flags and provenance (2026-12-03; `refine.finalize`):*
* The `final/selection.json` and `final/manifest.json` entries of MAGs whose final status is
  `MINORITY_ANCHOR` or `IDENTITY_CONFLICT` (`refine.FLAGGED_STATUSES`) carry `audit_status` (the
  status) and the flag `audit_status:<status>` in `flags` (section 4.3: "its synthetic genome is
  flagged"). The iteration records they are copied from are not modified.
* `final/manifest.json` `_meta` carries `code` (`common.code_provenance()`; section 2).
* A final/ written before the Batch B merge (2026-12-03, 10:26 PM CST) lacks both until
  `refine --report-only` rewrites it. The rewrite changes `final/selection.json`, and so the
  `final_selection` stamp (sha256, size, mtime) that recruit's summary recorded
  (`recruit.py`, `inputs.final_selection`). The four stored pilot finals (written at 2:47,
  3:24, 6:26 and 6:38 PM CST on 2026-12-03) had neither and were rewritten on 2026-12-04:
  `R2A_B_H2O`, `.combined` and `.v2.combined` by `refine --report-only` at 2:16 AM CST, `.v2`
  by production's `checkm1-fixed` at 2:24 AM CST (its last step is `finalize`; before it, the step
  re-scored `final/qc/checkm1_fixed/` from 2:13 AM CST, and both `qa.tsv` tables came back
  byte-identical, so the CheckM1 fixed-marker medians did not change). Their
  final/bins stayed byte-identical; they gained `audit_status` on 2, 4, 2 and 4 MAGs (`R2A_B_H2O`, `.combined`, `.v2`,
  `.v2.combined`; each
  run's `MINORITY_ANCHOR` and `IDENTITY_CONFLICT` MAGs) and `_meta.code`. `.combined`'s
  `unapplied_removals.tsv` gained 2 rows held back by the cap (Bin.005 NODE_303, 37,502 bp,
  and NODE_783, 21,638 bp), and the REPORT.md of `R2A_B_H2O` and `.combined` gained the
  'Flagged contigs still in the final MAGs' line, which the two v2 runs already had (their pre-Batch-B code wrote it; the prefix code did
  not), so their REPORTs changed only in the 'Written' stamp. `runs/COMPARE_prefix_vs_v2.md` was regenerated (2:26 AM CST):
  only prefix-combined's flagged-but-kept cell changed (`capped 2, gate_rejected 140`).
* The step-6 stand-in compares selections with and without these additions (section 7).

CheckM1, the independent check (`checkm1-final`, then `checkm1-fixed`), outside the loop:

* `final/qc/checkm1/`: `lineage_wf --reduced_tree` on `final/bins` with one pplacer thread
  (measured 14.3 GB peak on the pilot; the rollout's 4 threads took ~73 GB). Iteration 0 uses the
  rollout's baseline CheckM1 where the contig sets are identical. The report first checks that
  the MAGs that lost nothing reproduce their baseline exactly (on the pilot all 10 did).
* `final/qc/checkm1_fixed/`: lineage_wf picks each version's marker set from that version's own
  tree placement, so a MAG whose placement moves (4 of 18 changed pilot MAGs, e.g.
  k__Bacteria → c__Gammaproteobacteria) would be compared across different marker sets. Both
  versions of every changed MAG are therefore also scored with one set: the iteration-0
  version's lineage.ms line, then the final version's (`checkm analyze` + `qa`; CheckM1 selects
  a tree marker set from the lineage.ms line alone, so the same line gives the same set). Each
  set must reproduce the lineage_wf values of the version it came from (reported as a check).
* REPORT.md's CheckM1 section: deltas as for CheckM2, agreement with CheckM2's contamination
  change, the split by iteration-0 CheckM1 strain heterogeneity (< 50 vs ≥ 50: whether the
  removals reach contamination from close relatives as well as from distant organisms), and
  both fixed-set tables.

## 6. Validation of steps 2–5: planted contaminants (`validation/planted/`)

Two arms, both keep their FASTAs with per-contig truth.

* **Real-chimera arm (primary).** Recipients: HQ salterns MAGs (CheckM2 ≥ 90 / < 5, GUNC pass)
  from the local samples. Donors: other HQ MAGs of the same sample (so coverage profiles are
  real and comparable), grouped by the GTDB relation of recipient and donor: same genus, same
  family, different family same phylum, different phylum. Doses 5, 10, 20 and 30% of recipient
  bp, whole donor contigs, deterministic seeds. Truth: contig origin.
* **Panel arm (reference availability).** `mag_validation/synth_mags.py` (dose bug fixed) on
  panel genomes, donors same genus / same family / cross-phylum, FASTAs kept (`|s`/`|x`
  headers). Regimes: `include` (the source's species reference may be selected) and
  `exclude` (hits to the source genome and references ≥ 95% ANI to it are removed before
  selection), and donor references present or excluded from the competitor panel.

Protocol for each chimera: step 1 is re-run on the chimera itself (its own skani search and
anchor), and the audit runs with the donor MAG absent from the sample set (its references are
not `other_mag_ref` competitors; they can still enter through the chimera's own hit list).
Each recipient is also audited at dose 0: contigs flagged at dose 0 are the recipient's own
baseline contamination (unknown truth) and are excluded from false-positive counts at every
dose (reported separately).

*Decisions of 2026-12-03 (before the full run; no score had been seen beyond the 18-chimera
pilot, where both choices gave the same criterion point):*
* **Panel scope.** The competitor panel is production's iteration-0 panel: every MAG of the
  sample, with the chimera in place of its recipient and the donor MAG absent (scope `sample`,
  63–72 genomes in the pilot). It decides the default rule. The narrower panel of the chimera's
  own hits (scope `chimera`, 21–24 genomes) is scored beside it as a sensitivity check.
* **Dose rule** (`plib.DOSE_RULE` = `nested_band_to_target`). Whole donor contigs ≥ 1 kb in a
  per-pair CRC32 order. Doses are nested and built in ascending order; each stops at its target
  and never exceeds the top of its band (target ± 10%). A dose the donor cannot place inside its
  band is skipped and reported (shortfall or off_target). The literal "add contigs until the
  dose is reached" overshot (5% doses up to 4.7×). It also made 23 chimeras identical to a lower
  dose of their pair and put 41 over the 25% removal cap. The new rule's cost is a mild bias
  toward shorter planted contigs at 5% (mean 15.1 vs 17.7 kb).
* **The criterion is also reported without R2A_B_H2O**, the pilot sample on which three audit
  conditions were set (minority-anchor threshold, GUNC-fail gate, coherent-alternative clade).
  The full plan has 22 same-genus recipient-donor pairs (153 different-phylum, 105 same-phylum,
  56 same-family), so the same-genus class leans on the panel arm.
* **Donor regimes of the panel arm** (decided before the panel arm's full run, on the
  18-unit pilot's protocol review; no full-run score seen). `donor_present`: the donor's
  references may enter the panel, as any hit does. `donor_absent` reads "a database without
  the donor's species": the donor's GTDB accession(s), plus every hit at ≥ 95% ANI in the intact
  donor genome's own skani record (the `exclusion_set` rule used for the source), are removed
  from the MAG's raw hits and from its dose-0 baseline's before `refs.translate_hits` and
  `synth.select`. Under `exclude` this set is unioned with the source's; it never removes the
  source's own accessions (an overlap is recorded as `donor_overlap`). Planning refuses a
  `donor_absent` panel that still holds a genome of the donor's species. Why: the first version
  only dropped the donor MAG, so its reference stayed in 16 of 18 `donor_absent` panels as a
  hit-list competitor and no regime tested an unavailable donor reference. The narrower reading
  (drop the donor's references from the hit-list competitors only) was not taken because the
  donor's species would still shape the MAG's own selection; it is the counterpart of the
  real-chimera arm's no-competitor condition. Every regime audits each dose-0 MAG once per class.
* **skani mode of every step-1 search** (2026-12-03 CST, after the planted search stopped on its
  dose-0 check). skani 0.3.2 builds its full marker index above 50 query files (~38 GB RSS),
  and the index changes hits as well as memory: 80 of 336 dose-0 chimera records differed from
  their recipients' because the samples with > 50 bins had been searched in one indexed call,
  mostly by very-low-AF hits (AF_query 0.02–0.05%) that only the no-index mode reported. Every
  step-1 search (production `synth.skani_search`, the planted chimeras and samples, the panel
  arm) therefore runs in calls of ≤ 50 MAGs, and hits are kept in the canonical order (−ANI,
  −AF_query, −AF_ref, genome id), since skani lists exact-ANI ties in a run-dependent order
  (6 further records differed only in that order; selection takes the exact-tie union).
  *Production (2026-12-03, integration pass; orchestrator decision, about 10:35 PM CST):*
  `synth.skani_search` implements this for production step 1 (section 3, item 1).
  `run_planted` and `panel_run` search through it, and `run_planted.MAX_SEARCH_QUERIES` and
  `FULL_INDEX_MARK` are synth's constants. On the stored records, with the merged code
  (recomputed 2026-12-04, 12:11 AM CST):
  * The canonical order reorders 155 of 691 stored raw records (33 files: the 20 pilot-run
    iterations and the 13 planted sample step 1s; 176 records hold an exact-ANI tie). It changes
    `best_ref` and `best_af_ref` (0.48% to 0.64%) in 1 (R2_C_D2__maxbin2.Bin.029_sub, a 97.33%
    tie at AF_query 0.02%, AF-failing and abstaining either way) and nothing else at the record
    level: best ANI, identity, AF pass, AF_query, the hit set and the ANI order stay.
  * Selection: 0 of 450 planted sample-step-1 selections changed under 3 random orders of their
    exact-ANI ties (116 records tied; no two AF-passing hits share the top AF-passing ANI, which
    an AF-failing hit shares in one record, R2_C_D2__maxbin2.Bin.019_sub). Forcing a 3-way tie at
    the top of 55 records changed no selected set, order or anchor over all 6 orders.
  * Competitors: 1 of 562 MAGs gets another hit-list competitor through `build_panel`'s stable sort
    (R2_B_D1__metabat2.bin.015: 871652.3 instead of 2851652.3); all 160 R2_B_D1 chimera panels in
    scope sample change with it (D1, below).
  * Stored runs other than the three below are not re-searched, but since D1 (2026-12-04, below)
    the benchmark reads their raw
    hits in the canonical order; the stored files keep skani's order.
  * The stored sample-step-1 records of R2A_C_D2 (52 bins), R2_C_D1 (60) and R2_restored_C_black
    (53) came from one indexed call (their skani logs carry the full-index line; written 5:21, 5:32
    and 5:41 PM CST). Closed 2026-12-04: `sample-step1` refuses such a stored search (D1), and the
    planted chain (`run/postmerge_chain.sh`, step 1) keeps their old run dirs as
    `sample_run.indexed_2026-12-03` and searches them again in calls of ≤ 50 (skani against GTDB)
    before `search` and `evidence`.

*Decisions of 2026-12-04 (pre-launch review of the planted chain, D1–D5; no full-run score existed.
Implemented, reviewed and repaired by the planted-fix workflow; its final verification at 5:16 AM
CST was GO):*
* **D1. Canonical hit order on read** (decided about 2:00 AM CST). It reverses the earlier choice to
  disclose the stored order rather than canonicalize it: the pre-launch review measured a far larger
  reach than the 1-of-562 note above (526 of 1,679 chimera raw records and 104 of 450 sample-bin
  records differ from `synth.canonical_record`, all in exact-ANI ties), no evidence existed yet for
  12 of 13 samples or the panel arm, and production step 1 already orders hits canonically, so the
  benchmark now measures what production does. Every stored raw skani record the benchmark reads is
  put in `synth.canonical_record`'s order when it is read; the stored files keep skani's order. The
  read paths: the per-sample step 1 (`run_planted.sample_step1`, computed or `--from-run`: translate
  and select are re-applied to the canonical records); each chimera's step-1 record
  (`load_chimera_step1`: the mapped hits and the selection are re-derived from the canonical raw
  record, the stored ones are never used; `plan_chimeras`, `evidence`, `fidelity` and
  `prefetch-refs` read through it); the dose-0 check (canonical on both sides); the records
  `fidelity` serves its mini runs (`served_skani`); the panel arm's `Step1.raw` and
  `self_hit_checks`.
  * The transform is idempotent on all 3,201 stored records (1,679 chimera, 450 sample-bin, 1,072
    panel-arm); 1,024 of them were stored out of canonical order (526 / 104 / 394).
  * Markers: the sample-step-1 pointer records `raw_hit_order` and the bins it reordered
    (`raw_not_canonical_as_stored`); `evidence`, `fidelity` and `prefetch-refs` refuse a pointer
    without it, and `full_run.sh step1` keeps a pointer only when `run_planted.load_sample_step1`
    accepts it (else it runs `sample-step1` again, which reuses the stored search). The chimera
    evidence key holds the order: `fidelity` and `score_planted.load_sample` refuse evidence whose
    key lacks `raw_hit_order` = `run_planted.RAW_HIT_ORDER`. The panel arm's unit key holds the
    canonical record's hash.
  * Reach (true copies, 2:48–2:51 AM CST; the code against itself reading the stored order; the
    three re-searched samples on their old indexed step 1): selected references change for 0 of the
    285 bins of the ten re-applied samples and for 0 of 1,679 chimeras. 5 bins and 26 chimeras
    change only the ranks of tied hits in the selection's `decisions` log (hits of exactly equal ANI
    swap rank: 14 and 64 entries; the selected references stay, and the log is part of the evidence
    key). Panels change for 160 of 160 R2_B_D1 chimeras in scope sample (156 swap 2851652.3 for
    871652.3, 4 gain it) and for 1 chimera each of R2_C_D1 and R2_restored_C_black in both scopes;
    none in scope chimera for the ten re-applied samples. Panel arm: 1 of 4,320 units changes
    (exclude.donor_absent/panel__2509362.3_c60_same_genus_d30: 2483360.3 instead of 1293589.3) with
    0 selection changes; 2,064 unit keys change (no panel evidence existed yet). Dose-0 records
    equal their recipients' in 184 of 184 for the ten re-applied samples, in either order.
  * Stored-search guard: `sample-step1` refuses, before writing anything, a stored step-1 search
    production did not make: one whose skani log holds the full-index line, or one with a call of
    more than 50 queries (counted per call from `skani_calls.json` and also from each call dir's
    `query_mags.<db>.txt` or `run_stats.<db>.json`, else the hits JSON of a one-call dir). The ten
    re-applied step 1s pass (the nine work/<S>/sample_run searches and, for R2A_B_H2O, the pilot
    run's); R2A_C_D2 (52 queries), R2_C_D1 (60) and
    R2_restored_C_black (53) are refused on both counts; production's chunked layout (c<NNN>/ calls
    of ≤ 50) passes. Under `--from-run` the refusal says to rerun without it.
* **D2. CheckM2 subset scope.** The checkm2 stage stages the deciding scope (`checkm2_subset stage
  --scope sample --criterion work/score_sample/criterion.json`), so the subset replays sample-scope
  evidence under the grid point chosen on it. `stage` refuses, before reading or writing anything, a
  criterion.json whose `scope` differs from `--scope` (a file without `scope` counts as `chimera`,
  score_planted's default); subset.json records the scope, and a subset staged for the other scope
  is restaged even when its key is unchanged.
* **D3. Fidelity in both scopes, gated.** The fidelity stage takes the chimeras of FIDELITY_SAMPLE
  (default R2_A_H2O: 8 chimeras, one per class × dose 0 / > 0), runs `run_planted fidelity` and
  `fidelity-compare` on them in scope chimera and then in scope sample, then `score_planted
  --check-fidelity`. The gate fails (exit 1, naming each file and flag) unless, in both scopes,
  report.json and compare.json exist, are readable JSON objects with a `chimeras` object, name that
  sample and scope and cover exactly those chimeras; report.json has `all_cells_equal` and
  `all_decisions_equal` true at the top level and for every chimera; and compare.json has
  `evidence_cells_equal` and `decisions_equal` true for every chimera, with a direct audit under
  every rule of `contig_audit.RULES`. `replayed_equal`, `reason_text_diffs` and
  `step1_selection_equal` are reported, not gated. In postmerge_chain.sh a failed gate ends the unit
  before checkm2 and the panel arm.
  * Fidelity genomes: a mini run builds each of its MAGs (every bin of the sample's step 1 but the
    chimera's recipient and donor, plus the chimera) from its own references' genome features
    (`refs.ensure_genome`: mag_pipeline/cache/genomes, else a link to the shared
    bvbrc_cache/kbase_genome_cache file, else a BV-BRC fetch). A chimera whose references
    cannot be built is 'failed' in its mini run but 'built' in the batched evidence, so
    `score_planted --fidelity-genomes` lists these genomes (the bins' own references from the
    per-sample step 1, each chimera's from its canonical step-1 record), fetches the missing ones
    (`refs.ensure_genomes`, 3 attempts, 20 s and 40 s apart), writes work/<S>/fidelity_genomes.json
    and exits 2 naming every genome still missing. `full_run.sh fidelity-genomes` runs it (chain
    step 3b, before any stage) and `fidelity` runs it again first. On 2026-12-04 R2_A_H2O's 8 picks
    need 16 genomes, 15 of them cached; 2583990.3 (an own reference of
    R2_A_H2O__concoct.bin.044__pl_diff_phylum_d30) was fetched at launch (step 3b, 7:31:33 AM
    CST: 1 fetched, 0 still without features).
* **D4. Missing reference DNA.** `run_planted prefetch-refs` (chain step 3, after the fresh and
  re-applied step 1s) collects from the current step-1 records the reference genomes the later
  stages read (each bin's own references and hit-list competitors, and each chimera's panel in both
  scopes; roles own, bin_own, competitor_bins, competitor_chimera, competitor_sample) and fetches
  missing DNA into `cache/ref_contigs` with `refs.ensure_ref_contigs` (up to `--retries`, default 3;
  20 s, then 40 s apart). A genome counts as fetched only when its `.fna` is non-empty afterwards
  (`refs.ensure_ref_contig` treats any existing file as a cache hit, so an empty file stays failed
  until it is deleted). The report (work/prefetch_refs.json) lists needed, present, fetched, failed,
  failed_own, roles, per-sample counts and the chimeras without a current step-1 record; the command
  exits 2 while any genome lacks DNA, which stops the chain before any stage. On the copies 562
  genomes are needed (490 from the bins alone, 72 only through chimera panels); at 2:49 AM CST 189
  had DNA and 373 did not, 4 of them chimera own references that no bin selects (1227482.3,
  1849169.5, 2583990.3, 74031.7); all 136 bin own references were present. The panel arm needs no
  prefetch: its 491 canonical panel genomes all have DNA. At launch (prefetch-refs 7:29:42–7:31:30
  AM CST, after the three fresh searches) the 13 samples needed 566 reference genomes: 189
  present, 377 fetched, 0 still missing.
  * `score_planted.load_sample` (the one loader of score, --compare-scopes, checkm2_subset and
    panel_gate.sh `beside`) refuses a sample whose evidence records list panel genomes without DNA
    (`panel_missing_dna`), naming each record, the genomes and the remedy: fetch the DNA, then rerun
    `evidence`, which redoes those records because their key holds the panel (deleting them first is
    optional). The panel arm's score refuses such units the same way (`panel_run.load_units`). There
    is no override: a genome BV-BRC never serves stops the benchmark until it is handled explicitly.
* **D5. Memory checks poll.** In full_run.sh and panel_gate.sh, `need_free <GB>` without
  NEED_FREE_WAIT_MIN exits 3 at once when `free -g` shows less than <GB> available (exactly <GB>
  runs); with NEED_FREE_WAIT_MIN=<minutes> it polls every NEED_FREE_POLL_S seconds (default 60) and
  exits 3 only after that many minutes. Values that are not whole numbers, or a poll below 1 s, exit
  2; unreadable `free` output exits 3. `checkm2_subset.checkm2` and `gate_check.checkm2` wait the
  same way (`checkm2_subset.wait_for_memory`, 60 GB; gate_check's since 7:22 AM CST).
  postmerge_chain.sh exports NEED_FREE_WAIT_MIN=$WAIT_MIN (default 180), checks NEED_GB, WAIT_MIN
  and NEED_FREE_POLL_S before step 1 and keeps its own wait_mem (60 s polls) before each stage.
  Known limit: need_free's bash arithmetic reads NEED_FREE_WAIT_MIN and NEED_FREE_POLL_S with a
  leading zero as octal: NEED_FREE_WAIT_MIN=010 waits 8 minutes (a 010 s poll sleeps 10 s but
  counts 8), and 08 or 09 ends the stage with exit 1 ('value too great for base'; the wait time
  at the first need_free, whatever memory is free, the poll at its first wait). The chain's start
  checks accept such values, and its wait_mem and checkm2_subset.wait_for_memory (Python int) read
  them as decimal; the launch line sets
  none.
* **Relaunch and side effects.** A relaunch of the chain resumes: steps 1–3b are quick when current;
  every stage keeps its current outputs except the report writers, which are rewritten on every
  run: `score` (with the scope comparison), `checkm2_subset report`, `panel-score`,
  `gate_check gate` and `beside`
  (minutes), and `fidelity`, which redoes its 16 mini runs (about 20 min, extrapolated). Writes
  outside PLANTED_WORK: the shared caches mag_pipeline/cache/genomes and cache/ref_contigs, and a
  temporary TMPDIR /tmp/ro_<hex> for each CheckM2 run; and, as the unit sets no
  PYTHONDONTWRITEBYTECODE, .pyc files in the code snapshot's __pycache__ dirs under runs/ (its
  SHA256SUMS covers only *.py). Tests: tests/test_planted.py and
  tests/test_planted_chain.py (the three scripts run as copies in a sandbox prFBA whose stub modules
  record their calls; 89 tests at 7:23 AM CST).
* **Launch** (2026-12-04, 7:24:54 AM CST): code snapshot `planted_2026-12-04`, unit
  `planted-postmerge` (MemoryMax 40G, MemorySwapMax 0, CPUWeight 50, nice 10, PLANTED_THREADS=10,
  NEED_GB=80: the unit's 40 GB plus the 40 GB FM keeps free). The launch line in
  postmerge_chain.sh's header sets no NEED_GB (default 70): add `--setenv=NEED_GB=80` to relaunch
  the same way.

Metrics per rule, per relation class, dose and anchor AF_query stratum: contig- and bp-level
precision and recall of removal, genuine bp lost, contaminant bp left, and for a subset CheckM2
before/after. The QC gate (5.2) is checked on panel-arm bins at 50–70% completeness: removing
exactly the planted contigs must be accepted.

**Pre-declared default-rule criterion**: among the rules of section 4.4 (and their parameter
grid), choose the one with the highest pooled bp-recall subject to pooled bp-precision ≥ 0.95
and bp-precision ≥ 0.90 in every relation class with ≥ 20 planted contigs, on the real-chimera
arm with baseline-flagged contigs excluded; the panel arm's precision is reported beside it as
the clean-truth check. If no rule meets it, the most precise rule is the default and the
shortfall is reported.

## 7. Step 6: recruitment (`recruit.py`)

* **Targets**: final MAGs with status not `IDENTITY_CONFLICT`.
* **Grouping rule** (calibrated in the nucleotide-LCA work): a reference credits a MAG only if
  it is that MAG's own reference with skani ANI ≥ 95 and AF_query ≥ 50 and is not an own
  reference of any other MAG of the sample. Every other panel reference is a decoy leaf. The
  MAGs' own contigs are genomes in the DB (MAG leaves). A species-level reference that two or
  more MAGs of the sample select (conspecific MAGs) becomes one cluster leaf: hits to it are
  credited at cluster level only, and a contig joins a specific MAG's FASTA only if it also
  resolves to that MAG's own contigs (MAG leaf); otherwise it is recorded with status
  `CLUSTER_CREDIT` and stays out of every FASTA.
* **DB**: `mag_read_lca.py build --genomes final/bins --genomes <refs> --mags final/bins
  --genome-groups groups.json` (the module is imported or called, never edited).
* **Unbinned contigs**: assembly contigs ≥ 1 kb not in any final MAG, including contigs the
  loop removed (a removed contig may not return to the MAG that removed it). Classified with
  `--backend cpu --preset asm20`; credited to MAG m when the call is m's leaf, identity ≥ 0.95,
  aligned fraction to the winning genome ≥ 0.50, and the best other leaf's identity ≤
  best − 0.01; optional composition/coverage consistency (tnf_z < 3, |cov_z| < 3 against m;
  tnf_z is the z of the distance to m's TNF centroid, so it is one-sided as in section 4.4,
  2026-12-03).
  *Evidence per (contig, genome) (2026-12-03, `recruit.aggregate_blocks`):* the PAF blocks that
  pass mag_read_lca's gate (≥ 200 columns, 1 − de ≥ 0.80), best first by AS. Each block adds
  the part of its query span that no better block covers, minus its inserted query bases pro
  rata (columns − target span + ambiguous bases). Aligned fraction = those aligned query bases
  / contig length: the union over all gated blocks with insertions excluded, so a segment that
  minimap2 bridges inside one block counts as unaligned, as it would in the split alignment.
  Identity = 1 − de (gap-compressed, as mag_read_lca calls it), weighted by the same aligned
  bases, so every block that adds aligned bases also weighs in the identity (not section 4.2's
  kept set). Section 4.2's matches / columns identity is not used for the call: it also counts
  a bridged segment's columns and drops true members that carry insertions (pilot: 3 of 54
  held-out recalls). It is recorded, with span_frac and ins_bp, in `recruit/call_evidence.tsv`.
* **Unbinned reads**: pairs with no mate on a binned contig = the campaign's unassembled pairs
  (`<S>.unassembled.mask.npy`) plus pairs whose `assembly.mappings.parquet` rows fall only on
  contigs outside the final MAGs. Classified with `--backend cpu --preset sr`, Illumina tiers
  (t_species 0.995). Credit (two tiers, adopted 2026-12-08 ~7:35 PM CST, §12 and
  analysis/read_credit_tiers/README.md §11): a pair whose best and tied genomes all sit on one
  target MAG's leaf is RECRUITED to that MAG at best_identity >= t_L 0.96, with credit_tier P at
  >= t_P 0.98 and L below (recruit.DEFAULT_PARAMS read_credit). Before 2026-12-08 only
  species-leaf calls (identity >= 0.995, in practice exact matches) credited the MAG; those are
  all P. Reads are a membership table; they do not change MAG FASTAs.
* Outputs: `recruit/contig_assignments.tsv`
  (`contig length mag identity aln_frac runner_up_identity tnf_z cov_z status reason`),
  `recruit/call_evidence.tsv` (`contig length best_genome n_blocks aln_frac span_frac ins_bp
  identity identity_columns matches runner_up_genome runner_up_identity runner_up_aln_frac`),
  `recruit/read_assignments.parquet` (`read_ordinal mag identity tier status credit_tier`; a head
  subsample, `--reads-max-pairs N`, goes to `read_assignments.head<N>.parquet` instead),
  `recruit/bins/<mag>.fa` (final MAG + recruited contigs), `recruit/qc/qc.tsv`
  (CheckM2 + GUNC after recruitment), `recruit/summary.json`.
* **Gate (recruit-qc, 2026-12-04 CST).** recruit-qc runs CheckM2 + GUNC on the MAGs that gained
  contigs and applies the refine loop's QC gate (final version = prev, recruited version = new).
  A MAG whose recruited version fails reverts to its final FASTA in `recruit/bins_gated/`
  (`membership_gated.tsv` drops its recruited rows), and `recruit/contig_assignments.tsv` is
  rewritten in place: that MAG's RECRUITED rows become `GATE_REVERTED` (mag kept; reason
  `recruit-qc gate reverted <mag>: <gate reason> (step 6: RECRUITED <step-6 reason>)`), every
  other row stays byte for byte. GATE_REVERTED is not credited: steps 7 and 8 pool those
  contigs like unbinned ones. The ungated table is kept as
  `recruit/contig_assignments.pregate.tsv` (beside the table: `qc/` and the other subdirectories
  are rebuilt) and the gated table is always derived from it, so a second gate run writes the
  same bytes. `recruit/qc/gate.json`, written last, records both sha256 (`contig_table`), the
  rows changed per reverted MAG and the sha256 of `bins_gated/` and `membership_gated.tsv`.
  Before any QC work recruit-qc checks, writing nothing, that the table and `membership.tsv`
  agree and that the MAGs it checks (`summary.json`'s per-MAG n_recruited) cover every MAG with
  RECRUITED rows. It writes no gate output before the verdict (the pre-gate copy right before
  the table rewrite), so a recruit-qc that fails in CheckM2 or GUNC leaves the gate state it
  found. Right before it writes its fresh table, a rerun of the contig stage deletes the gate
  state (gate.json, the pre-gate copy, `bins_gated/`, `membership_gated.tsv`, `qc/qc.tsv`,
  `qc/before_after.tsv`; the digest-keyed CheckM2 / GUNC outputs stay), so recruit-qc runs
  again and reuses them. `recruit.gate_state` judges the files: applied, absent (recruit-qc has
  not run), legacy (a gate.json without the `contig_table` record, e.g. R2A_B_H2O.v2's of 2:52
  AM CST), stale or incomplete. The driver accepts only applied, or absent with
  `--allow-ungated-recruit` (recorded); fragments run by hand accepts absent and records "gate
  absent"; legacy, stale and incomplete are refused by both, with the remedy named: rerun
  recruit-qc, or, where recruit-qc itself would refuse (a table rewritten after the gate, a lost
  pre-gate copy), rerun the recruit contig stage and then recruit-qc. Reads are not
  gated: they are classified against the DB of the final MAGs (`bins_dir` = `final/bins`, the
  read stage must use the contig stage's DB key), they never change a FASTA, and a reverted
  MAG's gated FASTA is its final one, the DB leaf the reads were credited to.
* **Driver (2026-12-03, W6c-C).** `pipeline run` refuses, before anything runs, a plan that runs
  cluster with reads after a recruit stage with `--reads-max-pairs N` (this run's, or the one
  `pipeline.json` records), because cluster reads only the whole pool's
  `read_assignments.parquet`; a head subsample is used with `--until fragments` or earlier, or
  with cluster `--no-reads` and `--until cluster` (greedy needs read pairs: since 2026-12-15 a plan
  that runs greedy after a cluster `--no-reads` is refused).
* **Driver gate check (2026-12-04 CST).** Before fragments and before cluster, `pipeline run`
  checks recruit-qc's gate (`pipeline.gate_check`): applied passes; legacy, stale and
  incomplete are refused with the remedy named (rerun recruit-qc: `--only recruit-qc` or
  `--redo recruit-qc`; where recruit-qc itself would refuse, `--redo recruit --until
  recruit-qc`); no_table (no contig table) is refused (finish the recruit stage); absent is
  refused unless `--allow-ungated-recruit`, which is how recruit-qc is skipped on purpose
  (fragments then records 'gate absent' and credits every RECRUITED contig, as before the gate;
  the stage record's `gate` says so). A recruit-qc that fails in CheckM2 or GUNC writes no gate
  output, so the state stays as it was (absent before a first gate: the flag still works).
  Before cluster, when `fragments/pool.json` exists, it must have been built from the current
  contig table. The check runs when the plan is made (refused before
  anything is printed; a pass is printed as a note) and again right before the stage starts,
  where a refusal stops the run with exit code 4. A plan that reruns recruit but not
  recruit-qc before fragments or cluster is refused unless `--allow-ungated-recruit` (recruit
  clears the gate). `pipeline gate-check` prints the check as JSON (exit 0, or 4) and writes
  nothing.
* **Validation**: held-out-contig test (10% of each final HQ/MQ MAG's contigs ≥ 1 kb moved
  into the unbinned pool; recall and precision of their return), and CheckM2/GUNC before and
  after.
  *Stand-in (2026-12-03):* the step-6 pilots run on a stand-in of a finished refine run
  (`validation/recruit_holdout/standin.py`; nothing is written into the source run):
  * build: `refine.clone_run`, hard links of iterations 1..k (and of the iteration-0 records
    clone_run leaves out), a new `refine_state.json` (the source's, plus a `standin` record; a
    source still in the loop is frozen at its last finished iteration, MAGs in flight as
    `MAX_ITER`), then `refine.finalize` into the stand-in.
  * `compare(src, dst)` reports `selection_equal_raw` (`final/selection.json` equal as stored);
    `selection_equal`, the same without refine.finalize's additions (the key `audit_status` and
    every flag starting with `audit_status:`; section 5.5); `selection_audit_status_only`, the
    MAGs whose entries differ only by those additions; `status_equal` (`refine_summary.tsv`),
    `removed_equal` and `n_removed` (`removed_contigs.tsv`), `fasta_differences` (bytes of
    `final/bins`) and `n_mags`.
  * When the strip empties a `flags` list that held such flags, the list is dropped if the
    other side's entry has no `flags` key, set back to null if the other side's is null, and
    kept otherwise; a list that was already empty is kept. So a source final/ written before
    the Batch B merge (2026-12-03, 10:26 PM CST) can be compared with a stand-in written after
    it.
  * On true copies of the four pilot runs re-finalized with the merged code (2026-12-04,
    12:43 AM CST; a re-finalize at 10:48 PM CST on 2026-12-03 gave the same): `selection_equal`
    true and `selection_equal_raw` false, with 2, 4, 2 and 4 MAGs in
    `selection_audit_status_only` (`R2A_B_H2O`, `.combined`, `.v2`, `.v2.combined`; exactly
    each run's `MINORITY_ANCHOR` and `IDENTITY_CONFLICT` MAGs). Statuses and removals are equal
    (1,469, 1,459, 1,477 and 1,468 contigs), with no FASTA differences, 28 MAGs each.

* **Reads classified on another host (decision 2, Andrew 2026-12-05: "process these via the
  poplar gpus").** This applies to samples whose raw reads exist only on another host, such as
  the 18 salterns R1/SF2 samples on poplar. Their lane runs step 6 on FM with `--no-reads` (the
  contig stage and the gate). The read sub-step then runs on the reads host in three moves:
  1. `recruit-reads-job` on FM writes `recruit/reads/job/` with:
     * the packed pool mask (`unbinned_pair_mask`, computed from the campaign files on FM);
     * `job.json`, holding the mask's sha256 and popcount, the DB key, the preset and knobs,
       mag_read_lca.py's sha256, the raw-read paths on the host, and recruit's own classify
       arguments (`classify_cmd`) with placeholders.
  2. The job and `recruit/db` (without `*.mmi`) are copied to the host.
     `tools/reads_job_remote.py` (standard library + numpy) then:
     * refuses unless the mask, mag_read_lca.py and `db/build_key.json` match the job;
     * extracts the pairs as `extract_pairs` does (raw ordinal as the read id; the extraction
       is tested byte-identical);
     * classifies them with the job's arguments and the chosen backend (`gpu` or `cpu`);
     * writes `<prefix>.manifest.json`.
  3. `recruit-import-reads --calls <prefix>` on FM recomputes the mask and the DB key, then
     checks the job, the manifest and mag_read_lca's summary against them (`import_problems`:
     DB key, mask sha256 and popcount, pairs extracted and classified, knobs, preset,
     mag_read_lca sha256, backend). It refuses before writing if any check fails. Otherwise it
     writes what `recruit --reads` writes for the whole pool: `read_assignments.parquet`,
     summary.json `reads` (with `classify.backend` and an `imported` record), and the done file
     (`key.db` = the DB key). A contig rerun therefore keeps the table only while the DB is
     unchanged (`_drop_stale_reads`).

  The GPU backend is used only after the equivalence gate in
  `analysis/decision2/` (criterion declared 2026-12-05, 8:06 PM CST, before any GPU output).
  Andrew accepted the GPU backend's one-directional +3.6% on 2026-12-05, 11:20 PM CST ("yes keep
  the gpu route").
* **Step-8 depth (decided 2026-12-06 ~11:45 AM CST, Andrew: "yes, i want step 8 run on all uncredited
  reads").** Cluster gets no `--max-read-pairs`: the whole uncredited pool, rule nbhd-pre-85 unchanged
  (the driver's default argv). Beyond the validated depth: the pilot's full pool is about 2.8 M
  informative fragments (est.) against cluster_sim FULL's 884,407, and eligible clusters per organism
  grow with depth (depth-rank test: 15.9 at FULL). The calibration label stays 'calibrated' (code and
  constants unchanged), so each run's `n_informative` is reported against 884,407. The depth-robust
  rule (V1) is not adopted: it would need a cluster.py edit and a new validation. A full-pool
  sizing run on one sample comes before the first production step 8.
* **Step 8's read pairs from another host (proposed 2026-12-05, after Andrew asked why those
  samples cannot run on the machine that has the reads; not needed for production since the
  2026-12-06 all-reads decision, which leaves no capped draw to pull).** Step 8 reads raw reads only in its pool stage, to pull
  the `--max-read-pairs` pairs it samples by raw pair ordinal (`cluster.build_pool`,
  `extract_pairs`; cluster.py is never edited). REFDB, minimap2 and skani stay on FM, so only the
  sampled pairs leave the reads host (`cluster_reads.py`, `tools/sparse_pairs_remote.py`):
  1. `cluster-reads-job --run-dir RD --max-read-pairs N` on FM draws the pairs exactly as
     build_pool does (`read_pool_ordinals`, then the seeded draw with `cluster.SEED`). It writes
     `step8_reads/job/` (the ordinals, their sha256, the read table's sha256 and the raw pair
     count).
  2. On the reads host, `sparse_pairs_remote.py` writes a position-preserving sparse copy of the
     raw pair: every record kept in place, each sampled pair verbatim, every other record a 1-base
     stub. It checks every pair's mate names on the raw reads and records `queries_sha256`, the
     sha256 of what `extract_pairs` writes for the sampled pairs from the raw reads.
  3. `cluster-reads-check` on FM checks the manifest against the job and the unchanged read table.
     Then `cluster ... --reads1/--reads2 <sparse> --max-read-pairs N --stop-after pool` runs,
     followed by `cluster-reads-check --after-pool`. That check requires step 8's own pool to hold
     exactly the job's ordinals and no stub-length pair, with query text that hashes to
     `queries_sha256`. Cluster then reruns with the same arguments, reusing the pool stage.

  A draw that differed from cluster's would make `extract_pairs` write stub sequences without
  an error. The after-pool check is what catches it (tested). Give `--reads1/--reads2` as
  absolute paths: the resume compares the path strings. The pilot check (2026-12-05, 11:33–11:37
  PM CST) gave a pool and query text byte-identical to the pilot's own; the sparse pair was 451 MB
  against 5.58 GB raw (`analysis/step8_reads/RESULT.md`).

## 8. Step 7: own genomes for long fragments (`fragments.py`, `validation/length_study/`)

### 8.1 Pre-declared floor

A fragment of length L is long enough to make its own synthetic genome when, on the
length-study panel under genome-level self-exclusion, the **paired conditional gene-capture
F1** of single fragments of length L is **non-inferior to V4** `exclude_0.987` (d100 union):
the macro mean over organisms where both arms answered, with the 95% bootstrap CI of the paired
difference (fragment − V4) above −0.02. **L\*** is the shortest ladder length at which this
holds and keeps holding at every longer length. The resolve rate and the population view
(abstention scored 0) are reported beside it at every L. L\* is per engine and is
user-overridable (`--min-len`); the default is the study's L\* for the engine in use.
**Transfer assumption**: L\* is measured against the panel (9,997 BV-BRC genomes) and applied
against GTDB r226 (skani) or REFDB (minimap2), whose reference density differs; outputs that
rely on it carry `floor_source: panel_length_study` so the assumption stays visible.

### 8.2 Study design

* Genomes: a phylum-stratified subset of the 9,997-genome panel that has V4 cells in
  `region_validation_d100/data/gene_capture_cells.csv` (`exclude_0.987`).
* Ladder: 150, 300, 500, 1k, 2k, 3k, 5k, 10k, 20k, 50k bp; the same genomes at every L, fixed
  windows per genome (CRC32-seeded), binned on realized bp.
* Self-exclusion table: source genome + panel references at whole-genome ANI ≥ 95% or the same
  NCBI species (from the existing include hits, `hits_n500/`), applied identically at every L.
* Engines: **E1** minimap2 `-x map-ont -c -N 50 -p 0.5` against the panel FASTAs, the whole
  ladder (the primary curve); **E2** skani search against the panel sketch for L ≥ 1 kb (the
  production engine for long fragments against GTDB). Each curve is single-engine.
* Fragment record → `select_representatives` with fragment knobs (`identity` = alignment
  identity, coverage = aligned fraction of the fragment, exact-score ties, family floor 0.80),
  predicted gene set = union of the selected references' PGFams (`pgfam_panel.json`), scored
  against the source's PGFams exactly as `score_genecap` scores V4.
* The 33 Gbp panel minimap2 index is never built whole on FM: split index (`-I 4G
  --split-prefix`) or poplar (checked with `ssh -O check poplar` first).

*2026-12-03 decisions (orchestrator, after the pilot and its review; `validation/length_study/`):*
* **Deciding exclusion: matched to V4.** The literal table above leaves the fragment arm the
  source's 85–95% ANI genus-mates, which V4 `exclude_0.987` (every reference at V4-amplicon
  identity ≥ 0.987) mostly removes: in the pilot all 212 selected references were 85–95% ANI
  relatives and the paired difference favoured fragments by +0.15–0.20 at every L, 150 bp
  included. L\* is therefore decided under `excl_v4` (literal + every panel genome the source's
  V4 cell removed), so both arms see the same references; for a saturated V4 record (all 100
  d100 hits ≥ 0.987) this is a lower bound on what V4 removed. Literal, `excl_genus` and
  `excl_af15` are reported beside it.
* **Deciding genome set: the common set** (genomes with windows at every L, as specified above;
  920 of the 1,000 sampled); the all-available view is reported beside it.
* **Estimable cells:** non-inferiority holds at L only with ≥ 20 paired genomes
  (`scorer.MIN_PAIRS`); below that the cell is not estimable and does not hold (with n ≤ 3 the
  percentile bootstrap's lower bound is just the worst pair).
* **Ties:** exact alignment-score ties (`FRAGMENT_KNOBS tie_on='score'`), as written above; the
  identity-tie union is the `identity_ties` variant.
* **E1 mapping:** the study maps with permissive flags (`-N 1000 -p 0.01`), removes the excluded
  genomes, then re-applies minimap2's own primary/secondary selection with the frozen
  `-N 50 -p 0.5` (`emulate_mm_filter`): mapping with the frozen flags and dropping excluded
  genomes afterwards loses windows whose best placements were the source's own relatives (the
  self-hit shadow; pilot: 100 vs 210 resolved windows). On the pilot this path agreed with
  physical exclusion (remapping without the excluded genomes) on 293 of 295 selections.
* **E1 identity:** matches / aligned columns (gaps excluded, as in ANI, so it is comparable with
  the ANI tiers); PAF column 10 / 11 scored a 50 kb window that bridges 13 kb of indels at 0.69.

### 8.3 Routing (production)

After step 6, a leftover contig with length ≥ L\*(engine) that resolves (n_selected ≥ 1) gets its
own synthetic genome; fragments selecting the same reference set share one genome
(`fragments/synth/`, keyed by the sorted reference ids). Long contigs use skani vs GTDB r226
(E2); shorter ones minimap2 against the local BV-BRC reference collection (REFDB: panel +
sludge + the pipeline's reference cache; `-x map-ont -c -N 1000 -p 0.2`, `fragments.E1_MM_EXTRA`. -N 1000
since 2026-12-10, -N 50 before: the pilot in `analysis/step7_ncap` passed its pre-declared criterion, with 2 of
34,368 E1 fragments changed on R2A_B_H2O.v2 and no cost increase. -p 0.2 since 2026-12-11, -p 0.5 before:
`analysis/lost_mates` Result 3, see DESIGN 9). Outputs: `fragments/routing.tsv`
(`fragment length engine resolved tier n_selected genome_key route reason`),
`fragments/synth/`, `fragments/summary.json`.

*Pool basis and recruit-qc's gate (2026-12-04 CST).* "In a MAG" means in a FASTA of `final/bins`
or of step 6's MAG FASTAs: `recruit/bins_gated` once recruit-qc's gate is applied, else
`recruit/bins` (no `recruit/qc/gate.json`; recorded as `recruit_gate.state` 'absent', "gate
absent"; fragments accepts it, the driver only with `--allow-ungated-recruit`). A GATE_REVERTED
contig (recruited into a MAG the gate reverted) is not credited and enters the pool like an
unbinned contig, `step6_status` GATE_REVERTED. A gate state that does not describe the current
contig table (legacy, stale, incomplete) refuses with `recruit.StaleGate`, whose message names
the remedy (rerun recruit-qc, or, where recruit-qc itself would refuse, the recruit contig stage
and then recruit-qc). The pool key holds the MAG directories' stamps and the table's sha256, so
a pool built before the gate refuses with StaleStage until it is built again (`--redo-from
pool`; not automatic, because that would delete finished E1/E2 work). On copies of R2A_B_H2O.v2
(2026-12-04, 8:04 and 9:36 AM CST) the gate turned 451 of 735 RECRUITED rows (5 reverted MAGs)
into GATE_REVERTED, and step 7's pool grew from 49,728 to 50,179 contigs (all 451 are ≥ 1 kb).

*Result of the full study (2026-12-03, 5:50 PM CST; `validation/length_study/work/full/REPORT.md`,
1,000 genomes x 3 windows per length, 920 in the common set):* deciding L\* (excl_v4, common set)
is **150 bp for E1** and **2,000 bp for E2** (E2's primary-variant L\* is 1,000, where excl_v4 has
only 8 paired genomes: not estimable). E1's L\* is the shortest ladder length, and it is so under
all 8 variants, so it is censored: the floor is at most 150 bp, and length never binds for E1.
The resolve rate binds instead: at 150 bp a single window resolves 14-23% of the time (excl_v4 /
literal, all 1,000 genomes; 15-24% on the common set) against V4's 88% answer rate, and the
population view (abstention scored 0) is below V4 at every length and engine (E1 on the common
set: excl_v4 -0.39 at 150 bp, never better than -0.25; literal -0.31, never better than -0.14).

*Floors in production (`fragments.resolve_floors`, 2026-12-03 CST, W6c-B).* Each engine's default
floor is the study report's `deciding` block, `deciding.<e1|e2>.l_star`, under the deciding rule
`STUDY_DECIDING_RULE` = excl_v4 exclusion on the common genome set (equal to
`validation/length_study/report.DECIDING`, tested), checked against the report's own engines
table: E1 150 bp, E2 2,000 bp. It is never `engines.<e>.primary.l_star` (literal exclusion: E2
1,000 bp from 22 paired genomes, a length where excl_v4 pairs only 8). `summary.json`
`study_report` records the report's path and
sha256, the deciding block, the literal primary L\* (for comparison only, never a floor) and which
floors the report set (`used_for`). A missing, pilot or malformed report is refused unless the user
gives `--min-len-e1` / `--min-len-e2` (a length, or `off`); with both given it is only recorded. So
is a report without a `deciding` block, or one whose deciding entry names another rule, reaches no
L\*, has an L\* that is not a positive whole length, or does not equal its engines table (which
must hold that entry). The driver passes no `--min-len-*` by default.

*Outcome codes (`fragments/routing.tsv` reason, `selection.json` code).* A fragment's outcome is
read off its own selection: `resolved` (n_selected ≥ 1); `no_hit`, or `hits_unmapped` (E2: GTDB
hits, none with a BV-BRC id); `low_coverage` (no hit covers cov_min); `low_identity` (the selection
abstained on identity: `abstain_below_family`, or `abstain_reliability` with every judged covering
hit below the family floor); `abstain` (any other abstention; its detail is the flags). Under
exact-score ties the judged identity is that of the best-scoring covering hits (select_fragment's
tie set); it can be below t_family while a lower-scoring covering hit is above it, so
`selection.json` records `judged_identity` beside `best_identity`. `summary.json`
`routing.reasons` counts routing.tsv's reason codes; every outcome count equals its
`<engine>_<code>` reason count, except that `resolved` = `_resolved` + `_build_failed` +
`_build_partial`.

*Reads are not routed in step 7 (decision, 2026-12-03 CST; open for the user).* A 2 x 150 pair
spans 300 bp, above E1's L\*, so by the length criterion reads would qualify for their own genomes,
and in the cluster_sim pilots 100% of informative read pairs (and 99% of informative contigs) have
a best identity >= 0.80, so routing them through step 7's selection would leave steps 8-9 only
reads with no hit. They stay out of step 7 for now, on the engine ground: L\* was measured on
single windows mapped with `map-ont`, production reads are `sr` pairs, and L\* is per engine, so
the read path has no measured floor. `fragments --skip-reads` records this (`reads.status
eligible_skipped`) and the driver passes it, in every run (with reads in use and with
`--no-reads`), recording the reason in the fragments stage record of `pipeline.json`
(`decisions`); the gate's outcome is in `fragments/summary.json` `reads`.

*Read arm (`validation/length_study/read_arm.py`; launcher `run_read_arm_fm.sh`; full run launched
2026-12-03 8:15 PM CST, unit lenstudy-readarm, code snapshot readarm_2026-12-03).* It uses the full
study's 920 common-set genomes, V4 cells, exclusion table and targets (the whole panel).
* **Pairs.** 10 simulated 2 x 150 pairs per genome from cluster_sim's simulator: insert N(300, 30)
  clipped to at least 160, 0.5% substitutions; pair i is seeded by CRC32('lenstudy-readarm|<gid>|<i>').
* **Mapping.** Once, permissively: `-x sr -c -N 1000 -p 0.01 --secondary=yes --frag=no`,
  `-I 4G --split-prefix`.
* **Exclusion and selection.** Per exclusion variant and mate, the source's excluded genomes are
  dropped; production's selection is then re-applied with `emulate_mm_filter`: -p 0.5 and -N 50
  from `read_arm.STUDY_PRODUCTION_READ_MM_EXTRA` (the study's frozen production flags; step 8
  itself runs -N 1000 since 2026-12-10), mask level 0.5, and min_diff = 2k = 42 for sr's k 21.
* **Merging.** Each mate is aggregated per genome and the mates are merged as `cluster.merge_mates`
  merges them (score summed, identity = summed matches / summed aligned columns): one 300 bp
  fragment whose aligned length is the mates' sum, capped at 300, selected with `FRAGMENT_KNOBS`
  and scored with `scorer.score_selection`.
* **Genome level.** A genome's 10 pairs are aggregated as the study aggregates its windows at one L
  and paired with its V4 cell under 8.1's rule; the deciding variant is excl_v4.
* **Report.** The row `pair 2x150 (sr)`, plus a first-3-pairs row (like for like with the study's
  3 windows), beside E1's 150 and 300 bp rows.
* **Verdict (decision, 2026-12-03 8:15 PM CST, before the full run).** Read from the all-pairs row
  (10 pairs per genome) under excl_v4, as pre-declared in read_arm.py; the first-3-pairs row (the
  study's estimand) is reported beside it (`like_for_like`, with whether the two rows agree) and
  does not enter the verdict. A reviewer argued for the first-3 row or for requiring both; the
  pilot had shown both rows (n 14 / 12, neither estimable), so changing the declared row was not
  allowed to depend on it.
* **Caveats.** A genome hit by one mate covers at most half the pair, so it counts only when that
  mate aligns end to end. Beside E1's rows the comparison differs in engine (sr pairs vs map-ont
  windows) and in error model (the pairs carry 0.5% substitutions, E1's windows none). Post-hoc
  exclusion equals physical exclusion only while no mate reaches the permissive -N 1000 cap
  (counted: `capped`) and the excluded genomes lift none of a mate's minimizers above sr's
  occurrence cutoff (mid_occ 1000 per -I 4G part, about 1,100 genomes); otherwise a kept genome's
  hit can be lost with no flag (toy: an excluded genome with 999 copies of a 300 bp region the
  source shares with a kept relative). Its size at panel scale is unmeasured.
* **Pilot** (20 genomes, 0.27 Gbp of targets): the post-hoc path equals physical exclusion with
  production's read flags in per-genome hits on 200 of 200 pairs under both the v4 and literal
  rules, including the 10 (v4) / 16 (literal) pairs where the emulation removed a genome from the
  merged hits. Neither the emulation nor min_diff 30 instead of 42 changed any selection there
  (min_diff 30 would change the hits of 1 (v4) / 4 (literal) pairs), so selection agreement does not
  test them; panel scale is unverified.

* **Result (2026-12-03, 8:36 PM CST; `work/read_arm/REPORT.md`; mapping 1,198 s at 12 threads,
  peak 39.3 GB).** Under excl_v4 the verdict row holds: 333 paired genomes, F1 0.639 vs V4 0.601,
  +0.038 [+0.015, +0.060]. The first-3-pairs row agrees (+0.066 [+0.035, +0.098], n 181). As for
  single windows, the resolve rate binds: 12.8% of pairs resolve, a genome answers with any of its
  10 pairs in 46%, and the population view is -0.40 [-0.42, -0.38]. Literal exclusion: +0.125
  [+0.106, +0.147], n 417. excl_genus also holds (+0.016 [-0.013, +0.042], n 271). 109 of the
  excl_v4 pairs hit production's -N 50 cap in the emulation and 33 the permissive -N 1000 cap.

The read arm holds, so the engine ground for keeping reads out of step 7 has fallen away. Reads
still stay out of step 7 by default (decision, 2026-12-03 8:55 PM CST): routing read pairs in
step 7 is not implemented, and doing it would change the step-8 pool (cluster.py, frozen for the
rule tuning) and so the tuning and validation designs. Whether resolved reads should get
per-reference-set genomes (step 7) or be aggregated by clustering (steps 8-9) is the user's call.
The cluster
tuning study scores a "group by identical reference set" rule beside the k-means rules, so both
designs have numbers.

## 9. Steps 8–9: clustering by top hits (`cluster.py`)

> **Since 2026-12-09 (Andrew: "Greedy cover REPLACES step 8's k-means"), step 8 runs only to its top hits**
> (`cluster --stop-after tophits`); the greedy cover and genus fold of section 9.0a replace the vectors,
> k-means and per-cluster builds below, which are kept as the record of the calibrated design.

* **Pool**: fragments not credited in step 6 and not routed to their own genome in step 7.
  Credited means RECRUITED or CLUSTER_CREDIT: GATE_REVERTED rows (recruit-qc's gate, section 7)
  are pooled (`cluster.pool_contigs` pools every other status; tested). Before cluster the
  driver checks recruit-qc's gate and, when `fragments/pool.json` exists, that it was built from
  the current contig table.
* **Top hits**: minimap2 against REFDB (`-N 1000 -p 0.2` since 2026-12-11; `-N 1000 -p 0.5` from
  2026-12-10, `-N 50` before; sr preset for reads, map-ont for contigs); a fragment's top-hit set = genomes with alignment score ≥ 0.9 × its best (pairs:
  per-genome sum over both mates). Fragments with no hit are `no_hit`; with > 50 genomes in the
  set, `uninformative` (conserved regions); both are recorded and not clustered.
* **Vectors**: W[f, g] = score(f, g) / best(f) over the top-hit set, column weight
  idf(g) = log(N / df(g)), rows L2-normalized.
* **Clustering**: spherical k-means (k-means on L2-normalized rows = cosine; MiniBatchKMeans),
  k chosen by cosine silhouette on a ≤ 20k subsample over k ∈ [k0/2, 2·k0], k0 = number of
  genomes that are the best hit of ≥ 10 fragments. Seeds fixed. This is rule `genome`. Since
  2026-12-04, 7:00 AM CST, production runs `nbhd-pre-85` (`cluster.DEFAULT_RULE`, chosen by
  `validation/cluster_sim/TUNE_DECISION.json`, 6:59 AM CST): each row is first projected onto
  reference neighbourhoods (connected components of the top-hit genomes, joined when skani ANI
  ≥ 85% and max(AF_query, AF_ref) ≥ 15%; W'[f, n] = max over g in n of W[f, g]), idf is taken
  over neighbourhoods, and k0 counts the neighbourhoods holding the best hit of ≥ 10 informative
  fragments; k is chosen by the same silhouette rule.
* **Step 9 consensus**: per cluster with ≥ 20 members (or ≥ 5 kb total), support(g) = share of
  members whose top-hit set holds g; consensus references = genomes with support ≥ 0.5 × max
  support, up to 5, by support then mean identity. Tier from the members' mean identity to the
  top genome (species ≥ 0.95, genus ≥ 0.85, family ≥ 0.80, else abstain). Build with
  `build_for_asv` (k/n over the consensus references; supports in provenance).
* Outputs: `clusters/fragment_clusters.parquet`
  (`fragment kind length cluster n_tophits best_gid best_identity status`),
  `clusters/clusters.tsv` (`cluster n_members bp k0 silhouette top_gids supports tier
  n_consensus genome_key status`), `clusters/synth/`, `clusters/summary.json`.
* **Validation** (`validation/cluster_sim/`): reads (2×150, 0.5% error) and sub-L\* fragments
  simulated from held-out panel genomes across phyla with skewed abundance, the held-out
  genomes and their same-species references removed from the index; ARI, purity and
  completeness by source genome; consensus-genome gene-capture F1 against the source, paired
  with V4. Real-data cluster genomes are labelled `uncalibrated` until this passes. It passed
  on 2026-12-04 at 8:02 AM CST for `nbhd-pre-85` with cluster.py 1b2aa994 and fragsearch.py
  82bf79ff (`validation/cluster_sim/CALIBRATION.json`; criterion version 3: C1 +0.175, 95% CI
  0.127 to 0.227, n 47; C2 purity 0.873; C3 ARI 0.723; C4, reported, 0 of 8 groups separated),
  so genomes from that code carry `cluster_sim_pass 2026-12-04 08:02:04 CST (tier not
  certified)`. Neither the cluster count nor the tier counts organisms: its 120 sources gave
  1,913 genome-eligible clusters, led by 95 sources (median 6 each, up to 374), and 850 of them
  got the species tier with no same-species reference in the index (genus tier right for 454
  of 1,063).
* **Notes (2026-12-03, W6b).**
  * *Cap truncation.* With -N 50 a query reports at most 51 genomes, so '> 50 genomes' cannot be
    evaluated for a fragment whose query reached the cap. Rule `bound-2026-12-03`: a fragment
    with a capped query (>= 50 secondary rows) is uninformative when an upper bound on any
    genome's summed score reaches 0.9 x best. Per query the bound takes the genome's reported
    score, else the query's lowest kept AS if the query is capped, else 0. A genome reported
    nowhere gets the sum of the capped queries' lowest AS. This is a truncation detector, not a
    guarantee: in probes, 7 of 70 kept capped pairs miss about one genome against -N 1000.
    Counts per kind: capped, cap_uninformative, capped_kept.
  * *k0 = 0.* When no genome is the best hit of >= 10 informative fragments, nothing is
    clustered. Those fragments get status `unclustered`, and the summary records the reason
    (`unclustered-2026-12-03`).
  * *Tiers* compare the members' mean identity (float32) with each threshold minus 1e-6.
    Identity is matches / aligned columns, gaps excluded (fragsearch, 2026-12-03 16:16 CST).
  * *Imports* of a PAF mapped elsewhere require --split-prefix, the pool's exact query count in
    minimap2.log, a target binding (the job's targets.json, else a targets.tsv listing) and the
    job's query sha256 (done.json).
  * *Validation amended* (cluster_sim README section 2, A1-A6, 17:33 CST, before any full-run
    simulation). Read pairs gate. A source answers only as the strict majority of its
    representative cluster. C1 runs on sources with an 80-95% ANI relative among the targets,
    with n >= 20. A confusable stratum (8 groups of 2-3 species of one genus sharing relatives)
    is scored with C4 separation. Tier labels are not certified. The exclusion adds reverse
    ANI >= 95 rows. The full design is pre-registered (`sim preregister`), and CALIBRATION.json
    is bound to that record, the rule constants, cluster.py and fragsearch.py.
  * *Validation amended again* (A7: 7:54 PM CST, before any full-run simulation and before the
    sign-off; wording revised 8:07 and 8:17 PM CST).
    - `criterion.version` 3: C1, C2 and C3 gate with unchanged thresholds; C4 is computed and
      reported but does not gate.
    - The 5:33 PM CST rule (C1-C4) is still computed and reported (score.json `verdicts.v2`).
    - A5 is updated: the length study is done, and the simulated read pool is built by
      production's rule.
    - The pre-registration also hashes this README text and binds the tune decision.
  * *skani screen (decided 2026-12-03, about 8:45 PM CST, before any tuning design ran).* The
    ani stage runs skani with its default `-s 80` screen, which drops a pair whose sketch
    estimate is below 80% before computing its ANI. nbhd-pre-80's neighbourhoods are therefore
    the pairs skani reports at >= 80% under that screen; near 80% a pair that a full computation
    would include can be missed (pilot2: 50 of 51 reported pairs were >= 80). A check on 120
    panel genomes found no difference: edges at tau 80/85/90 were 90/34/8 under both the default
    screen and `-s 70` (W6c review A2). Kept: tuning, the full validation and production run the
    same rule, and skani's ANI is least reliable near 80% in any case. The screen is in the ani
    options, the cache key and rule_constants.
  * *-N 50 residual.* The bound rule is a detector: in probes, 7 of 70 (rng 7) and 10 of 168
    (two other seeds) kept capped pairs miss about one genome of about 17 against -N 1000.
    Raising -N for reads would remove this at a mapping cost.
  * *-N 1000 (2026-12-10).* The user asked on 2026-12-09, about 9:40 PM CST, for -N 1000 on the
    full data, and approved editing the frozen `cluster.py` for it on 2026-12-10, about
    12:15 AM CST, for step 8 only (`cluster.STEP8_N_CAP`; `CONTIG_MM_EXTRA` and `READ_MM_EXTRA`
    derive from `fragsearch.PRODUCTION_MM_EXTRA` with -N replaced). The cap rule is unchanged
    with cap 1000: a query is capped at >= 1000 secondary rows. Importing a PAF checks its log's
    flags, so a -N 50 PAF is refused. Step 7, the length study (`read_arm.
    STUDY_PRODUCTION_READ_MM_EXTRA`) and the cluster_sim studies keep -N 50. The last -N 50
    `cluster.py` is in `runs/code_snapshots/prod_v3_2026-12-06`. Since the file no longer
    matches `CALIBRATION.json`, `calibration_label()` gives `uncalibrated` until step 8 is
    re-calibrated. On the pilot run R2A_B_H2O.v2 (2 M pairs) the -N 1000 read mapping peaked at
    47 GB RSS and took 4,241 CPU-s; top hits took 170 s (63 s at cap 50), and cap 50 on the same
    PAF reproduces the -N 50 pilot's `tophits.npz` exactly. In the 2026-12-10 release step 8
    stops after top hits (`--stop-after tophits`): k-means is retired (2026-12-09) and the
    genomes are built by the greedy cover in the taxfold work.
  * *Read -p 0.2 (2026-12-11).* Andrew adopted it on 2026-12-10, about 11:10 PM CST ("Adopt -p 0.2,
    test contigs too"), with the `cluster.py` edit (`STEP8_READ_P`; `READ_MM_EXTRA` is
    `CONTIG_MM_EXTRA` with -p replaced). Cause (`analysis/lost_mates`): minimap2's -p acts on chain
    scores (s1), and lost mates had an s1 ratio median 0.39 but an AS ratio median 0.69, so -p 0.5
    dropped genomes the 0.9 x best AS rule would have kept. On SF2_A_H2O, against a -p 0.01 map of
    200,000 pairs, production's rows changed the top-hit decision of 0.66% of informative pairs;
    -p 0.2 equals -p 0.01 outside the capped stratum, for +26% PAF rows, and lifts taxfold's C0 on
    the sample from 98.36% to 99.49%. Importing a read PAF mapped at -p 0.5 is refused.
    `calibration_label()` stays `uncalibrated`.
  * *Contigs and E1 at -p 0.2 (2026-12-11).* The same test on step 8's contigs and step 7's E1
    (lost_mates README, Amendment 2, Result 3: real maps, since the emulation controls failed on
    map-ont): against -p 0.01, -p 0.5 changed 3.17% of informative contigs (161 with another best
    genome, because a contig's per-genome score sums its blocks) and 0.61% of informative E1
    fragments; -p 0.2 changed 0.67% and 0.070%. Both maps are index-bound, so the cost is PAF rows
    (1.6x, 2x), not time or memory. Andrew chose -p 0.2 for both on 2026-12-11, about 10:20 AM CST
    (`cluster.STEP8_P` for contigs and reads, `fragments.E1_P`).
  * *Tier labels* are miscalibrated beyond the species tier (pilot: genus tier 16 of 23 right;
    pilot2: 22 of 58 clusters at species tier, all wrong by construction). Deriving tiers from
    the genome-level ANI of the consensus references would be a DESIGN 9 change.
* **Why the k rule is being re-chosen (2026-12-03, about 6:15 PM CST, before the sign-off).** Rows are
  near-one-hot over references (mean top-hit set 1.1-2.75 genomes in the pilots), and a source's
  reads split their best hit among its equidistant relatives, so k-means separates reads by
  which relative won, not by organism (pilot2: one Campylobacter source in 18 clusters at k 58).
  k0 counts best-hit references, not organisms (pilot 28 for 8 sources, pilot2 31 for 11), so
  the grid [k0/2, 2 k0] already excludes the organism count, and silhouette rises toward the
  number of distinct top-hit patterns. Pre-declared candidate rules (reference neighbourhoods by
  ANI before or after k-means, co-hit neighbourhoods, identical reference sets) were scored on
  three fresh tuning designs (tune1-3), not on the pilots or the full plan, and chosen by a rule
  fixed before any tuning result of those designs (`validation/cluster_sim/TUNING.md`; the
  harness pilot's result prompted its Amendment 1, made before tune1, tune2 or tune3 was
  prepared). The decision (`TUNE_DECISION.json`, 2026-12-04, 6:59 AM CST) chose nbhd-pre-85.
* **Rule tuning (A7 (ii); `validation/cluster_sim/TUNING.md`, written 7:33 PM CST, revised
  7:51 PM CST, frozen at the first `prepare --tune` at 7:54 PM CST, with one dated deviation,
  Amendment 1, whose record was revised after review on 2026-12-04, 12:52-1:51 AM CST).**
  - Candidates, in order: the k-means rules genome (the default until the decision),
    nbhd-pre-90, nbhd-pre-85, nbhd-pre-80, nbhd-post-85 and cohit, with seeds 1729-1733; refset,
    deterministic, seed 1729.
  - Designs: three, from `sim prepare --tune 1|2|3` (seed key `clustersim-v1|tune|I`). Each has
    40 sources (20 base, 8 confusable in 3 groups, 12 related), 300,000 pairs and 3,000 fragments.
    Targets are every relative plus a stratified fill to 6.0 Gbp. Their sources exclude the full
    plan's 120 sources, its 364-genome exclusion union and its 324 protected relatives (688
    genomes), and the sources of earlier tune designs.
  - `run_tune_fm.sh` runs, in one systemd unit on FM, prepare, `cluster --stop-after ani` and
    `sim tune` (31 runs per design, no remapping).
  - The rule, applied by `sim tune-select`: a candidate is eligible when C2 >= 0.80 in every
    design and its C1, paired with genome's over the sources both rules answer, is no more than
    0.02 below genome's. Among eligible rules the highest mean C3 (ARI) wins; ties within 0.01
    go to the earlier rule; with no eligible rule, genome stays.
  - Amendment 1 (TUNING.md section 8; decided about 8:30 PM CST, applied from 10:44 PM CST,
    after the harness pilot and before tune1, tune2 or tune3 was prepared; their sources and
    targets had been fixed by plan-only runs at 7:54-7:56 PM CST). As first written, the C1
    gate compared each rule's mean over its own answering sources, so a rule that answered for
    more, harder sources looked worse. The harness pilot's result prompted the change, and the
    paired values on it were known before the decision (recomputed at 8:24 PM CST). On that
    pilot both gates admit genome and refset and choose refset; nbhd-pre-90 and nbhd-pre-80
    move from -0.0454 to -0.0226 against the -0.02 line, and nbhd-pre-80, the pilot's highest
    mean C3 (0.948), would have been chosen had it passed. Review A2 objected that changing the
    gate after the pilot tunes the selection rule on the pilot's outcome; the read arm kept its
    declared row on that ground (8.3), so this amendment is an exception to that standard
    (TUNING.md section 8 records why it was applied). Under the paired gate no gate counts
    gained or lost answers (paired C1 needs only one common cell): such an answer can move the
    score (mean C3), the reported answer rates, pooled C1 and, for a lost answer, paired C1 (a
    source the rule no longer answers at any seed leaves the common cells, so losing exactly the
    answers on which a rule is worse than genome raises it; a gained answer is not a common cell),
    and, when a merge causes it, C2 (purity, gate 0.80). The gate as first written shared this
    blind spot and could reward dropping hard sources. The decision also records what the pooled
    gate would choose (`unpaired_gate`); the paired choice governs. In the decision
    (`TUNE_DECISION.json`, 2026-12-04, 6:59 AM CST) both gates admit all seven rules and choose
    nbhd-pre-85: nbhd-pre-80 had the highest mean C3 (0.8747), nbhd-pre-85 (0.8654) and
    nbhd-post-85 (0.8729) were within 0.01 of it, and nbhd-pre-85 comes first in the order. So
    the user's choice between accepting the paired choice and rejecting Amendment 1 did not
    arise. Each rule's paired C1 used all 38 of genome's cells, so no rule lost a source that
    genome answers.
  - Then cluster.DEFAULT_RULE was switched to the chosen rule, nbhd-pre-85, and README section
    2's line "Chosen rule (A7 (ii))" names it (2026-12-04, 7:00 AM CST; the rest of cluster.py
    is unchanged). `sim preregister` refuses until the decision is bindable, was made under the
    current TUNING.md, tune.py and tuned code, and equals DEFAULT_RULE and the README line; it
    wrote PREREGISTRATION.json (the sign-off) at 7:01 AM CST.
  - The pilots and the full plan are never inputs of the choice. The harness pilot chose
    nothing, but its result prompted Amendment 1, and its numbers are reported in TUNING.md
    section 8.
* **W6c-A review fixes (2026-12-03, about 10:45 PM CST).**
  - cluster.run checks the stored ani stage and then the stored cluster stage before the ani
    stage runs. A rule switch on an existing run is therefore refused before skani runs
    (`--redo cluster` reclusters), and a changed ani input is refused first, with `--redo ani`.
    `--redo ani` or an earlier stage bypasses the skani cache.
  - build_cluster_genomes also writes the source digests when it resumes after a crash between
    its last build and its manifest.
  - Code freeze of the tuning study. `prepare --tune` stamps TUNING.md and tune.py. `sim tune`
    refuses a design whose stamps differ and records the code it ran: cluster.py up to its
    DEFAULT_RULE line, sim.py, score.py and the length study's scorer.py. tune-select requires
    that code to be the same for all three designs and equal to the current files, and records
    it in the decision; `sim preregister` refuses unless the current code still equals it. Only
    the DEFAULT_RULE line may change between the first tune prepare and the sign-off. Because
    `sim tune` re-reads sim.py, score.py and scorer.py for each run's fingerprint, the tuning
    is run from a code snapshot (`tools/code_snapshot.sh`), which no edit of the live tree
    reaches.
  - A tune run's summary records its own seed. A SystemExit inside a run is recorded as a
    failed run. A truth-size mismatch is refused once, before the grid.
  - Every prepare and every tune decision records the sha256 of README sections 1 and 2, and
    the full prepare's check reports a tune decision that changed or is missing.
* **Confusable organisms cannot be separated by top hits when they share their nearest
  references (2026-12-03; recomputed 7:52 PM CST, cluster_sim README A7 (i)).** The nearest
  target is the highest-ANI target in the member's `hits_n500` c100 rows (ties: higher AF_query,
  then lower gid), also computed over the rows with AF_query >= 15
  (`validation/cluster_sim/work/full_plan_a7/groups_nearest.tsv`).
  - All members share one nearest target, at any AF and at AF_query >= 15, in five groups: g1
    Floridanema, g2 Mesoplasma, g3 Vulcanisaeta, g5 Fibrobacter (3 of 3) and g8 Eggerthella
    (ANI 85.1-94.4%, AF_query 26-75%).
  - In g6 Parvimonas the nearest targets differ only through rows with AF_query <= 2.8%; at
    AF_query >= 15 all three share 3387694.3.
  - g7 Nitrosopumilus has distinct nearest targets: 1502295.7 (AF_query 18.4%) and 1410606.48
    (0.44%). They stay distinct at AF_query >= 15 (1502295.7 and 1502291.6, both relatives the
    pair shares).
  - g4 Caldicellulosiruptor has three distinct nearest targets (AF_query 47-59%).

  So 6 of 8 groups share their best reference at AF_query >= 15, and 5 of 8 at any AF. Reads of
  such organisms carry nearly the same top-hit sets. Whether they separate depends on which
  relatives the design leaves among the targets, not on the clustering, and a merged cluster
  gets one genus-level consensus. Pilot2 (the Mesoplasma group, merged) prompted this check.
  The first version of this note (before 7:52 PM CST) had g5 at 2 of 3 members and g7 distinct
  only at AF <= 3%; the recomputation corrects both. Under A7 in the cluster_sim README, C4 is
  a reported diagnostic, not a gate.

### 9.0 Step 8b: the V3 merge in production (`cluster_merge.py`; Andrew, 2026-12-06 ~12:27 PM CST)

> **Left the driver on 2026-12-11** with the k-means clusters it merged: `pipeline.STAGES` no longer
> holds `cluster-merge`, and `clusters_v3/` is a retired stage directory (`runs.RETIRED_STAGE_DIRS`:
> still cleared by `runs.later_stages`). The module and its tests stay.

Andrew: "yes, make V3 production for now and explore other non-reference methods of merging clusters
on their coverage and internal likeness".

* **Why.** At the depth of a real sample, nbhd-pre-85 splits an organism into many clusters
  (cluster_sim FULL: 15.94 eligible clusters per organism present). Raising the seeding threshold
  with depth (V1) loses rare organisms: 78 of 120 lead a cluster, against 95. V3 merges after
  clustering instead, and keeps them: 8.03 per organism, 94 leading, purity 0.871 (0.873), ARI
  0.730 (0.723) (`analysis/depth_rank`, exploratory).
* **What.** Stage `cluster-merge`, after `cluster` in `pipeline.STAGES`.
  * It reads `<run>/clusters/`; the cluster stage must have used nbhd-pre-85.
  * It merges the clusters whose lead genomes (first consensus reference) lie in one ANI-85
    neighbourhood. That is `cluster.merge_by_lead` over `cluster.neighbourhoods`, using the cluster
    stage's own skani table; cluster.py is imported read-only.
  * It rebuilds one genome per built merged cluster in `<run>/clusters_v3/`
    (keys `<sample>__clusterv3.<NNNN>`).
  * cluster-pool pools `clusters_v3/`: the driver passes `--clusters-subdir clusters_v3`.
  * clearinghouse is unchanged: it reads only the no-hit fragments, which the merge does not touch.
* **Check.** On the validated FULL run, the stage reproduces depth-rank's V3 exactly:
  2,203 → 1,032 clusters, 964 eligible, the same partition (`tests/test_cluster_merge.py`).
* **Calibration: `uncalibrated`.** cluster_sim's pass is bound to nbhd-pre-85 without the merge.
  V3's evidence is the exploratory depth-rank study on the same FULL design, not a
  pre-registered test. A pre-registered check of V3 on a fresh simulated design would be needed
  before its genomes carry a calibration label.
* **Next.** Non-reference merges (coverage, composition) are being explored in
  `analysis/cluster_merge/` (bar fixed in its PLAN.md before scoring).

### 9.0a The greedy stage (`greedy.py`; Andrew, 2026-12-11 ~5:16 PM CST: "yes, incorporate the greedy stage")

* **What.** Driver stage `greedy`, after `cluster --stop-after tophits`. It ports, behaviour unchanged, the
  taxfold session's per-sample production chain (`_cpg_prod/run_chain.sh`): MAG targets (the final MAGs and
  their selected step-1 references), step 8's queries mapped on them with step 8's presets and flags,
  `cpg_assign.build_hits` with C0 (must be ≥ 0.99 before the build), `cpg_algos` G1m with the FG genus fold
  (`--prod --half all`, uninformative ignored, censor n 1000), and cpg_pool's step-8 cluster format under
  `<run>/greedy/` (`clusters.tsv`, `fragment_clusters.parquet`, `synth/manifest.json`, `greedy_map.tsv`;
  `summary.json` last). Evidence for building greedy genomes rather than folding their abundance into the
  nearest QC MAG: `analysis/greedy_vs_fold/` (2026-12-12).
* **Keys, not paths.** Each sub-stage (targets, map, hits, build, format) has a record and a key over its
  input files (sha256 below 64 MB, size and mtime_ns above), step 8's fingerprints, its parameters and the
  cluster constants it uses (by value), source stamps of the step-8 functions it calls, and a version per
  sub-stage. A changed key refuses (exit 6) and names `--redo SUB`, checked before a `--redo` removes anything
  (a `--redo` that cannot check an earlier sub-stage, because one before it is unfinished, is refused); removal
  runs from the last sub-stage back, each record first, and an interrupted one is finished by the next run
  without a new check (`greedy/.redo`, written atomically; a corrupted mark redoes every sub-stage). A module changed under an unchanged version is logged and appended to the record's
  `code_seen`, once per new hash.
* **The lane, then step 8.** `pipeline.gate_check(run, "greedy")` = recruit-qc's gate (exit 4), then the
  step-7/8 lane's release of the run (`runs.lane_release`, taxfold's chain rule: its last lane line
  `<S>: rc=0`, no `verify: FAILED` in `<S>.out`; a run without lane lines passes; exit 11, judged before
  step 8, since a run the lane is still in has no finished step 8; the driver also judges it at plan time for
  any plan that runs greedy, whatever runs before it, since no stage changes the lane's files and a plan
  running cluster beside the lane would start a second step 8). The reason names the remedy the lane
  allows (lane.sh, read from `/proc`: `_lane_run_alive`, the running lanes' run lists): wait while a
  process runs the sample, while the lane's full-disk retry will rerun it, or while a running lane's list
  holds it after its current run (and its top hits are missing: the list skips a run with top hits); a held
  (`rc=held`) run, or one whose top hits exist, is checked by hand and released by an appended
  `<S>: rc=0 (cleared by hand: <reason>)`, which taxfold's chain reads too; a run without top hits that no
  lane will reach is rerun through the lane, never beside a running one; a failed verify is released by no
  status line, only by moving `<S>.out` aside after the check. Then `greedy.step8_problems`. A running
  step 8 (a temporary of a live writer in `clusters/work`, or a `mag_pipeline cluster` process on the same
  `clusters/`) is reported alone and exits 10: wait, never redo step 8 meanwhile. Otherwise (exit 5):
  records present and chained, kinds mapped as the pool holds them and both mapped (contigs and read pairs:
  the chain reads both; the driver refuses a plan that runs greedy after a cluster `--no-reads`), today's
  flags in map.json and in the minimap2 logs, top hits and pool made under today's cluster constants, files
  in step 8's write order, no imported PAFs, and every step-6/7 file in `pool.json` `params.inputs`
  unchanged. Temporaries of a dead step 8 (no such pid, or a pid reused by a process started after the
  temporary last changed) are orphans: not refused, listed as `step8_orphans`. REFDB's lineage table must
  exist before anything runs (exit 12, before `greedy/` is made or a `--redo` removes anything; never keyed
  as absent).
* **Inputs during the build.** Every input keyed by the invocation (targets to build) is stamped again after
  the memory wait and after the build; a change (a step-8 redo, a concurrent lineage change) refuses before
  the build or before the publish (exit 6). The source stamps of the step-8 functions are computed once per
  run, right after the imports, and each must be the function's own block in the file on disk (parsed: the
  block's first statement is a def of that name whose span covers the loaded code; an indented block is parsed
  under `if 1:`; `functools.wraps` decorators unwrapped, and a keyed function behind a wrapper without
  `wraps` is refused).
* **Memory.** The build waits (up to `--wait-mem-h` 12 h, then exit 8) for max(6 + 0.35 × fragments / 1e6,
  14.7) GiB + `KEEP_FREE_GB` + the lane's step-8 reserve (50 GB while the step-7/8 lane's current run is in
  step 8 or waiting for memory to start it). CPU only: minimap2 stays on step 8's alignment-score scale and
  the build is single-thread sparse work. numpy's huge-page madvise is off while the build runs
  (`greedy.no_numpy_hugepages`, recorded as `numpy_hugepages`): on FM's fragmented memory each huge-page
  fault compacted memory synchronously, and R2_C_D2's build took 3720 s with it against 475 s without,
  with identical outputs (PLAN.md, "The build's speed").
* **Placement.** `greedy/`, `pool/` and `clearinghouse/` are made beside a symlinked `clusters/`
  (`runs.place_beside_clusters`); every temporary is inside `greedy/`; one stage per run (`greedy/.lock`,
  exit 9).
* **Format version 2: the no-hit rules** (landing 2; Andrew 2026-12-16, 12:26 PM CST: "yes, A1" and "yes, B1").
  Step 8 calls a fragment `no_hit` when its best step-8 score is ≤ 0, but the build's hits keep every
  alignment with matched bases > 0, so the build can place a fragment step 8 found nothing for.
  `fragment_clusters.parquet` keeps step 8's status and adds `nohit_route` (null unless `no_hit`):
  `residual`; `residual_from_greedy` (B1: placed on a live greedy genome, whose membership it loses; the
  genome stays, and one left without members is NOT_ASSESSABLE in cluster-pool); `a1_credited` (A1: placed on
  a MAG target, and its own alignment to that MAG clears the bar: credited to the MAG as a separate, flagged
  count, never step 6's RECRUITED or CLUSTER_CREDIT, and no clearinghouse query); `residual_mag_below_bar`,
  `residual_mag_no_bar`, `residual_mag_gate_reverted`. The evidence is the build's own: `stage/hits.npz` rows
  of source 1 whose genome is the placed MAG itself, matched bases m and alignment columns c summed per
  (fragment, MAG). The bar is four constants in `a1_bar.py`, read at call time through cpg_pool: a contig at
  c ≥ `A1_CONTIG_MIN_COLS` (500); a read pair at `A1_PAIR_BAR` (0.80, 0.96): c ≥ 0.80 × its length (both
  mates) and m ≥ 0.96 × c (Andrew 2026-12-16, 1:58 PM CST); no F1 bar. Two switches are one constant each and
  off: `A1_CONTIG_MIN_IDENTITY` (None; m ≥ floor × c for contigs) and `A1_EXCLUDE_GATE_REVERTED` (False; a
  contig that step 6's gate reverted from that same MAG is not credited). Any A1 flip is one line of
  `a1_bar.py`, which holds only the four constants and is outside the sub-stages' code digests: the bar's
  values are in the format key (`params.nohit_rules.a1`), so a flip changes that key only, needs no
  `VERSIONS` bump and no golden regeneration (the toy test pins its own bar), and costs `greedy --redo
  format`, then the export and reads profiles, but no rebuild, QC or poplar search. New outputs:
  `mag_credit.tsv` (one row per MAG target, zeros included) and `a1_fragments.parquet` (every MAG-placed
  no-hit fragment, its evidence and route); `summary.json` records the bar (`params.nohit_rules.a1`) and
  `counts.a1`, `counts.nohit_route`, `counts.nohit_removed_from_genomes`. R2_C_D2 (the format on the stage's
  build version 1, scratch, 2026-12-16): 1,484 of 2,281 MAG-placed no-hit contigs credited, over 39 MAGs,
  and 361 of 58,751 read pairs; B1 takes 100 contigs and 106 pairs out of 186 genomes. taxfold's `cpg_pool
  shadow` keeps format version 1 unless `--nohit-rules`.
* **Versions and the driver** (landing 2). `greedy.VERSIONS` build 2 (amendment 11: `--stop-tol 0.001`,
  Andrew 2026-12-16) and format 2. A stage recorded done is checked against today's versions
  (`pipeline._done_but_stale`): greedy on an older build or format is refused at plan time, naming `--redo
  greedy --args 'greedy=--redo build|format'`, and so is greedy whose recorded A1 bar
  (`summary.json` `params.nohit_rules.a1`) is not today's `a1_bar.py` (`--redo format`; `pipeline.greedy_a1_stale`,
  `greedy_redo_hint`, which cluster-pool's and the clearinghouse's own refusals also name). cluster-pool made
  from another greedy key (`pool/manifest.json` `_meta.greedy_key`) runs again, and so does the clearinghouse
  when its export is unreadable, below version 2, or stamped with inputs that are no longer the files on disk
  (a greedy redo under a done export). `--adopt` takes greedy only at today's versions and A1 bar,
  cluster-pool only at the current greedy key, the clearinghouse only at export version 2 with the route
  column, current inputs and, with read pairs, both profiles made against today's databases (path and size).
  `OUTPUTS` adds `greedy/mag_credit.tsv` and `pool/greedy_fold.tsv`.
* **The redo lane and its gate.** `analysis/greedy_stage/greedy_lane_redo.sh <tag> <list> <build|format>
  <shadow|saved>` runs, from a code snapshot, `pipeline run --adopt --redo greedy --until clearinghouse --args
  'greedy=--redo <mode>' --args 'clearinghouse=--hits-from SRC'`, after a dry run whose plan must skip every
  earlier stage. A build redo admits a sample only with taxfold's parity row (the amendment-11 redo gate,
  Andrew 2026-12-16: `parity_exact` true, no `parity_failures`), or, for R2_restored_H2O and SF2_A_H2O, while
  their tol-None copies exist. No run starts while taxfold's parity comparison (`compare_old_new`, matched by
  `GREEDY_REDO_BUSY`) is running, since taxfold's watcher does not see this launcher; every Python call runs
  with `PYTHONDONTWRITEBYTECODE=1`, so the checksummed snapshot stays as it was. After each run
  `analysis/greedy_stage/landing2_gate.py` recounts A1 and B1 without importing the package (from the build,
  the evidence and step 8's top hits) and checks the format, the pool's join and keys and the export against
  the recount; with hits from the chain shadow it is also given that shadow's GTDB-only profile
  (`--control-profile`) and, when no read pair is A1-credited, requires the run's control to equal it with
  column 1 (Sample_file, the run's own path) dropped. A failed gate stops the lane. `compare_chain.py` refuses
  (exit 3) a run off the chain's versions (build 1, format 1).
* **Status.** The framework, checks, driver wiring and sub-stage bodies (ported from taxfold's committed
  production path) are in. On R2_C_D2 (2026-12-15) every output equals taxfold's chain, and so do
  cluster-pool's QC and clearinghouse export downstream (`analysis/greedy_stage/PLAN.md`, Verification 2).
  Taxfold's chain keeps running for lane runs until the switch-over, which is coordinated with the taxfold
  owner (PLAN, "Switch-over").

### 9.1 After step 9: the pool and the clearinghouse (decision 8 and a request, 2026-12-05)

* **`cluster-pool`** (`cluster_pool.py`; Andrew's decision 8). Every built cluster genome is QC'd
  like a MAG on its member contigs (one bin per cluster; `qc.run_checkm2`, `qc.run_gunc`,
  `qc.qc_rows`, so the thresholds are the MAGs': KEEP = completeness ≥ 50, contamination < 10,
  GUNC pass; HQ ≥ 90 / < 5; the MAGs' CheckM1 floor of 2026-12-24 is not applied here). Outcomes: POOLED_HQ, POOLED_MQ, FAILED_QC, NOT_ASSESSABLE (reads
  only). Flags on every row: `on_mag_reference:<mag>` (a top-hit reference credits that MAG in
  step 6) and `same_references_as:<mag>` (built from exactly the MAG's reference set). Flagged
  clusters are pooled when they pass, and so are unflagged ones (Andrew confirmed both on
  2026-12-05, 11:20 PM CST). Writes `<run>/pool/` only; `pool/manifest.json` is the sample's
  pool: the KEEP MAGs of `final/` plus the pooled cluster genomes.
  * Fold labels (decision B, Andrew 2026-12-16: "build greedy genomes and only fold them if they fail QC";
    folds are labels). With `--clusters-subdir greedy`, cluster-pool refuses a greedy table that is not at
    format version 2 with the route column (`greedy --redo format`), records the greedy key in
    `_meta.greedy_key`, and writes `pool/greedy_fold.tsv` and `.json` (`greedy_fold.py`): `fold_candidate`
    (greedy_map.tsv's fold_outcome 'fold'), `effective_fold` (a candidate whose QC outcome is in
    `greedy_fold.FOLD_FAIL_OUTCOMES`, FAILED_QC or NOT_ASSESSABLE), `folded` (= effective_fold, a flag only:
    the genome is kept, nothing is removed or re-credited), `targets_in_pool` (all, some or none of its fold
    targets are pool MAGs) and `fold_status` (not_candidate, kept:qc_passed, folds,
    folds:no_pooled_target). A join guard writes no labels when greedy_map.tsv and cluster_qc.tsv disagree on
    the genomes, their references or their member counts. `cluster-pool --labels-only` relabels from the
    existing QC and writes only the two label files. `analysis/greedy_stage/fold_labels_chain.py` labels
    taxfold's chain shadows the same way (27 shadows, build version 1: 2,375 candidates, 2,238 FAILED_QC and
    137 NOT_ASSESSABLE, so every one folds; 440 of them have no pooled target).
* MAG and cluster genomes are the same kind of probabilistic genome (Andrew, 2026-12-05: "cluster
  genomes should be a probabilistic genome just the same as MAG-sourced probabilistic genomes").
  Both are built by `synth.build` (the fast builder, BV-BRC annotation). A feature's probability
  is k/n over the genome's references: one reference for a MAG, 1 to 5 consensus references for
  a cluster. Every manifest entry carries `genome_path` (the probabilistic genome), the KBase
  object path in `genome_object_path`, the references in `genomes`, and `n_references`. A MAG
  whose step 1 abstained has none of them.
* **`clearinghouse`** (`clearinghouse.py`). Step 8's `no_hit` contigs (skani, step 7's call
  rule: AF_query ≥ 50, tiers 95 / 85 / 80) and read pairs (sylph 1.0.0 `profile -u`) are searched
  against GTDB r232 species representatives and the 78,132 novel representatives: genomes outside
  GTDB r220 species (the set was built on 2026-10-04 against r220; about 29% of them now fall inside
  a GTDB r232 species). Calls are recorded in `<run>/clearinghouse/`; REFDB, the clusters and the
  genomes are unchanged. The skani databases are on poplar, so `export` writes the queries and a
  script for that host, and `summarize` reads the hit tables copied back.
  * Export version 2 (landing 2, 2026-12-16). A no-hit fragment whose `nohit_route` is in
    `cpg_pool.CLEARINGHOUSE_SKIP_ROUTES` (`a1_credited`: credited to its MAG) is no query; the greedy
    table must be at greedy format version 2 and carry the column, else the export refuses (`greedy
    --redo format`, or `--redo build` when the build is older too). A `clusters/` table without the column
    (step 8's, or taxfold's version-1 shadows) gives a version-1 export: `export_version` 1, every no-hit
    fragment a query, only the GTDB-only reads profile, and none of version 2's summary blocks.
    `export.json` adds `export_version`, `rule`, `contigs_sha256_all_nohit` (the version-1 query set)
    and its FASTA's file sha, the skipped counts and `hits` (kept, searched_sha256; an import rewrites it
    with its source and time). `local` checks the reads' databases and reference tables before it exports.
  * Hit tables searched with this export's queries or with every no-hit contig are kept whole as a
    subset (`contigs/hits_searched.json`); summarize scores only `queries.fa`'s names. Other tables
    are deleted, and `contig_calls.tsv` is kept only for the same queries and export version. `import-hits --run-dir R --from DIR` (and `local --hits-from DIR`) copies tables
    searched elsewhere (a shadow's `clearinghouse/contigs`, `hits_saved/<S>`) after five checks: the
    source export is this sample's and names one of the two query sets, its `queries.fa` or
    `queries.fa.sha256` matches, the counts agree, both tables name only those queries and the log
    says `done <db> rc=0`, and no `R2A_B_H2O.v2` path.
  * Reads: one sketch (`-t 12`, `SKETCH_THREADS`: the thread count sets the sketch's k-mers), two profiles
    (`profile_gtdb_r232.tsv`, unchanged, the control: equal to the chain's except column 1, Sample_file, the
    run's own path, when no pair is A1-credited; compare with `cut -f2-`; `profile_joint.tsv`, GTDB r232 + the
    novel representatives in one call, never compared row by row: its row order is not stable). Each call
    must load exactly the expected database sizes and name no genome twice. The summary's `reads` keeps the
    GTDB keys and adds `version` 2 and `joint`: shares by database, by novel source, by self_derived and by
    r232 twin (`reads/read_taxonomy.tsv` per genome). The r232 split has three named buckets (`gtdb_r232`,
    `novel_reps_with_r232_twin`, `novel_reps_beyond_r232`) plus `novel_reps_twin_unresolved` (novel reps
    whose census genome is not an r232 genome: 61 of 78,132, none detected on R2_C_D2 or SF2_A_H2O);
    `r232_split_sum_pct` is the four shares' sum before rounding and equals `share_pct`, and
    `r232_split_note` says so. A novel-only profile is one line in `PROFILES`.
  * Taxonomy: `contig_calls.tsv` adds the best reference per database, the best database and ANI,
    `gtdb_taxonomy` (the GTDB r232 lineage cut at the call's tier) and `taxonomy_status`. A novel
    representative has no GTDB record; one with an r232 twin (`reference_maps/clearinghouse_r232_twins.tsv.gz`,
    skani ANI ≥ 95 to a GTDB r232 genome) gets the twin species' lineage (`novel_rep:r232_twin`),
    others none (`novel_rep:lineage_unavailable`). On read rows every novel representative stays null
    and `novel_rep:lineage_unavailable`; the joint block's r232 split reads the twin table.
    `reference_maps/clearinghouse_self_derived.tsv.gz`
    flags references derived from the salterns samples (1 / 0 / unchecked); both tables are built by
    `analysis/greedy_stage/build_self_derived.py` and `build_r232_twins.py`, with every input's sha256 and
    path; the twin table's inputs (the clearinghouse census `rep_to_gtdb95.tsv` and GTDB r232's two taxonomy
    tables, CC BY-SA 4.0) are kept in `reference_maps/raw/clearinghouse_r232_twins/`, its defaults.
* Both are driver stages after `greedy` (since 2026-12-11; after `cluster` from 2026-12-05) and read the greedy
  genomes: the driver passes `--clusters-subdir greedy` to both. clearinghouse's no-hit fragments are step 8's
  (`clusters/work`); the subdir only names the cluster table it reads. `cluster-pool` runs as
  above. `clearinghouse` runs `clearinghouse local` (export, the sylph reads profiles against
  `MAGP_CH_SYLPH_DB` and `MAGP_CH_SYLPH_NOVEL_DB`, and the summary); its contig search stays a poplar
  batch, or `--hits-from` imports tables already searched. Run alone after a
  `cluster --no-reads` (the driver no longer reaches it then: greedy needs read pairs), it has no
  no-hit pairs, so the reads part is skipped.

## 10. Compute placement

* Steps 1–5 and 6–9 on FM (GTDB skani DB, QC envs and data are local). CPU only: every
  `mag_read_lca` call passes `--backend cpu` (no GPU jobs on FM until the PSU is replaced).
* CheckM2 ≈ 15 GB, GUNC ≈ 9 GB, skani search ≈ 12 GB (the pilot loop peaked at 11.9 GB);
  CheckM1 runs only at the end, with one pplacer thread (14.3 GB measured; ≈ 73 GB with the
  rollout's 4 threads), keeping ≥ 40 GB free; `checkm1-fixed` places nothing (no pplacer).
* Read-scale mapping against REFDB (≈ 35 Gbp) uses a split minimap2 index on FM or runs on
  poplar (≤ 32 threads per job, `nice`, tmux, `/scratch1/afreiburger`).

## 11. Never

* Never edit `mag_read_lca.py` (its species-group fix is in flight); import or call it.
* Never write into `rollout/`, `qc/new/`, `mags_kept/` or the shared `bvbrc_cache/`.
* Never widen the step-1 selection by default (n = 1 is reported as such).
* Never run `mag_read_lca` on FM without `--backend cpu`; never run GPU work on FM.
* Never build the 33 Gbp panel minimap2 index whole on FM.
* Never use the builders' `--hits` path or 16S DEFAULT_KNOBS for MAGs or fragments.
* Never use RefSeq features from BV-BRC (PATRIC annotation only).
* Never commit or push unless the user asks.

## 12. Open decisions (defaults in force until the user says otherwise)

* Refine rule (decision 1), decided 2026-12-06: combined:031 (`--rule combined --param
  delta_matches=0.2 --param noown_median_slack=0.05`; `tools/refine_lane.sh`). First for the 18
  GPU-route salterns samples (about 9:20 AM CST), then for all 39 "for equitable comparison" (about
  10:05 AM CST, relayed by the salterns session). That includes the pilot sample, as
  `salterns_all/R2A_B_H2O.combined_031`. `contig_audit.DEFAULT_RULE` and `DEFAULT_PARAMS` are
  unchanged.

* Step-7 floor metric: paired conditional gene-capture F1 vs V4 `exclude_0.987` (d100 union),
  non-inferiority margin 0.02 (section 8.1).
* Selection breadth: n = 1 reference per MAG (p = 1.0); a wider selection is available with
  `--knob` but is off.
* Read recruitment changes abundance credit only; reads are not assembled into MAGs.
* Novel-organism database membership, decided 2026-12-08 (Andrew, about 10:20 AM CST): C + B-self
  ("by far best captures the experimental system"), i.e. `novel-db build --stage final
  --include-b-self`: 335 final-stage MAGs (77 C + 258 B-self; RULE.md Amendment 2). Taxonomy from
  GTDB-Tk 2.8.0 / R232 run on the members themselves (`tools/novel_db_gtdbtk.sh`; never joined by bin
  name). The novel organisms go to KBDL for Chris Henry to review.
* Read credit to a MAG's probabilistic genome, decided 2026-12-08 (same message): two separately
  accounted tiers. A "precise" tier whose identity threshold is calibrated by maximizing MAG quality,
  and a "lower" tier whose threshold is calibrated by maximizing read capture, for abundance
  accounting. The calibration objectives are formalized and declared before any run
  (analysis/read_credit_tiers/); step 8 production on the salterns runs stays held until the tiers
  are implemented, because they redefine "uncredited reads".
* Read-credit tier objectives, confirmed 2026-12-08 ~11:15 AM CST (Andrew: "yes, I agree with your approaches for
  using the standard MAG quality score as the basis for determining the precise threshold and the more correct than
  not threshold for the lower bound, given that the reads go to the best fitting MAG among all of the hits"):
  t_P = argmax c(t) − 5·f(t); t_L = argmax over t < t_P of net capture [c(t) − c(t_P)] − [f(t) − f(t_P)]; a pair is
  credited only to the leaf of its best hit among all hits (a tie across leaves credits nobody), as step 6 does now.
  Design and truth arms: analysis/read_credit_tiers/README.md.
* Read-credit tier calibration, extension (option C), approved 2026-12-08 ~1:35 PM CST (Andrew: "yes, proceed with
  option c and report back with those results"). The first six runs gave t_P 0.96 / t_L 0.94 under the frozen pooled
  rule, but false credit from congeners pointed higher. The 31 other runs were added under a rule frozen before their
  output (README §9): worst case over congener / distant strata. It gave 0.98 / 0.96, but the congener-count guard
  fired (17 < 20). Result in README §10; the thresholds to implement are Andrew's choice.
* Read-credit thresholds ADOPTED 2026-12-08 ~7:35 PM CST (Andrew: "yes adopt the .98/.96 threshold ratio"): t_P = 0.98,
  t_L = 0.96 (README §10, the worst-case rule, with the congener-count guard on record). Implementation (README §11):
  cluster.py stays frozen and defines step 8's pool by status. So step 6 marks a P or L pair RECRUITED, and a new
  read_assignments column credit_tier (P / L) keeps the two apart for abundance accounting. RECRUITED now means "credited
  at P or L", no longer "species-leaf call at 0.995". Step 8's hold ends when the tiers are in place; launching it is
  Andrew's call.
