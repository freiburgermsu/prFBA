# Novel-MAG database rebuilt from the adopted runs (Q1 b): plan, declared before any step runs

Written 2026-12-30, about 11:15 PM CST. Nothing below has been run: no query list of the adopted runs, no search, and no
class has been computed for this plan.

## Decision

- **Andrew, 10:39 PM CST** (a human turn in the leads session's transcript, line 7611): "1) go w b."
  - He answered Q1 as put at 8:43 PM CST (line 6667): "(b) rebuild from the adopted set into a new folder and keep the
    old".
- The paper session holds its lines on the 485 abstained MAGs and on the 335 self-annotated genomes until this rebuild
  reports.
  - The 485 lines are ~119, 2841–2844 and 3175.
  - The 335 lines are 544–546, 703 and 2738.
- **Not decided here:** switching any reader to the new folder. Downstream readers stay on `runs/novel_mag_db`:
  - the RASTtk and string sessions;
  - `novel_mag_pgenome`;
  - `presentations/overview_clearinghouse.py`;
  - `reference_maps/clearinghouse_self_derived.json`.
- **The KBase addendum (Q2)** starts only after this rebuild is verified (C1–C6 below).

## Folders

- **New:** `runs/novel_mag_db_adopted/`, with the same layout as `runs/novel_mag_db`. Every `novel-db` call passes
  `--out runs/novel_mag_db_adopted`, because every subcommand defaults to the old folder.
- **Old:** `runs/novel_mag_db/` is read only. Its search caches, provenance table, RAST caches and GTDB-Tk output may be
  read or copied, never written. Its tree hash is taken before the first step and after the last (C5).
- **Never written:** `cache/`, the adopted runs, the shared caches, and the old KBDL folder `runs/novel_mag_db/kbdl/`.

## Queries (the count is checked before any search)

- **Source:** the adopted set, `adopted.runs()`, after `adopted verify` passes. That is 38 `salterns_rf/<S>.rf_merged`
  plus `salterns_all/SF2_C_D1.combined_031`.
- **Abstained MAGs:** the `abstained` entries of each run's `final/manifest.json`.
  - FASTA: `final/bins/<mag>.fa`.
  - keep, hq, completeness and contamination: that run's `final/refine_summary.tsv`, columns `_final`.
- **Status check:** `collect("final")` reads the lane status files of `salterns_all`, which `salterns_rf` does not have.
  A collector for the adopted set therefore reads `adopted.runs()` in their place. It writes no status file anywhere.
- **C0, inputs:** the count must be 553 queries.
  - 425 of them must have their sha256 among the 485 final queries of 12-08 (`runs/novel_mag_db/final/queries.tsv`).
  - 128 must be new.
  - These are the cut-over plan's counts (`analysis/cutover_2026-12-30/PLAN.md`). Any other count stops the rebuild
    before any search, and it is reported.

## Search

The rule is unchanged (`analysis/novel_mags/RULE.md`, the rule and amendments 1–2):
- skani 0.3.2, brute force (`--no-marker-index`), `-n 100 --min-af 0`, against `gtdb_r232` and `novel_reps`;
- then `search-keep` against the 60,154 genomes kept by the full search
  (`/mnt/warm/clearinghouse_full_2026-12-06/keep_skani`).

1. **The 425 already searched:** their cache files are copied into the new folder, unchanged and keyed by sha256, with
   a sha256 list. The search is keyed by the FASTA's sha256, so an identical FASTA gives identical rows.
2. **The 128 new queries:** searched against the two representative databases and the kept genomes.
3. **The residual of Amendment 2, item 3.**
   - That item's reason why the kept genomes are enough holds only for a bin made of contigs that sat inside the 1,394
     iteration-0 bins the full search saw (`runs/novel_mag_db/clearinghouse_full/magdb_iter0_all.manifest.tsv`).
   - The adopted runs include genomes re-binned from contigs outside the 12-08 MAGs (refine-first), so some of the 128
     may hold contigs the full search never saw.
   - **Measured first:** for each of the 553, the bp of its contigs found in none of the 1,394 iteration-0 bins. A
     contig matches by sequence sha256, not by name alone.
   - **Declared rule:** every query with residual > 0 bp gets the full clearinghouse search.
     - It uses the same tool (`tools/clearinghouse_full_remote.py`) against all 59,123 KBDL archives, on poplar, nice
       19, 16 workers × 2 threads (32 threads, within the 160-thread cap).
     - The MAG database is a new one, made only of these queries.
     - The 12-06 run took about 11 h.
     - Its hits join the search as in Amendment 2. Its kept genomes are read only for these queries.
   - Queries with residual 0 are covered by the kept genomes, as in 12-08.
   - The residual counts (queries, bp) are reported either way.

## Provenance, classes, membership

- **Provenance:** self-derived is defined as in Amendment 2. Lookups run only for hit genomes not already in
  `runs/novel_mag_db/provenance.tsv`, which is copied in as is.
  - Lookups send only public accession or catalog ids: NCBI and ENA BioSample, the SPIRE metadata copy, the MGnify
    API. No MAG sequence or name leaves FM.
- **Classes:** A, B, B-self and C as in Amendment 2. Class A resolves through step 1's map
  (`reference_maps/gtdb_r226_acc_to_bvbrc.tsv.gz`) or a numeric BV-BRC id, as declared.
  - Both readings are reported, as before.
- **A second reading, reported only:** class A again, with the 12-23 BioSample-plus-length and sequence-hash matches as
  an extra resolution route. These are the matches the paper's gap sweep found: 53 of 163 independent class-B
  references are 41 BV-BRC genomes. Copies of its files are in
  `analysis/map67_2026-12-30/gap_sweep_2026-12-23/`.
  - This gives the paper the class-A recount on the 553 (12-08: 67 of 485).
  - It decides no membership. Andrew's "6) yes" (10:51 PM CST) is for extending step 1's map, which is a separate plan.
    If step 1 is rerun for these MAGs, the ones that gain a reference leave the abstained set, and this database would
    be rebuilt again.
- **Membership:** classes C and B-self, as in the 12-08 database (335 = 77 C + 258 B-self).

## Genomes

- **Genes:** Prodigal 2.6.3 `-p meta -g 11`, as before.
- **Function names:** the local RASTtk container on poplar (rootless podman, offline), as for the 335 on 12-24
  (`funcvote_rast/LOCAL_RASTTK_RUN_PLAN.md`; the mag335 scripts).
  - Proteins already named in the old folder's caches keep those names.
  - New proteins are named only by the local RASTtk. `novel-db annotate` is never run with `--allow-public-server`:
    unpublished MAG proteins never go to SEED's public server.
  - kmer_v1 names carry their warning, as before.
- **Taxonomy:** GTDB-Tk r232 on FM for new members. Members already in `runs/novel_mag_db/gtdbtk` are matched by
  sha256 and copied.
- **Build:** genome JSONs, the skani sketch database, species clusters (ANI ≥ 95, AF ≥ 50 both ways, in order of
  completeness − 5 × contamination) and the manifest, all in the new folder.

## Criteria (declared now)

- **C0:** 553 / 425 / 128 inputs, as above.
- **C1:** each of the 425 carried-over queries gets its 12-08 class under both readings. Same FASTA and same caches
  should give the same class. A difference stops the build and is reported.
- **C2:** of the 335 old members, the 289 still in the adopted set keep their genome id (`genome_id(sha256)`).
  - Their features, proteins, function names and taxonomy must equal the old genome JSONs.
  - CheckM2 fields may differ: they come from the adopted runs' summaries. Every difference is listed.
- **C3:** the 46 old members not in the adopted set (29 withdrawn, 17 trimmed) are not members. They are listed.
- **C4:** no protein went to a public annotation server (the RASTtk records), and no write went outside the new folder
  and poplar scratch.
- **C5:** the tree hash of `runs/novel_mag_db/` is unchanged, and `adopted verify` passes before and after.
- **C6:** the acceptance checks of 12-08 are repeated for the new searches. These are K0 (every keep hit id is in
  `refs_archive.tsv`), K1 (bare-FASTA exclusions) and K2 (the control: the 425's qualifying hits reappear). A full
  poplar search also repeats Amendment 2, item 4: every archive done, and the positive control.

## Reported to the paper

- The abstained count with its KEEP and HQ splits.
- The classes in both readings.
- Class C, with KEEP and HQ.
- The class-A second reading.
- The new self-annotated database's statistics, computed the way the paper's current figures were:
  - Prodigal genetic-code counts;
  - the share of genes named by RAST, with its median;
  - genes named only by kmer_v1;
  - species clusters.
- Every number goes with its record path.

## Compute

- **CPU only.** skani, Prodigal, GTDB-Tk's tools and RASTtk have no GPU path in our stack.
- **Where it runs:**
  - skani and GTDB-Tk on FM, which holds the databases. They start only while FM keeps 20 GB free.
  - The full search and RASTtk on poplar, within its cap, after a check of its load.
- **Order:** the rebuild starts after tonight's FMX and cold-trial work leaves FM's CPU.
