# RASTtk function names outside BV-BRC: scripts

Three questions, one folder each, plus the checks:

| Folder | Question | Result document (in `funcvote_rast/`) |
|---|---|---|
| `venue_pilot/` | Does the public SEED server give BV-BRC's own function names? | `VENUE_VALIDATION_RESULT.md` (design: `VENUE_VALIDATION_DESIGN.md`) |
| `local_rasttk/` | Does RASTtk in our own container give them too? | `LOCAL_RASTTK_RESULT.md` |
| `run/` | Function names for 84,741 representatives that had none | `LOCAL_RASTTK_RUN_RESULT.md` (plan: `LOCAL_RASTTK_RUN_PLAN.md`) |
| `full_check/` | Is that result complete and right? | the "Checks" table in the same document |
| `mag335/` | New names for our 335 self-annotated MAGs | `MAG335_LOCAL_RASTTK_RESULT.md` |

`SEED_ROUTE_RESULT.md` compares the fast SEED route with the full pipeline; its scripts are in `funcvote_rast/scripts/strings/fvwf/`.

Everything runs on CPU, because RASTtk has no GPU version. Only the hash lookups in `full_check/check.py` and `check2.py` use a GPU.

## Before you start

**Where the files go.** The scripts look for each other and for their data in fixed folders:

| Here | Copy to |
|---|---|
| `venue_pilot/*.py` | `~/prfba_funcvote/venue_pilot/scripts/` |
| `venue_pilot/inputs/` | `~/prfba_funcvote/venue_pilot/inputs/` |
| `local_rasttk/*.py` | `~/prfba_funcvote/venue_pilot/local_rasttk/scripts/` |
| `local_rasttk/bin/`, `local_rasttk/cfg/`, `run/` | `$RASTTK_ROOT/bin/`, `cfg/`, `run/` on the server |
| `full_check/` | `~/prfba_funcvote/scale_plan/full_check/` |
| `mag335/` | `~/prfba_funcvote/mag335_local/` |

`fetch_fv1.py` (BV-BRC downloads) belongs in `~/prfba_funcvote/scripts/`; it is in `funcvote_rast/scripts/strings/scripts/`.

**Variables on the server.** Export them first:

| Variable | Meaning |
|---|---|
| `RASTTK_ROOT` | work folder on a large disk (about 300 GB for the full run) |
| `RASTTK_SCRATCH` | folder on a fast local disk (container image, lookup tables) |
| `RASTTK_PYTHON` | Python with pandas, pyarrow, numpy, pyrodigal and Biopython |
| `KBDL_OBJECTS` | folder of the KBDL genome archives |
| `KMER_URL` | address of `kmer.tgz`, the 28.4 GB of k-mer data for KBase's RASTtk container |

## 1. SEED server against BV-BRC (`venue_pilot/`)

1. `select_sample.py` draws the 40 genomes. The draw is saved in `inputs/sample.tsv`.
2. `run_layerA.py` gets each genome's proteins from BV-BRC and runs routes A1 and A2 (`bvbrc_proteins.py`, `seed_proteins.py`).
3. `run_layerB1.py` runs route B1, the full pipeline from contigs (`seed_full.py`). Genome 3066321.3 uses genetic code 4: run `seed_full.run("3066321.3", sci=<its name>, gc=4)` for it by hand.
4. `noise_floor.py` looks 500 proteins up in all of BV-BRC.
5. `score_venues.py` writes `results/scores.json`.
6. `run_kmer_v1.py` adds routes A3 and A4 and writes `results/kmer_v1_posthoc.json`.

BV-BRC and the SEED server change over time, so a repeat may differ slightly. Only public genomes were sent.

## 2. RASTtk in our own container (`local_rasttk/`)

1. Get the image: `bin/pod pull docker.io/kbase/rast_base:1.9.1`.
2. `bin/get_kmer.sh` downloads the k-mer data. Unpack it into `$RASTTK_ROOT/data/x/`, then copy `V2Data` and `Release70/Merged` to `$RASTTK_SCRATCH/rasttk_kmer/` (same subfolders).
3. `cfg/make_impl.sh` and `run/patched/make.sh` write five corrected program files from the image's own files. Each prints what it changes.
4. `names.py`, then `make_inputs.py <genome ids>`, write the inputs. Copy them to `$RASTTK_ROOT/in/`.
5. `bin/pilot40.sh` annotates the 40 genomes, from proteins and from contigs. `bin/run_local.sh` does a few, `bin/pool.sh` a long list.
6. `seed_a3_named.py` runs the SEED route again with the real organism names (A3n).
7. `score_local.py` writes `results/scores_local.json`.

`bin/scale_test.sh` measured the speed with 8, 16 and 32 containers.

The first 40-genome runs used the image without the four files in `run/patched/`. They only make a crash visible and don't change names.

## 3. The 84,741 genomes (`run/`)

`RUNBOOK.md` has every command, with checks, stopping and resuming. In short:

`jobs.py` (list of genomes) → `fetch_fasta.py` (56 genomes from NCBI) → `extract.py` (genes to proteins) → `pack.py` (distinct proteins, 20,000 to a file) → `annotate.sh` (containers) → `collect.py` (one table, and proof that nothing is missing).

- `full_chain.sh` runs everything from `extract.py` on. It took 4 h 50 min with 16 containers.
- `annotate.sh` uses `pool.sh`, `in_worker.sh`, `reduce.pl`, `guard.sh` and `tables.sha256`.
- `rehearsal/` holds the 1,070-genome test: the sample, a second translation with Biopython, a comparison of two runs, and the shares of named genes.

## 4. Checks of the result (`full_check/`)

1. `check.py`, then `check2.py`: every gene has a row, counts per genome, a separate extraction, and the rehearsal. Output: `results/check.json`.
2. `followup.py` lists the 339 proteins that differ from the separate extraction. `ambig.py` shows that all of them have ambiguous bases (input `diff.tsv`).
3. `packs.py` counts names per pack. The 60 packs in `recheck_packs.tsv` were annotated a second time.
4. `review_claims/` (first reviewer): run the scripts in alphabetical order inside that folder, because the early ones write files that later ones need. Run `l_contigs.py` from `~/prfba_funcvote/scale_plan/`.
5. `review_numbers/` (second reviewer): `scan.py`, then `extract_cmp.py`, the latter from `~/prfba_funcvote/scale_plan/`.

Lists to use before working with the names: `results/leave_out_candidates.tsv`, `low_vs_family.tsv` and `near_identical_pairs.tsv`. `k_more.py` writes `low_vs_family.tsv`. No script here writes the other two: they hold what `check2.py` and `k_more.py` print.

## 5. The 335 MAGs (`mag335/`)

1. `build_input.py` writes the packs (`INPUT_FORMAT.md`), and `check_input.py` checks them. Protein ids are checksums, so no MAG name leaves the machine.
2. On the server: `run/annotate.sh`, then `run/collect_packs.py`. Copy `functions.parquet` to `mag335_local/out/`.
3. `compare.py` compares old and new names (totals in `results/summary.json`). `test_compare.py` tests it on made-up names.
4. `replacement/build_table.py` and `check_table.py` make and check the table for the MAG pipeline (`replacement/README.md`).

- `function_strings.py` is on the branch `fv-strings`; the scripts expect it in `~/Documents/prFBA-fv`.
- The new table is installed since 2026-12-24. To repeat the comparison, give `compare.py --old` the backup in `mag_pipeline/runs/novel_mag_db/pre_localrasttk_2026-12-24/`. `check_input.py` and `build_table.py` also need the old table.

## Not in the repository

- **The scripts that built the list of 85,121 representatives.** The list itself is in `worklist/` (below).
- **The separate extraction** that `check.py`, `followup.py`, `i_checks.py`, `j_code425.py` and `extract_cmp.py` read (`scale_plan/verify1/`).
- **The result tables** (17 GB on FM), all sequences, and the tables per gene of the 335 MAGs.
- **A comparison with an existing RAST annotation of GTDB proteins.** It was left out of `check.py`, `check2.py`, `i_checks.py`, `scan.py` and `quality.py`.
- **The scripts that tested failures** (stopped containers, damaged files). Run such tests only inside a container.

**Two paths to add by hand:** `mag335/build_input.py` and `test_compare.py` read a copy of `run/` at `~/prfba_funcvote/scale_plan/run`, and `full_check/ambig.py` reads `$RASTTK_ROOT/plan/recheck/diff.tsv` (staged here as part of `full_check/`).

## The list of genomes

`worklist/worklist_public.tsv.gz` is the list of the 85,121 representatives (one row per genome, 57 columns): source collection, size, taxonomy and its source, genetic code and how it was chosen, gene-call counts, and annotated relatives. `jobs.py` reads it directly:

    python run/jobs.py worklist/worklist_public.tsv.gz RUN/jobs.parquet      # from funcvote_rast/scripts/rasttk/

It gives the job list of the full run exactly: the same 84,741 genomes with the same genetic code, gene-call route, expected size and expected gene count.

Changed from the working copy:
- **Archive columns:** the ids and names of the internal genome archives are replaced by labels (`archive_0001`, `companion_0001`, ...). Each label stands for one archive, so the grouping and the empty values (56 genomes downloaded from NCBI) are unchanged. `archive_bytes` is empty.
- **Three descriptions are reworded:** `f3_gene_count_source` for the AllTheBacteria and GTDB genomes, and the re-call route in `genes_from`.
- **116 annotated relatives** that were named by a bin name only are given by their BV-BRC genome id, as the other BV-BRC-only relatives already were.
- `archive_bytes` being empty, the archive route of `extract.py` does not run from this list; it needs the archives anyway.

The archives themselves are not public. The run took all genomes but 56 from them, and the archive's gene calls for 84,336; it called genes with pyrodigal for the other 405. Without the archives:
- download each genome from its source collection (GTDB / NCBI, SPIRE, AllTheBacteria, MGnify) by `genome_id` into `RUN/local_fasta/<genome_id>.fna`;
- empty the `archive_oid` column and set `genecall_status` to `local` for every row, so that `jobs.py` sends every genome down the local route and calls its genes with pyrodigal;
- expect small differences, because pyrodigal's gene calls are not the archive's.

`genome_hash_v2` is the genome checksum from the archive's gene-call tables; the run used it only to find identical genomes.
