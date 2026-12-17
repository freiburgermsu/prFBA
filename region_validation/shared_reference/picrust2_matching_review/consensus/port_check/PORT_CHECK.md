# Consensus-vote port check (2026-12-17, full)

**Verdict: every content and neighbour check gives equal results on every record. No record differs.**
The production vote code in this worktree gives the benchmark's stored outputs on:
- all 400 GEM records;
- every answered EC cell (57,021 cells over 50,842 md5s, all 5 folds, no stride);
- all 360 Stage O jobs;
- all 29,394 `W/trees/hoods_f{0..4}` neighbour lists (29,392 md5s).

The production code is `consensus_vote.py`, `pfunc_estimator.py`, `select_references.py` and the `build_synthetic_genomes.py` hook. Fetching was off.

The 6,850 abstained EC cells are not compared, because they take the benchmark's forced route, which production does not use. All runs were on FM's CPU. These steps are set arithmetic and have no GPU path.

## Content checks (the port)

Counts are from run 1. Run 2 gave identical counts on every row. Run 3 (GEM only) gave identical counts on every GEM row.

| check | n | equal | differ |
|---|---:|---:|---:|
| gem `hoods.nbrs`: kept neighbour ids, order and w (to 1e-12) | 400 | 400 | 0 |
| gem `hoods.nbrs_pathB_vs_oracle` (the benchmark's own `neighbours_from_hits` call) | 400 | 400 | 0 |
| gem `hoods.pathA_eq_pathB` (`neighbours_from_decisions` on the audit vs `neighbours_from_hits`) | 400 | 400 | 0 |
| gem `hoods.q_keys`, `q_values` (to 1e-12; max abs dq 0.0), `voted`, `carriers`, `fallback_flag` | 400 | 400 | 0 |
| gem `hoods.n_raw`, `excluded_weight_share` (the empty hood carries no `n_raw`, flux_gem.py:102-104) | 399 | 399 | 0 |
| gem `digest.cons_digest`, `n_cons_functions`, `n_cons_pgfam`, `n_f2`, `n_global` (no donor), `donor_rank` | 399 | 399 | 0 |
| gem `apply.function_set_digest`, `apply.n_features`, `apply.diag_matches_vote_content` (the `ContentContext.apply` hook) | 399 | 399 | 0 |
| ec `ec.cells_all_columns`: tp_CV, np_CV, tp_fam_CV, np_fam_CV, n_nbrs, n_nbrs_raw, excl_w, id1, route (each also counted alone) | 57,021 | 57,021 | 0 |
| ec `ec.md5_found`, `ec.pathA_eq_pathB` | 50,842 | 50,842 | 0 |
| stage O `stageo.ec_set` (the vote's EC set vs `population_vote.json`) | 360 | 360 | 0 |
| trees `trees.cv_nbrs`: production kept list vs `hoods_f*.pkl` `cv` (ids, order, w to 1e-12) | 29,394 | 29,394 | 0 |
| trees `trees.cv_pathB` | 29,394 | 29,394 | 0 |
| trees `trees.md5_found` | 29,392 | 29,392 | 0 |
| trees `trees.dup_keys_agree` (2 fold-1 md5s have both a bac and an arc key) | 2 | 2 | 0 |

**Trees inputs.**
- Keys with a `cv` list per fold (0 to 4): 551, 7,194, 6,928, 6,995 and 7,726.
- Not compared:
  - the 3,908 keys (of 33,302) without a `cv` list. Their md5 was not answered (trees_confirm.py `prep_fold`).
  - every `pilot` list, which comes from the pilot's tree-tip builder and has no production counterpart.
- The pkls exist only in the live tree. Their sha256 values are in `port_check_ec_f*.json` under `meta.trees`.

**Negative control.** The same trees comparison against the E3 neighbour list (`reps_first=True`) differs from the oracle on 27,825 of 29,394 keys, so the check can fail. The 1,569 it reports under "differ" are the keys where the two lists happen to coincide.

**Near-0.5 families.** 598 GEM families had q within 1e-9 of 0.5. For none of them did membership disagree with the benchmark.

## D6 on real data

Only one real record has no usable neighbour: GEM `3351349.3__FullLength16S`.
- Its one neighbour is its rep, 2900548.1412, which has an empty PGFam set.
- No answered EC cell has `n_nbrs == 0`, and no trees `cv` list is empty. `ec.empty_kept_raises_NoUsableNeighbour` was armed on every EC record and fired 0 times.

On the GEM record (each check 1/1 equal):
- `vote_content` raises `NoUsableNeighbour`, using the real rep dicts and the no-fetch loader. The oracle hood is also empty.
- `ContentContext.apply` raises and leaves the genome untouched.
- `build_for_asv` run end to end, union vs vote:
  - `{asv}.json` and `genome_objects/{asv}.json` are byte-identical.
  - The manifest entry and the provenance differ only by `content`, which reads applied False, reason "no usable neighbour (1 neighbours, 0 absent from the PGFam store, 1 with an empty PGFam set)".
- The union genome's 54 functions (fn_digest 89e9d53508236656) are exactly the harness's F2-only vote genome (`cons_digest` 89e9d53508236656). D6 and the benchmark therefore agree on this record.
- The builds went to private scratch directories (paths in the JSON). The genome cache was only read, because `BSG.fetch_source_genome` was replaced by a stub that raises.

**Empty-vote fallback.** The empty-vote fallback (no donor and no F2) occurs in no real benchmark record (`d6.empty_vote_records` n = 0). Only the unit tests cover it.

## Inputs (not the port)

| check | n | equal | differ |
|---|---:|---:|---:|
| gem `selector.abstains` | 400 | 400 | 0 |
| gem `selector.reps_equal_plan` | 400 | 364 | 36 |
| ec `ec.selector_answers` | 50,842 | 50,842 | 0 |
| ec `ec.selector_reps_equal_exact_tie` | 50,842 | 50,842 | 0 |

Cause of the 36, established:
- The GEM plan made its reps with `select_representatives(rec, gene_count_fn=<PGFam counts>)` (gem_flux_validation/scripts/plan.py:155-170, 276-280).
- `port_check` calls it with no `gene_count_fn`.
- Re-running the 400 records with `gene_count_fn` set to the PGFam-set sizes from `pgfam_sets.pkl` gives the plan's reps on all 36, and changes none of the other 364.
- 34 of the 36 are swaps between assemblies with the same taxon id, e.g. 77133.16020 vs 77133.16547 for `1094.9__V4`.
- The vote checks feed the harness reps as given, so they are unaffected.

## Pricing-dependent (these read probability values; kn pricing, `pfunc=None`, no E3)

| check | run 1 | run 2 | run 3 |
|---|---|---|---|
| `weights.cons_map_with_plan_f2` (q for voted functions, plan F2 weights; to 1e-12) | 399/399/0 | 399/399/0 | 399/399/0 |
| `weights.production_initial_p_vs_harness` (production F2 = k/n; differs only on the plan's 130 E3-weight arm records, by design) | 399/399/0 | 399/399/0 | 399/399/0 |
| `apply.error` (apply raised anything but D6) | 399/399/0 | 399/399/0 | 399/399/0 |
| `apply.p_n_ge_2_initial` (n >= 2: p = initial p) | 136/136/0 | 136/136/0 | 136/136/0 |
| `apply.p_n1_all_1.0` (n = 1: every p = 1.0) | 263/263/0 | 263/263/0 | 263/3/260 |
| `apply.p_n1_initial` (n = 1: p = initial p) | 263/3/260 | 263/3/260 | 263/263/0 |

Cells read n / equal / differ.

**n = 1 pricing changed between runs; please confirm.** With `--content vote` and kn pricing at n = 1:
- Runs 1 and 2 imported a `ContentContext` that priced every feature 1.0.
- Run 3 imported the edited `ContentContext` (hook fingerprint 39380b8df80ac803). It gives the initial p, so 260 of the 263 n = 1 vote genomes are no longer all 1.0. In the other 3, the initial p is itself all 1.0.

This is the vote + kn path, not the union or MAG path. Whether vote + kn at n = 1 is meant to change with the removal of the "1.0 at n = 1" branch is for the orchestrator to confirm. The E3 n >= 1 pricing itself is not exercised here.

## Runs and code identity

| run | code (sha256 prefixes at import) | wall, CST | CPU | memory |
|---|---|---|---|---|
| 1: gem + ec | 10:40:11. CV 4e047213, PE f380dd27, BSG c5d9992f, BSGP 244ce329, S a767b9d6 | 10:40:11 to 10:53:12 (13 min 1 s) | 1 h 3 min 25 s | unit peak 8.6 GB |
| 2 (`_r2`): gem + ec | 10:55:03. CV b8d14027, PE 7dd2cb19, BSG c5d9992f, BSGP 244ce329, S a767b9d6 | 10:55:02 to 11:10:32 (15 min 30 s) | 1 h 11 min 37 s | per-process maxrss 0.85 to 1.86 GB; the unit's peak reads 512K, which is not credible and unexplained |
| 3 (`_r3`): gem only | 11:11:06. CV a6e7587b, PE 7dd2cb19, BSG 31cbee39, BSGP 28a75fe3, S a767b9d6; no file changed during the run | 11:11:06 to 11:25:57 (14 min 51 s) | 14 min 30 s | maxrss 1.97 GB (unit peak again 512K) |

Abbreviations: CV = `consensus_vote.py`, PE = `pfunc_estimator.py`, BSG = `build_synthetic_genomes.py`, BSGP = `build_synthetic_genomes_parallel.py`, S = `select_references.py`.

How the runs were launched:
- All runs were on FM (frankensteinsmonster), as `systemd-run --user` units `port-check-full`, `port-check-full-r2` and `port-check-gem-r3`, with `nice -n 10` and MemoryMax 24G.
- Runs 1 and 2 used 7 python processes: gem, the ec parent and 5 fold workers.
- `free -g` showed 43, 51 and 49 GB available at the three launches.
- Driver: `run_port_check.sh`.

Why there are three runs:
- A parallel pricing edit changed CV and PE during run 1, and CV, BSG and BSGP during run 2.
- Each process runs the bytes it imported. The JSON records them as `code_at_import`, plus `code_at_exit`.
- In PE, the neighbour and store definitions are the same AST (docstrings stripped) in f380dd27 (run 1), 7dd2cb19 and 19ea8ac.
- No copy of run 1's CV survived.

How later code can be checked against these results:
- From run 2 on, each JSON carries a content fingerprint (sha256 of the AST, docstrings stripped) of every top-level definition the content checks use. These are the definitions listed in `port_check.FINGERPRINT`.
- The content fingerprint was `e82be957fb7c2413` at import and at exit of runs 2 and 3.
- The hook fingerprint changed only in `ContentContext`, from 3116b05b44823b45 (run 2) to 39380b8df80ac803 (run 3).
- EC, Stage O and trees ran on CV b8d14027 (run 2) and were not re-run on a6e7587b. They carry over because the content fingerprints are identical.
- Limit: the fingerprint covers the listed definitions only, not imports, module-level state outside them, or unlisted helpers.

To check later code, run `python port_check.py fingerprint --compare port_check/port_check_gem_r3.json port_check/port_check_ec_r2.json`. It prints SAME or DIFFERENT for each JSON, at import and at exit, for `content` and `hook`.
- **content DIFFERENT:** rerun everything (`run_port_check.sh`, about 15 min wall, about 1.2 CPU-hours).
- **hook DIFFERENT only:** rerun gem (`port_check.py gem`, about 15 min).

## Files (this directory)

- `port_check_{gem,ec}.json` and `port_check_ec_f{0..4}.json`: run 1. The fold files were each written as that fold finished.
- `*_r2.json`: run 2.
- `port_check_gem_r3.json`: run 3.
- `{gem,ec}{,_r2}.log`, `gem_r3.log`, `run.log`: run logs.
- `run_port_check.sh`: the driver.
- `../port_check.py`: the check. This task added the trees check, the D6 real-record and end-to-end checks, check groups, code hashes and fingerprints, the `fingerprint` subcommand and per-fold JSONs.

Inputs were read-only:
- `../work`;
- the live tree's `consensus/work` (`pgfam_sets.pkl`, `flux_gem/hoods.pkl`, `flux_gem/genomes/`, `trees/hoods_f*.pkl`, `stage_o/population_vote.json`);
- `~/Documents/prFBA/region_validation/shared_reference/data/prfba/f0*_d100` (hits, predictions);
- the live genome cache.
