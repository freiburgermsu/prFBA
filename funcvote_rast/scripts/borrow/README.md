# Can a gene's BV-BRC annotation be borrowed from a relative?

Scripts and result tables behind `funcvote_rast/BORROW_RESULT.md`. The plan, fixed before the data were fetched, is
`funcvote_rast/BORROW_PREDECLARE.md`; `PLAN_SHA256.txt` holds its checksums and that of the frozen gate (`out/gate.json`).

## Set up

The scripts work in `~/prfba_funcvote/borrow/` (`data/` in, `out/` out). From the root of a clone:

```
mkdir -p ~/prfba_funcvote/borrow/out
ln -s "$PWD/funcvote_rast/scripts/borrow" ~/prfba_funcvote/borrow/scripts
cp -r funcvote_rast/scripts/borrow/data ~/prfba_funcvote/borrow/
F="$PWD/funcvote_rast/scripts"
export PYTHONPATH=<ModelSEEDpy checkout at commit c2e31a0>:$F/strings/scripts:$F/rasttk/venue_pilot
cd ~/prfba_funcvote/borrow
```

`out/` starts empty; compare what you get with the tables in this folder's `out/`. Steps 4 to 8, rerun on 2026-12-26 on the
saved matches, models and vote table, gave the same tables byte for byte (apart from the date in `gate.json`).

## Order

| Step | Command | Makes |
|---|---|---|
| 1. Draw candidates | `scripts/select_genomes.py`, then `scripts/select_vote.py` (Amendment 1) | `data/candidates.json`, `data/candidates_vote.json` (both are here; skip this step to reuse them) |
| 2. Fetch from BV-BRC | `scripts/fetch_genomes.py`, then `scripts/fetch_vote.py` | proteins and contigs, `data/sample*.json`, `data/fetch_log*.json` |
| 3. Match proteins | `scripts/match.py calls`, `match`, `trace`; again with `BORROW_SAMPLE=sample_vote.json` | gene calls, Smith-Waterman scores (GPU), identity and coverage |
| 4. Choose the gate | `scripts/evaluate.py calibrate` | `out/gate.json`, `out/grid_calibrate.tsv` |
| 5. Part 1 | `scripts/evaluate.py validate` | `out/part1.json`, `out/grid_validate.tsv`, `out/per_target_*.tsv`, `outcomes.parquet` |
| 6. Part 2 | `scripts/part2.py sets`, `vote`, `models`, `score` | `out/vote.tsv`, `out/part2.json`, `out/part2_per_target.tsv` |
| 7. Part 3 | `scripts/part3.py` | `out/part3.json` |
| 8. Looser gate for metabolic genes (after the fact) | `scripts/posthoc_metabolic_gate.py` | `out/posthoc_metabolic_gate.json` |

- `chain.sh` runs steps 3 and 4 while the fetch is still going, and `chain_vote.sh` runs steps 2 and 3 for the voting
  genomes. Both wait on the systemd user units `prgr-borrow-fetch` and `prgr-borrow-match`, so run the steps by hand
  if you do not use those names.
- The fetch scripts import two modules kept with their own studies: `../strings/scripts/fetch_fv1.py` (requests to BV-BRC)
  and `../rasttk/venue_pilot/bvbrc_proteins.py` (one genome's genes and proteins).

## Inputs from elsewhere

- **Step 1:** GTDB r232 metadata; a table pairing GTDB genomes with BV-BRC genomes, and a list of BV-BRC's prokaryote
  genomes (neither is in git, which is why the candidates are).
- **Step 1 (voting genomes) and step 6:** the consensus-vote benchmark in
  `region_validation/shared_reference/picrust2_matching_review/consensus/`. Unpack `work/pgfam_sets.pkl.gz` in place
  first. The `vote` stage also reads the benchmark's fold predictions and hits
  (`region_validation/shared_reference/data/prfba/`), which are not in git.
- **Steps 4 to 8:** ModelSEEDTemplates at commit `21a8084`, read from `~/Documents/ModelSEEDTemplates-c12run`.
- **Step 6, models:** `gem_flux_validation/scripts/gf_core.py` and Gurobi.
- **Step 3:** the `gpusw` package and an NVIDIA GPU; pyrodigal 3.7.1 and Biopython on the CPU.

## Not here

- The fetched proteins and contigs, the score tables, `outcomes.parquet`, `sets.json` and `models.jsonl`: too large, and
  the steps above make them. BV-BRC changes over time, so a new fetch can differ slightly.
- A script for two sets of numbers in `BORROW_RESULT.md`. Both follow from the output of steps 3 to 5:
  - the "Confirmed on 30 more genomes" line of Part 1: `evaluate.summary()` on `sample_vote.json` at the frozen gate gives it exactly;
  - the table of causes of lost reactions in Part 3: a recount on 2026-12-26 gave the same totals (712 of 23,233) and shares
    within 1 point.
