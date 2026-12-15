# Pool QC and clearinghouse for the greedy genomes

**Request (Andrew, Fri 2026-12-11, about 11:10 AM CST):** "apply the same clearinghouse and QC to the greedy-derived
probabilistic genomes that were applied to the k-means derived genomes".

## What the k-means genomes got (main, DESIGN 9.1)

- **`cluster-pool`** (`cluster_pool.py`, decision 8):
  - Every built cluster genome is QC'd on its member contigs: one bin per cluster, CheckM2 and GUNC, the MAG thresholds.
    KEEP is completeness ≥ 50, contamination < 10 and a GUNC pass. HQ is ≥ 90 / < 5.
  - Outcomes: POOLED_HQ, POOLED_MQ, FAILED_QC, NOT_ASSESSABLE (no member contigs).
  - Flags: `on_mag_reference:<mag>` and `same_references_as:<mag>`.
  - `pool/manifest.json` = the KEEP MAGs of `final/` plus the pooled cluster genomes.
- **`clearinghouse`** (`clearinghouse.py`):
  - Step 8's `no_hit` contigs (skani on poplar, against GTDB r232 and the novel representatives) and read pairs (sylph
    against GTDB r232 on FM).
  - It reads no genome. Its input is step 8's top-hit status, which does not depend on the clustering method.

## Why the stages cannot run on a greedy build as is

Production step 8 stops at top hits (main 6281608). It writes no `clusters/clusters.tsv`, `fragment_clusters.parquet`
or `synth/`, and both stages read those.

## What is done here (`mag_pipeline/cpg_pool.py`)

- `cpg_pool shadow` writes the greedy build in step 8's cluster format into a shadow run dir. `run.json`, `final`,
  `recruit`, `fragments` and `clusters/work` are symlinks to the real run. Then main's own stages run unchanged on the
  shadow (`python -m mag_pipeline cluster-pool --run-dir <shadow>`, then `clearinghouse export` and `summarize`).
- Nothing is written under `runs/`.
- Mapping rules, fixed before any QC output (module docstring):
  - **Genomes:** the live greedy genomes (G1m seeds), in build order, keyed `<sample>__greedy.NNNN`.
  - **Members:** each fragment's largest-weight target, with ties going to the first row in the build's order. A
    fragment assigned to a MAG target, or left unassigned, is in no genome.
  - **Fold:** bins are taken before the genus fold; the fold outcome is a column (`greedy_map.tsv`).
  - **Objects:** deferred. QC reads member contigs only.

## Pilot: R2A_B_H2O.v2, the only run with a k-means pool to compare

- **Inputs:** the pilot's `-N 1000`, `-p 0.5` hits and top hits (`/mnt/hot/prfba_taxfold_runs/_cpg_assign_n1000`), with
  step 6's credited pairs out of scope.
- **Build:** `cpg_algos run --prod --half all --variants G1m --uninformative ignore`. Eligibility is 20 / 5,000 bp.
  The fold is FG, adopted 2026-12-11.
- **Output:** `/mnt/hot/prfba_taxfold_runs/_cpg_pool/R2A_B_H2O.v2/` (`build/`, `shadow/`).
- **The k-means comparator:** `runs/R2A_B_H2O.v2/pool` and `clearinghouse` (2026-12-05; 2,323 clusters: 1 POOLED_MQ,
  1,141 FAILED_QC, 1,181 NOT_ASSESSABLE).

**Reported (declared before any QC output):**
1. Outcome counts, greedy against k-means, and the flag counts.
2. Contig mass assessed: genomes with contigs, contig bp.
3. Pooled genomes that the genus fold also folds. A conflict is reported to Andrew, not resolved.
4. The clearinghouse queries: whether the no-hit contig and pair sets equal the k-means run's (sha256 of the exported
   queries). If the pairs are identical, the k-means sylph profile is reused.
5. Fragments step 8 calls `no_hit` that the build put in a genome. They keep both roles: QC member and clearinghouse
   query.

No threshold is new, and nothing is adopted beyond Andrew's request.

## Result on the pilot (Fri 2026-12-11; build 11:32–11:38 AM CST, pool QC 11:40–11:58 AM, clearinghouse to 12:00 PM)

Build: 2,079 live greedy genomes, 40 of them folding (FG); 5.5 min, 2.0 GB peak.
Pool QC: CheckM2 and GUNC, 12 threads, on FM's CPU; 17.8 min, 9.1 GB peak. Both tools have no GPU path.

**1. Outcomes (cluster-pool, main's code unchanged).**

| | k-means (2026-12-05) | greedy (G1m, FG) |
|---|---:|---:|
| genomes | 2,323 | 2,079 |
| POOLED_HQ | 0 | 0 |
| POOLED_MQ | 1 | 0 |
| FAILED_QC | 1,141 | 1,153 |
| NOT_ASSESSABLE (no member contigs) | 1,181 | 926 |
| flagged `on_mag_reference` | 72 | 0 |
| flagged `same_references_as` | 0 | 0 |
| completeness ≥ 50 / ≥ 30 | 2 / 11 | 0 / 3 |

- `on_mag_reference` is 0 by construction: the build excludes the MAGs' recruit-group references from candidacy.
- The pool is the 12 KEEP MAGs in both cases. The greedy pool adds no genome.

**2. Contig mass assessed.** The k-means clusters held 33.6 Mbp of member contigs; the greedy genomes hold 22.9 Mbp
(6,905 contigs in 1,153 genomes). The rest of the contigs went to MAG targets (3,714) or nowhere.

**3. Pool and fold.**
- No greedy genome pooled, so none is both pooled and folded.
- One near miss bears on the order of QC and fold. The k-means run's only pooled genome, `cluster.0027`, was built on
  reference 1899355.102 (Marinobacterium_E) and scored 54.9% complete / 8.8% contaminated.
  - Under greedy, 302 of its 370 contigs form `greedy.0021`, on the same reference: 49.66% / 6.13%, a GUNC pass, and
    0.34 points under KEEP.
  - Of the other 68 contigs, 60 went directly to the MAG Bin.015 (Marinobacterium_E), 3 to Bin.019 and 5 to other genomes.
  - FG folds `greedy.0021` into Bin.015 at genus rank: mean member identity 0.902 on its top reference, so it is a
    congener, not the MAG's species.
- In the k-means order, a genome that passed was pooled and never folded. Had `greedy.0021` passed, that rule would
  have kept it separate. Which order applies to greedy genomes is Andrew's call.

**4. Clearinghouse.**
- The exported queries are byte-identical to the k-means run's (sha256 of contigs and of pairs): 28,943 no-hit contigs
  and 1,673,084 no-hit pairs.
- The reads profile is therefore the k-means one: 108 species, 6.87% of no-hit pairs.
- The contig search ran on poplar (Andrew lifted the CPU limit for clearinghouse jobs, about 1:25 PM CST; skani 1:28–1:36 PM,
  8 threads). Because the queries are identical, the calls hold for the k-means run too. Of 28,943 no-hit contigs
  (58.8 Mbp), the clearinghouse calls 1,140 species (1.74 Mbp), 21 genus and 44 low coverage; 27,738 (96%) have no hit.
  GTDB r232 alone gives 876 species calls, the novel representatives 372.

**5. Fragments step 8 calls `no_hit` that the build placed anyway: 5,351.**
- On MAG targets: 1,183 contigs and 4,108 pairs. Their hits come from the build's map to the MAG targets, which step 8
  does not see.
- In greedy genomes: 50 contigs and 10 pairs. `hits.npz` has step-8-map rows for them on run targets (50 to 2,505
  matched bases). Why the top-hit status calls them no_hit is not established.
- They remain clearinghouse queries, because the clearinghouse takes step 8's status. That is why the queries equal the
  k-means set. About 4% of the no-hit contig queries (1,233 of 28,943) are fragments the greedy build has already
  placed. Under k-means they went nowhere.
- Open for Andrew: keep the clearinghouse set identical to k-means (as now), or drop the fragments the build placed.
  No rerun is needed either way.

Caveats:
- Both pilot runs used `-p 0.5`.
- The k-means clusters came from step 8's `-N 50` map, the greedy build from the `-N 1000` remap. The no-hit sets are
  the same either way, as point 4 shows.
- Production is now `-p 0.2` for step 8's reads and contigs.

## Where k-means' extra genomes and contigs went (post hoc, Fri 2026-12-11, about 1:50 PM CST)

Andrew asked whether greedy is still the better method, given that k-means gave more genomes and scored more contigs.
- **Genomes:** k-means had 244 more genomes, but all of the difference is read-only clusters (NOT_ASSESSABLE 1,181 against
  926). Genomes with member contigs: k-means 1,142, greedy 1,153.
- **Contigs scored, 33.6 against 22.9 Mbp.** Where the k-means bins' contigs went under greedy:

| k-means | greedy | contigs | Mbp |
|---|---|---:|---:|
| built cluster | greedy genome | 6,739 | 22.52 |
| built cluster | MAG target | 2,521 | 10.71 |
| built cluster | unassigned | 176 | 0.41 |
| no hit / unbuilt / uninformative | greedy genome | 166 | 0.33 |

- **The 2,521 contigs greedy gives to MAGs.** Compared on matched bases with the best step-8 (REFDB) genome, the MAG
  target is better for 54.8% (median gain 1.106), ties for 44.0% and is worse for 1.2%.
  - k-means had no MAG competitor, so these contigs formed separate cluster genomes beside their MAG. That is the
    k-means run's 72 `on_mag_reference` clusters.
  - The ties are decided for the MAG by the build's rule, not by evidence.
- **cluster.0027 (the k-means pooled genome).** Of the 63 of its contigs that greedy sent to MAGs, the MAG matches
  better for 86%, ties for 13% and is worse for 2% (median ratio 1.04). Its loss of 5.2 completeness points under greedy
  comes mostly from contigs that match Bin.015 better than its own reference. Its contamination fell too, from 8.8 to
  6.13.

## Production: R2_C_D2, the first run at `-p 0.2` (Fri 2026-12-11, chain 2:21–3:32 PM CST)

Driver: `/mnt/hot/prfba_taxfold_runs/_cpg_prod/run_chain.sh` (one systemd-run unit per step, each with MemoryMax; CPU only,
as CheckM2, GUNC, DIAMOND and minimap2 have no GPU path in this stack). Started after the lane's `R2_C_D2: rc=0`.

| step | wall | peak RSS |
|---|---|---|
| targets (30,049 sequences: 42 MAGs, 22 refs) | 0:02 | <0.1 GB |
| map-mags (8 threads) | 1:09 | 2.2 GB |
| hits | 12:39 | 0.9 GB |
| G1m build (FG) | 14:21 | 8.4 GB |
| pool QC (CheckM2 + GUNC, 12 threads) | 30:43 | 8.9 GB |
| clearinghouse export + sylph | 10:48 | 4.4 GB |

- C0 passed: 343,669 of 344,518 pairs equal (0.9975).
- 6,934 greedy genomes; 2,080 have member contigs (12,281 contigs, 29.8 Mbp; 2.74 M read pairs in genomes); 81 fold at
  genus.
- Pool: 33 KEEP MAGs (17 HQ) of 42, plus 0 greedy genomes (2,080 FAILED_QC, 4,854 NOT_ASSESSABLE). The nearest miss is
  greedy.0537 (10 contigs, 150 kb; CheckM2 48.2 / 1.9; GUNC fails).
- Clearinghouse reads: 9,273,390 no-hit pairs; sylph finds 122 species and places 11.75% of them (median ANI 98.0).
- Clearinghouse contigs (skani on poplar, 3:34–3:46 PM CST): of 29,030 no-hit contigs (49.9 Mbp), 2,588 get a species
  call (4.62 Mbp), 27 genus, 44 low coverage; 26,371 (91%) have no hit. GTDB r232 alone: 1,945 species; novel
  representatives: 1,203.
- Pool-step memory is flat in pool size: 9.1 GB at 2.0 M pairs (pilot), 8.9 GB at 12.1 M. The chain's `auto` cap is
  max(24, ceil(16 + 0.5 x n_pool / 1e6)) GB; the per-million term is margin, not a measured slope.
