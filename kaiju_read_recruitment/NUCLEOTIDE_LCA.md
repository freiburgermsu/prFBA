# Kaiju-style read classification against genomes (nucleotide LCA)

Status: built and calibrated on 2026-12-02 (CST), on the same CAN_2 nanopore subsample as the protein pilot
(README §5: 100,087 reads, seeded). Nothing is committed and nothing is wired into the prFBA builders or the
community models.

Code: `~/Documents/prFBA/mag_read_lca.py` (beside `mag_skani_hits.py`), tests in
`~/Documents/prFBA/tests/test_mag_read_lca.py`. Run scripts in `scripts/` (below); outputs in `work/nt_lca/`
(git-ignored).

## 1. What it is

The protein pilot (README §5) showed that Kaiju's protein matches cannot credit leftover reads to MAGs: with a MAG
removed, 74% of its reads go to another MAG's leaf, and no score gate fixes it. Step 1 (README §8) showed that
nucleotide identity at the species level can. This module takes Kaiju's per-read logic and applies it to genomic
DNA, with prFBA's MAG rules on top:

| Kaiju (protein) | `mag_read_lca.py` (nucleotide) | prFBA source of the rule |
|---|---|---|
| six-frame peptides; the read's single best fragment | the read, both strands; its best local alignment | — |
| FM-index seeds + greedy extension, score ≥ 65 | minimap2 `-c` seed-chain-extend, alignment score AS; hits need ≥ 200 bp at ≥ 80% identity | the recovered rule of `leftover_reads_analysis` |
| every protein tied at the best score → LCA (max 20) | every genome tied at the best AS → LCA; one alignment per genome | exact-tie union and genome_id dedup (`select_references.py`) |
| NCBI `nodes.dmp` | synthetic GTDB tree; each MAG is a species leaf; blank ranks get a private placeholder | `build_kaiju_mag_db.py` (pilot) |
| — | a reference genome of the same species as one MAG shares that MAG's leaf; any other reference is a leaf per GTDB species | step-1 `genome_groups`; species dedup by taxonomy |
| a score cut-off, with no notion of distance | identity **tiers**: leaf only if identity ≥ `t_species`; else the family node; below the floor, unclassified | tiered abstention (`select_references._tier`, `ANI_KNOBS`) |
| `kaiju2table`: reads per taxon | `.mags.tsv` (leaf reads: own contigs vs grouped references), `.nodes.tsv`, `.rank_genus/family.tsv`; leaf and clade never summed | the README §6 column design |

Ties are decided on AS (Kaiju's rule, and minimap2's own primary/secondary basis). Depth is decided on read identity
(1 − `de`, gap-compressed), which plays the role of 16S identity for an ASV or of skani ANI for a MAG. minimap2 runs
with `--secondary=yes -N 50 -p 0.5` so that ties survive. Columns 1–3 of `.reads.tsv` are Kaiju's `C/U`, read and
taxid, so Kaiju's own `kaiju2table` reads them with the DB's `nodes.dmp`/`names.dmp` (tested).

## 2. Acceptance

- On the pilot's own index (`combined_full_ont.mmi`, `-N 5 -p 0.8`) with the tiers switched off, the classifier
  reproduces the pilot's split exactly:
  - 78,888 reads classified (78.82%), the same reads as `reads_split.tsv`;
  - 14,889 with no MAG alignment and 6,310 sub-threshold, the same as README §5.4.
- At `t_species` 0.95 on the 291-MAG DB, 62.8% of reads get a leaf call. Step 1's CoverM at 95% identity gave 61.0%
  (CoverM uses a stricter identity definition).
- Adding the 152 step-1 references gives **+2.54 points** of leaf credit, against step 1's +2.6. MAGs with references
  gain ×1.15 and MAGs without lose 2.5%; step 1 measured ×1.16 and −2.3%.
- Resources: 1–2.5 min of wall time and 6–14 GB peak RAM per 100k reads (FM, 6 threads, index built in memory from
  the 1.0–1.6 Gb DB).

## 3. Leave-one-MAG-out: nucleotide vs protein

Same design as the protein pilot: the same set A (10 MAGs whose genus keeps other MAGs) and set B (7 MAGs alone in
their genus); their 41,730 recovered reads are classified against a DB without them.

Share of an absent MAG's reads credited to **another MAG's leaf** (false credit), and the share of a present MAG's
own reads kept at its leaf (recall; precision ≥ 0.999 in every nucleotide column):

| | protein Kaiju, defaults | nucleotide, no tiers (floor 0.80) | nucleotide, `t_species` 0.95 (default) | nucleotide, 0.985 (strict) |
|---|---|---|---|---|
| set A, false leaf | 78.1% | 73.2% | 27.8% | 6.1% |
| set B, false leaf | 68.2% | 47.0% | 2.6% | 1.3% |
| pooled, false leaf | 74.4% | 63.5% | 18.5% | 4.3% |
| own reads kept at the leaf | 78.0% | 97.8% | 79.6% | 49.9% |

- **Only the leave-one-MAG-out rows test anything.** The "own reads" row is circular: its truth labels are
  minimap2's best MAG against the same genomes, so precision ≥ 0.999 holds by construction. That row measures only
  what the gate costs: the share of a MAG's own reads that stay at its leaf. The protein pilot's self-inclusion was
  a real cross-modality check; this one is not.
- **Without tiers, nucleotide mapping is almost as bad as protein (63.5%).** That is also how today's "any alignment
  ≥ 80%" abundance counts reads. The LCA alone hardly helps, because exact ties between different MAGs are rare
  (1.5% of classified reads). The identity tier does the work.
- At the same false credit, nucleotide keeps about twice the own reads that protein does. Protein's
  length-aware gate kept 20–24% at ≤ 5% (README §5.3); nucleotide keeps 49.9%, or 52.3% with the Phred-aware gate
  (§5).
- At the default 0.95, the absent MAGs' reads end up 18.5% at a wrong leaf, 42.1% at a correct clade node, 4.6% at a
  wrong clade node, and 34.9% unclassified (no hit at ≥ 80% identity).

**What drives the false credit at 0.95: one near-conspecific MAG.**

| removed MAG | genus | its reads | false leaf at 0.95 | at 0.985 | main recipient |
|---|---|---|---|---|---|
| CAN_2_bin.85 | *Competibacter* | 11,429 | **56.8%** | 12.5% | CAN_5_bin.106 (*Competibacter*) |
| CAN_1_bin.210 | *Dokdonella* | 1,128 | 26.6% | 2.1% | coasm_bin.277 (*Dokdonella*) |
| coasm_bin.365 | *Contendibacter* (set B) | 461 | 21.9% | 7.8% | CAN_2_bin.85 (*Competibacter*) |
| the other 14 | | 28,712 | 1.0–9.7% each | 0.6–1.9% | congeners or other genera |

- skani puts CAN_2_bin.85 at **97.5% ANI** to both CAN_5_bin.106 and CAN_4_bin.192 (AF 59–79%). The catalogue
  keeps them as three MAGs; the local dRep tables (`EmilyKin/Ndb.csv`) never compare the pair. They are the step-1
  *Competibacter* trio: one species by ANI, split by the catalogue.
- dRep puts the *Dokdonella* pair at 94.6% ANI, on the species line.
- **Without CAN_2_bin.85, pooled false leaf credit at 0.95 is 4.0%** (per-MAG median 3.4%).
- So 0.95 is the right species threshold when a MAG has no catalogue neighbour at about ≥ 94.5% ANI. A
  near-conspecific group is a catalogue problem, not a threshold problem (§7).

**References recover an absent MAG at the leaf.** Six of the removed MAGs have same-species references in the
extended DB (1–10 each). With the MAG's contigs removed and its references kept:
- at 0.95, the references alone put **78.0%** of the MAG's reads back on its leaf, with 3.0% false credit
  (per MAG 66–89%);
- at 0.985, they put back 40.8%, because a reference is the same species but not the same strain.

## 4. The genus band, and the calibrated default `t_genus` = 0.95

The first draft had a genus band (0.85 ≤ identity < 0.95 → the genus node). Leave-one-MAG-out showed that it puts
**19% of a single-MAG genus's reads on another genus's node** (set B). `calibrate` grids `t_genus` × `t_family` and
keeps the pair that puts the most absent-MAG reads at a correct node while holding wrong-clade calls ≤ 5%:
- at `t_species` 0.95 it chose **`t_genus` 0.95, `t_family` 0.80**: a read below species identity goes to its
  family node;
- pooled wrong-clade calls fell from 9.5% to 4.6%, and right-clade calls rose from 37% to 42%;
- an LCA tie among congeners still lands on the genus node.

That is now the module default. Own reads are unaffected: they stay correct, at family rather than genus resolution.

## 5. Other knobs tested (all in `work/nt_lca/out/calibration_{mag,ext}.json`)

| knob | effect | verdict |
|---|---|---|
| identity tier `t_species` (0.80–1.00) | the curve in §3 | 0.95 default; 0.975 → 8.7% false / 64.2% recall; 0.985 → 4.3% / 49.9% |
| Phred-aware gate (`species_gate deficit`): leaf if (expected identity from the read's qualities − identity) ≤ `t_deficit` | removes read quality from the decision | +2.4 to +3.3 points of recall at the same false rate (`t_deficit` 0.005 → 4.6% / 52.3%; 0.015 → 8.6% / 67.5%). It applies down to the 0.80 floor, so a poor read at 0.82 identity can take a leaf if its qualities predict that; it trusts the basecaller's Phred calibration, so it is the knob to recalibrate first on another basecaller |
| relative tie band `tie_frac` (Kaiju's LCA over near-equal hits) | `tie_frac` 0.03 ≈ one identity point | no better than raising `t_species` (0.03 → 11.4% / 70.0%; `t_species` 0.97 → 11.3% / 69.0%); default stays exact ties |
| read coverage `cov_min` (the AF gate of `mag_skani_hits.py`) | false calls also align over most of the read (median coverage 0.997) | weak: coverage ≥ 0.5 keeps 94% of own reads and 75% of false calls; default off |
| read length | unlike protein, false credit **rises** with length (0.95: 10.8% under 500 bp, 24.3% at ≥ 3 kb) | longer reads reach near-identical regions; no length gate adopted |

Profiles shipped: `nt_lca_knobs_ont_strict.json` (`t_species` 0.985, `t_genus` 0.98, `t_family` 0.80) and
`nt_lca_knobs_ont_strict_q.json` (Phred-aware, `t_deficit` 0.005). Both hold pooled false leaf credit ≤ 5% even with
the *Competibacter* trio. On the full CAN_2 subsample they give 39.3% and 41.4% leaf reads, against 62.8% at the
default.

## 6. What it does to the CAN_2 reads

| | 291 MAGs | + 152 references | change |
|---|---|---|---|
| reads with a hit (≥ 80%, ≥ 200 bp) | 79.04% | 82.68% | +3.64 |
| leaf credit (default knobs) | 62.83% | 65.37% | **+2.54** |
| … of which the best match is a grouped reference, not the MAG's contigs | — | 7.61% | (mostly reads the MAG already had) |
| leaf credit (strict profile) | 39.35% | 41.31% | +1.97 |

Where the +2.54 points come from (read by read, `out/compare_mag_vs_ext.json`):
- **+1.30**: leftover reads with no MAG hit, now on a MAG leaf through its reference;
- **+1.87**: reads below 0.95 to their MAG, now ≥ 0.95 to its reference (the reference is a closer strain);
- **−0.63**: leaf reads lost to the family node, through a tie with another MAG's reference;
- **0.83** move between MAGs. The largest absolute gainers are CAN_5_bin.106 (+1,321 reads, ×1.29) and
  coasm_bin.185 (+699, ×1.27, *Accumulibacter*). The first is the *Competibacter* trio again.

Of the 21,199 reads the strict nucleotide rule left over:
- with MAGs alone, the classifier credits 8 and puts 214 at a family or order node. By construction the rest have no
  MAG hit.
- with the references, **1,323 (1.3% of all reads) reach a MAG leaf** and 2,551 a clade node; 17,325 remain
  unclassified.

Nucleotide search cannot reach relatives below about 80% identity. Profiling the rest of the leftover still needs the
protein clade profiler (README §5.4: 5.0% of all reads as clade mass) or the broad UniRef90 survey.

## 7. Recommendation and open items

1. **For MAG abundance, use this classifier instead of "any alignment ≥ 80%".** Report `nt_leaf` from `.mags.tsv` at
   the default knobs, with clade mass beside it:
   - the any-alignment rule credits an absent organism's reads to a present MAG 63.5% of the time;
   - the tiered classifier does so 18.5% of the time pooled. 84% of those false calls (6,497 of 7,717) come from one
     MAG at 97.5% ANI to two others; set aside after the fact on that skani evidence, the rate is 4.0% (per-MAG
     median 3.4%).
2. **Fix the near-conspecific groups in the catalogue, not with the threshold.** CAN_2_bin.85 / CAN_5_bin.106 /
   CAN_4_bin.192 are 97.5% ANI apart. Either merge them into one species leaf, or put a species-complex node above
   them that reads can climb to. Until then, use the strict profile for comparisons that involve *Competibacter*.
   `--genome-groups` can already map a MAG onto another MAG's leaf, but `.mags.tsv` would then list the shared leaf
   under both MAGs, so this is not finished.
   - Branch `species-groups` (worktree `~/Documents/prFBA-species-groups`, not merged, 2026-12-04): `.mags.tsv`
     credits a shared leaf on one row (`species_rep`), and `calibrate` reports species-present and species-absent
     leave-out reads apart (`loo_pooled_present`, `loo_pooled_absent`).
   - Label the A+B absent pool on a grouped DB as "A+B, CAN_2_bin.85 tested as present": CAN_5_bin.106 and
     CAN_4_bin.192 stay in the set-A DB, so it is the 4.0% set aside above, not a successor to 18.5%. A
     whole-species absence test needs the trio held out together (set C: `build --exclude @loo_C.txt
     --exclude-species`, passed to `calibrate` as LOO_DB) before any threshold is chosen from the absent pool.
   - Measured 2026-12-04 on the saved CAN_2 runs (`results/species_groups/species_groups_results.md`). False leaf
     credit at t_species 0.95, as separate pools: mag lane 18.5% (legacy A+B) / 4.1% (grouped A+B, absent) / 8.5% (set
     C alone) / **5.9% (grouped A+B+C, absent, n 52,393)**; ext lane 20.3% / 5.2% / 13.0% / **9.4% (n 40,790)**.
     CAN_2_bin.85 with its conspecifics in the DB lands on the shared leaf 55.6% of the time (mag). The 5% rule on
     the A+B+C absent pool picks t_species 0.96 (mag, own leaf recall 76.6%) and 0.975 (ext, 65.5%), against 0.985
     (recall ~50%) before; keeping wrong-clade calls at or below 5% needs t_family 0.81–0.85. Per-sample leaf credit
     rises 0.14–0.73 points with classified reads unchanged (trio ties move from the genus node to the shared leaf).
     The ext lane's set C excess comes from same-species references of *Competibacter_A* CAN_4_bin.72, not from the
     grouping, and six reference-backed MAGs (11,603 reads) are still tested only as present.
   - Reading `.mags.tsv` with species groups: join tiers and samples on `leaf_taxid`, not on `mag` or `species_rep`
     (the credited row depends on which members a DB holds); do not filter on `in_db` before summing `nt_leaf`; on the
     credited row `nt_leaf_own` counts reads tied to any MAG on the shared leaf.
   - Merging the branch is a cut-over. TF's GROW worker imports the main-tree `mag_read_lca.py` over sshfs; the
     `mag_pipeline/runs/code_snapshots/*` copies symlink that file, and `recruit.py` keys each recruitment DB on its
     sha256, so a merge rebuilds those DBs and fails in-flight read stages with a key mismatch. Build no
     `--member-leaves drop` dataset DB until every worker that replays its argv runs the merged code.
3. **Add the references.** At 0.95 they recover 78% of a missing MAG's reads at 3% false credit, and they add 2.5
   points of leaf credit per sample. The 155 MAGs without a same-species reference need the GEM/SPIRE search (README §8).
4. **Recalibrate per platform.** These thresholds are for Q17–22 nanopore reads in one sample. Illumina reads
   (`--preset sr`) have far fewer errors, so their own-read identity sits nearer 1 and the gate should move up. The
   `calibrate` run takes about 2 minutes once the leave-out PAFs exist.
5. Not done here:
   - decoy references (same-genus genomes that belong to no MAG), which would let the LCA climb for unbinned
     congeners;
   - CAN_1, CAN_3, CAN_4 and CAN_5 (done 2026-12-02 evening, §8);
   - a Bracken-style redistribution of clade mass onto leaves (allowed only as a labelled upper bound).

## 8. Nucleotide LCA vs Kaiju on the survey's reads (CAN_1–CAN_5, 2026-12-02, 5:17–5:27 PM CST)

The other session's protein survey runs Kaiju on the five seeded 100k-read subsamples CAN_1–CAN_5
(`/scratch1/afreiburger/kbdl_readsurvey/CAN_*.sub100k.fastq`, copies of `work/reads/`).
- **Against UniRef90:** not run yet. It waits on the BERDL export (49–50 of 69 parts done as of 4:55 PM CST; FM's
  maintenance stop at about 7 PM CST interrupts it), so there is nothing to compare with yet.
  `scripts/nt_vs_kaiju.py --kaiju-taxonomy DIR` compares a Kaiju output on another taxonomy at genus and family by
  name, once that survey exists.
- **Against the MAG proteins:** the pilot's Kaiju DB (`work/db/full`, the 291 MAGs' pyrodigal proteins) shares the
  nucleotide DB's taxonomy exactly (`diff` of `nodes.dmp` and `names.dmp`: identical). So every read is compared
  taxid for taxid.
- **Runs:**
  - Kaiju (greedy, defaults) on CAN_1, CAN_3, CAN_4 and CAN_5, about 30 s each; CAN_2 is the pilot's run;
  - `mag_read_lca.py` at default knobs on all five, with the 291-MAG DB and with the reference-extended DB.

**Per sample** (`work/nt_lca/cmp/nt_vs_kaiju_CAN_*.json`):

| sample | reads | leaf calls, nt (291 MAGs) | nt (+ references) | Kaiju | same MAG when both call a leaf | L1 of renormalized per-MAG leaf shares, nt vs Kaiju | Kaiju leaf calls on reads with no nt MAG hit (% of all reads) |
|---|---|---|---|---|---|---|---|
| CAN_1 | 99,647 | 67.4% | 69.9% | 79.3% | 94.3% | 0.25 | 7.3% |
| CAN_2 | 100,087 | 62.8% | 65.4% | 77.6% | 93.7% | 0.28 | 9.0% |
| CAN_3 | 100,300 | 64.3% | 66.7% | 78.2% | 93.9% | 0.27 | 8.3% |
| CAN_4 | 99,897 | 75.5% | 78.4% | 85.0% | 97.3% | 0.14 | 5.4% |
| CAN_5 | 100,547 | 76.3% | 78.8% | 85.0% | 97.9% | 0.13 | 5.4% |

- The reference gain repeats in every sample: +2.4 to +2.9 points of leaf credit. Step 1 measured +2.5 to +3.2.
- Kaiju makes 9–15 points more leaf calls than the nucleotide classifier. Two sources:
  - **Reads the nucleotide classifier demotes.** These match their MAG below 95% identity, and Kaiju calls a leaf
    on the same lineage. In CAN_2, 14.7% of the recovered reads fall here.
  - **Reads with no nucleotide MAG hit at all.** Kaiju calls a leaf on 5.4–9.0% of all reads that align to no MAG
    at ≥ 80% over ≥ 200 bp. §3 measured these calls as false 74% of the time when the organism is absent. So this
    is Kaiju's **reach**, not credit.
- When both call a leaf, they agree on the MAG 93.7–97.9% of the time. The disagreements are the pilot's §5.1
  "another MAG's leaf" class.
- **Kaiju inflates the same minor MAGs in every sample**, all in the two dominant families:

  | MAG | genus | Kaiju ÷ nt leaf reads |
  |---|---|---|
  | coasm_bin.476 | *Accumulibacter* | ×2.4–7.9 |
  | coasm_bin.529 | *Azonexus* | ×4.7–6.8 |
  | coasm_bin.365 | *Contendibacter* | ×6.5–7.2 |
  | CAN_4_bin.116 | *Competibacter* | ×5.3–5.8 |
  | CAN_4_bin.25 | *Competibacter_A* | ×13 in CAN_1 |
  | coasm_bin.55 | *Competibacter* | ×2.4 in CAN_4 (the pilot's 2.2× case) |

  This is the leave-out mechanism at work in the full data: reads of abundant unbinned relatives land on a minor
  congener's leaf.
- **The reads the references recover are reads Kaiju cannot place correctly.** In CAN_2, 1,296 reads with no
  nucleotide hit to any MAG reach a MAG leaf at ≥ 95% identity to that MAG's same-species reference (§6's 1,323
  counts the truth split's leftover instead). Kaiju puts:
  - 44 on the same MAG;
  - 199 on another MAG of the same genus and 191 of the same family;
  - 282 on MAGs from another order, class, phylum or domain;
  - 580 below the leaf, or nowhere.

  Across samples, the two agree on the MAG for 4.6–11.9% of the leftover reads both place at a leaf. The reads come
  from genes the MAG assembly lacks (the reference carries them). A MAG-protein database has no right answer for
  them, so Kaiju returns the nearest homolog in another MAG, often an unrelated one: a mobile or horizontally
  transferred gene is the likely case.

## 9. Hardware: the per-thread GPU kernel lost; a warp-cooperative kernel won (2026-12-02)

**Where the time goes.** FM, 6 threads, CAN_2's 100,087 reads against the 1.04 Gb MAG DB
(`work/nt_lca/bench/`):

| step | wall time |
|---|---|
| minimap2 index build | 23.5 s (7.3 GB peak) |
| minimap2 seeding + chaining (`-x map-ont`, no `-c`) | 24.9 s |
| minimap2 base-level alignment (`-c`) on top of that | +34.8 s (59.7 s in total) |
| `classify` end to end, index built on the fly | 102 s |
| `classify` end to end, cached index | **61 s, identical calls** |

**GPU test** (`scripts/bench_gpu_rescore.py`). `gpusw`, prFBA's GPU Smith-Waterman package (the CUDA tier of
`align_hits.py`), was tried as a drop-in for the base-level step:
- **Setup:** take minimap2's chained candidate windows, orient each read, and score every (read, window) pair on the
  RTX 5070 Ti. The scheme is minimap2-like: match 2, mismatch −4, gap −6/−2, local.
- **Agreement:** the GPU scores pick the same best genome as minimap2 for 99.78% of reads, and the identical tie set
  for 99.75%. Correctness is not the obstacle.
- **Speed:** all 72,840 reads ≤ 6 kb (131,314 pairs, 1.07 × 10¹² DP cells) took **60.6 s** at 17.6 GCUPS. The CPU
  base-level alignment does all 100k reads in 34.8 s.
- **Long reads:** 27% of the reads are over 6 kb, and `gpusw` refuses them. Its maximum query is about 6,100 bases.
- **Why:**
  - `gpusw` scores one pair per CUDA thread and keeps a query-length DP row in that thread's local memory
    (48 KiB);
  - it fills the full DP matrix, while minimap2's ksw2 fills only a band around the chain;
  - so long queries leave the GPU under-occupied: 17.6 GCUPS here, against the package's 77 GCUPS on 16S
    amplicons.
- **Verdict on that kernel:** not usable for reads. The fix is in the kernel's shape, not the GPU (below).
- **Cached index:** `build` now writes `db.<preset>.mmi` by default (`--no-index` skips it), and `classify`
  reuses it: −40% wall time on either backend.

**Warp-cooperative kernel (`gpusw.warp`, gpuSW branch `warp-cooperative-kernel`, 7:05–7:20 PM CST).**
- **Design:**
  - one (read, window) pair per 32-thread warp instead of per thread;
  - each lane holds K = 8 read columns of the DP row in registers;
  - window rows stream through as an anti-diagonal wavefront, and the left-neighbour cell arrives by
    `__shfl_up_sync`;
  - reads longer than 256 bases run as strips handing off through a per-warp buffer;
  - persistent warps take pairs longest-first from an atomic counter;
  - along the optimal path it carries matches and gap-compressed columns, so identity is minimap2's 1 − `de`;
  - an optional diagonal band comes from the minimap2 chain.
- **Correctness:** scores bit-exact with `gpusw.cpu_reference_score`; score, matches, columns and end cell
  bit-exact with a new pure-Python oracle (tests at K = 1/4/8, multi-strip and N bases). A band wider than the pair
  reproduces the full matrix bit for bit.
- **Speed on all 165,650 CAN_2 pairs** (reads up to 115 kb, no length cap):

  | kernel | time | DP cells computed | throughput |
  |---|---|---|---|
  | `gpusw`, one pair per thread (≤ 6 kb reads only) | 60.6 s | 1.07 × 10¹² | 17.6 GCUPS |
  | `gpusw.warp`, full matrix | 38.0 s | 3.83 × 10¹² | 100.8 GCUPS |
  | `gpusw.warp`, band max(500, 5% of read) | **8.3 s** | 0.79 × 10¹² | 95 GCUPS |
  | minimap2 base-level alignment, CPU, 6 threads | 34.8 s | (banded) | — |

  Same best genome as minimap2 for 99.5% of reads; identity within 0.005 of minimap2's for 95.6% of pairs.

**Tuning sweep** (7:57 PM CST, after FM's reboot; 30,000 CAN_2 reads, 58,051 pairs, banded):
- **Threads per pair:** fixed at 32, the warp, NVIDIA's lockstep unit, and the only scope of
  `__shfl_sync`. A bigger group per pair would trade shuffles for shared-memory barriers on every row and lengthen
  the wavefront fill. With tens of thousands of pairs, the GPU is already full.
- **Columns per lane K:**

  | K | 2 | 4 | 8 (default) | 12 | 16 |
  |---|---|---|---|---|---|
  | time | 0.86 s | **0.72 s** | 0.80 s | 0.97 s | 1.02 s |

  - Higher K costs registers and resident warps.
  - Unbanded, every K is bit-exact. Banded, K moves the strip-level band edges, so 0.03–0.18% of pairs score
    differently from K = 2.
- **Threads per block** (64 / 128 / 256): no effect, except that 256 slows K ≥ 12 (register file).
- **Short reads** (50,860 pairs, 150 bp read vs 250 bp window): about 0.05 s at any K (~35 GCUPS). The one-pair-per-
  thread `gpusw` call took 0.36 s, but that time includes its Python string encoding. Either way scoring is
  negligible next to chaining.

**GPU backend in `mag_read_lca.py classify` (`--backend auto`, the default, uses it when present).**
- **How:** minimap2 chains on the CPU (no `-c`); the best chain per (read, genome) defines an oriented read and a
  genome window (chain span, the read's overhangs, ±50 bp); `gpusw.warp` scores them banded. The slim PAF carries
  the GPU's AS and `de`, so `calibrate` and `--paf` reruns work unchanged. Genome sequences are cached once as
  `db.codes.npy`.
- **CAN_2 (100,087 reads):**

  | backend | wall time | breakdown |
  |---|---|---|
  | `--backend cuda` | **42.5 s** | 7.6 s one-time sequence cache, 21.5 s chaining, 5.6 s GPU scoring (170,733 pairs) |
  | `--backend cpu`, cached index | 61 s | |
  | index rebuilt every run | 102 s | |

  Chaining is now the bottleneck.
- **Agreement with the CPU backend:**
  - 98.6% of reads get the identical call; the rest sit at the 0.95 and 0.80 thresholds;
  - leave-one-MAG-out false leaf credit: 18.6% vs 18.5% at 0.95, and 4.4% vs 4.3% at 0.985;
  - the same thresholds are chosen;
  - own-read leaf precision against the CPU truth labels is 0.9955, a genuine cross-check this time, since the
    aligners differ.
- **Install:** the venv runs the gpuSW branch as an editable install (`uv pip install -e ~/Documents/gpuSW-warp`,
  gpusw 0.2.0 + `warp`). No other prFBA code imports `gpusw`.

## 10. What the leftover is: full UniRef90 Kaiju survey (CAN_1–CAN_5, 2026-12-04, 9:45–10:28 AM CST)

**Run.**
- Database: UniRef90 2026_03 from BERDL. The export finished 2026-12-03 at 1:29 AM CST: 121,494,192 representatives, of
  which 515 low-complexity records were removed by KBDL's ProteinSet validator. Built with `KBDLBuildProteinSurveyDB` on
  poplar: 122.4 M Kaiju sequences after splitting, 45.5 G residues, a 67 GB `kaiju.fmi`, 3 h 13 min, 121 GB peak RSS.
- Survey: `KBDLReadProteinSurvey` on the five seeded 100k-read nanopore subsamples, with the same parameters as the
  2026-12-01 smoke test (Kaiju greedy, defaults).
  - First it subtracts every read that aligns to one of the 291 MAGs (minimap2 map-ont, ≥ 80% identity over
    ≥ 200 bp). That reproduces the pilot's strict leftover: CAN_2 subtracted 78,890 reads, against 78,888.
  - Then Kaiju classifies only the rest.
  - Each sample took 7–17 min at 4 threads and 73 GB RSS.
- Outputs: `work/uniref90_survey/`. Analysis: `scripts/uniref90_leftover_profile.py` → `leftover_profile.json`.

**Result 1: UniRef90 classifies 54–64% of the leftover; 6–8% of all reads stay unknown.**

| sample | leftover reads (% of all) | UniRef90 classifies | at species / genus / family / above | MAG-protein Kaiju classifies the same reads | only UniRef90 / only MAG-protein | still unclassified (% of all reads) |
|---|---|---|---|---|---|---|
| CAN_1 | 17,462 (17.5%) | 59.9% | 8,055 / 1,440 / 272 / 691 | 47.3% | 3,349 / 1,142 | 7.0% |
| CAN_2 | 21,197 (21.2%) | 63.4% | 9,921 / 2,181 / 450 / 892 | 49.8% | 4,253 / 1,359 | 7.7% |
| CAN_3 | 19,793 (19.7%) | 63.8% | 9,465 / 1,841 / 444 / 875 | 48.9% | 4,087 / 1,149 | 7.1% |
| CAN_4 | 13,448 (13.5%) | 53.5% | 5,120 / 1,271 / 179 / 622 | 45.3% | 2,175 / 1,079 | 6.3% |
| CAN_5 | 13,885 (13.8%) | 55.9% | 5,210 / 1,657 / 124 / 773 | 44.1% | 2,785 / 1,151 | 6.1% |

- The 3% UniRef90 slice of the smoke test classified 16% of CAN_2's leftover; the full database classifies 63%.
- Its spurious eukaryotic hits (598 in CAN_2, e.g. *Symbiodinium*) shrink to 145. That was the sparse-database artifact.

**Result 2: the leftover is bacterial.**
- Pooled over the five samples (85,785 leftover reads, 51,483 classified):
  - Bacteria 50,863;
  - Eukaryota 443 (0.5% of the leftover);
  - Archaea 52;
  - viruses 19;
  - 106 above the domain.
- So the unassigned mass is not a hidden eukaryote, phage or plasmid fraction. It is bacteria that the catalogue does
  not cover at ≥ 80% DNA identity.

**Result 3: about 60% of genus-level calls fall in genera the catalogue already has.**
- Of reads Kaiju places at genus or below, 55–61% per sample fall in one of the catalogue's 178 GTDB genera. At family
  level the figure is 36–49%.
- Pooled, the leading genera are catalogue genera: *Competibacter* 10,234 reads, *Accumulibacter* 7,129, *Thauera*
  4,934, *Contendibacter* 1,069, *Flavobacterium*, *Pseudoxanthomonas*, *Hydrogenophaga*.
  - These are strain or species relatives of binned MAGs: the §3 "relative, not the MAG" class.
  - Report them as **clade mass** under the MAG's genus, never as MAG abundance.
- The rest are genera with no MAG: *Cloacibacterium* 1,068 reads, *Aromatoleum* 676, *Pseudomonas* 376,
  *Methylomonas* 260, *Phototrophicus*, *Acidovorax*, *Nitrosomonas*, *Roseateles*, *Stenotrophomonas*,
  *Dechloromonas*, *Burkholderia*.
  - These are candidates for unbinned organisms, and for prFBA lineage-level members (README §6 step 4).
- **Caveat:** the comparison is by name, NCBI against GTDB, after stripping prefixes, quotes, "Candidatus" and the GTDB
  "_A" suffix. GTDB renames some NCBI genera and has placeholder genera with no NCBI name (for example, part of
  *Dechloromonas* is likely placed in *Azonexus* in GTDB). So "not in the catalogue" is an upper bound.
- **Per-read Kaiju species calls are not species abundances.** §3 showed that protein-level leaf calls go to the
  nearest relative. Use the genus and family roll-up.

**Result 4: nucleotide and protein do not compete on these reads.**
- `scripts/nt_vs_kaiju.py --kaiju-taxonomy` compares the nucleotide classifier (291 MAGs, default knobs) with UniRef90
  Kaiju on the same leftover reads. The nucleotide classifier places only 0.2–1.0% of them: 51–208 reads per sample,
  all clade calls from sub-threshold alignments.
  - Where both reach a family, they disagree more often than they agree (e.g. CAN_2: 68 same, 116 different).
  - These are the weakest nucleotide calls; the sample is too small to tune on.
- So the division of labour in §7 holds:
  - nucleotide tiers credit MAGs;
  - UniRef90 Kaiju profiles the 13–21% of reads that the MAGs do not explain, at genus and family level.
- Bug fixed on the way (2026-12-04): `mag_read_lca.Taxonomy.from_dmp` keeps the last `names.dmp` line per taxid. For
  NCBI's dump, that is an authority, synonym or common name, not the scientific name ("Hydrogenophaga Willems et al.
  1989", "bacteria").
  - The two analysis scripts now read scientific names themselves (`scientific_names()`).
  - The shared module is unchanged, because the campaign workers import it live, and its MAG databases have one name
    per taxid.
  - The earlier same-taxonomy comparisons in §8 are unaffected.

## Files

| path | what |
|---|---|
| `~/Documents/prFBA/mag_read_lca.py` | `build` / `classify` / `calibrate` |
| `~/Documents/prFBA/tests/test_mag_read_lca.py` | taxonomy, ties, tiers, Phred gate, tie band, end-to-end minimap2 + `kaiju2table` |
| `scripts/run_nt_lca.sh` | the two lanes: `mag` (acceptance, 291-MAG DB, LOO A/B), `ext` (+152 references, LOO A/B) |
| `scripts/rescore_nt_lca.sh`, `scripts/calibrate_nt_lca.sh` | re-decide saved PAFs under new knobs; calibrate both DBs |
| `scripts/nt_lca_compare.py` | read-by-read comparison of two runs |
| `scripts/run_nt_lca_5samples.sh` | CAN_1, CAN_3, CAN_4, CAN_5: lanes `mag`, `ext` (nucleotide) and `kaiju` (MAG-protein Kaiju) |
| `scripts/nt_vs_kaiju.py` | nucleotide LCA vs Kaiju per read: agreement matrix, per-MAG leaf shares, by read status; `--kaiju-taxonomy` for a Kaiju DB on another taxonomy |
| `results/uniref90_survey/` (tracked copy of the small files) and `work/uniref90_survey/` | §10: UniRef90 Kaiju outputs per sample (`CAN_k_sub100k.kaiju.out`), survey JSONs and logs, the build record, the NCBI taxonomy the index uses, `leftover_profile.json` |
| `scripts/uniref90_leftover_profile.py` | §10 analysis: rank reached, domain, catalogue-genus share, UniRef90 vs MAG-protein reach |
| `scripts/uniref90_chain.sh` | export → conform → copy to poplar → build chain (FM unit `kbdl-uniref90-chain`; poplar calls only through an existing ControlMaster) |
| `scripts/bench_gpu_rescore.py` | the GPU rescoring benchmark of §9 (`--kernel thread|warp`, `--band-min`) |
| `work/nt_lca/cmp/`, `work/nt_lca/bench/` | §8 comparison JSONs; §9 timing logs and GPU benchmark JSONs |
| `nt_lca_knobs_ont_strict.json`, `nt_lca_knobs_ont_strict_q.json` | calibrated strict profiles |
| `work/nt_lca/db_{mag,ext}*/` | DBs (`db.fna` kept for the two full DBs; leave-out DBs keep only taxonomy and genomes.tsv) |
| `work/nt_lca/refs/`, `work/nt_lca/meta/refs_manifest.tsv` | the 152 step-1 references (113 copied from poplar's GTDB r232 tree, 39 linked from `work/kbdl_members`) and their GTDB lineages |
| `work/nt_lca/out/` | per-run `.reads.tsv`, `.mags.tsv`, `.nodes.tsv`, `.rank_*.tsv`, `.summary.json`, `.paf.gz`; `calibration_{mag,ext}.json`; `compare_mag_vs_ext*.json` |

Reproduce (FM, about 10 minutes in total):
```bash
P=~/Documents/prFBA/kaiju_read_recruitment
systemd-run --user --unit=nt-lca-mag --collect -p MemoryMax=24G -p CPUWeight=20 --setenv=THREADS=6 $P/scripts/run_nt_lca.sh mag
systemd-run --user --unit=nt-lca-ext --collect -p MemoryMax=24G -p CPUWeight=20 --setenv=THREADS=6 $P/scripts/run_nt_lca.sh ext
# when both finish:
$P/scripts/calibrate_nt_lca.sh
cd $P/work/nt_lca && ~/Documents/py_venv/bin/python $P/scripts/nt_lca_compare.py --db db_ext --a out/mag_full --b out/ext_full --out out/compare_mag_vs_ext.json
```
