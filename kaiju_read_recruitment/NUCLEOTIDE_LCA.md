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
3. **Add the references.** At 0.95 they recover 78% of a missing MAG's reads at 3% false credit, and they add 2.5
   points of leaf credit per sample. The 155 MAGs without a same-species reference need the GEM/SPIRE search (README §8).
4. **Recalibrate per platform.** These thresholds are for Q17–22 nanopore reads in one sample. Illumina reads
   (`--preset sr`) have far fewer errors, so their own-read identity sits nearer 1 and the gate should move up. The
   `calibrate` run takes about 2 minutes once the leave-out PAFs exist.
5. Not done here:
   - decoy references (same-genus genomes that belong to no MAG), which would let the LCA climb for unbinned
     congeners;
   - CAN_1, CAN_3, CAN_4 and CAN_5;
   - a Bracken-style redistribution of clade mass onto leaves (allowed only as a labelled upper bound).

## Files

| path | what |
|---|---|
| `~/Documents/prFBA/mag_read_lca.py` | `build` / `classify` / `calibrate` |
| `~/Documents/prFBA/tests/test_mag_read_lca.py` | taxonomy, ties, tiers, Phred gate, tie band, end-to-end minimap2 + `kaiju2table` |
| `scripts/run_nt_lca.sh` | the two lanes: `mag` (acceptance, 291-MAG DB, LOO A/B), `ext` (+152 references, LOO A/B) |
| `scripts/rescore_nt_lca.sh`, `scripts/calibrate_nt_lca.sh` | re-decide saved PAFs under new knobs; calibrate both DBs |
| `scripts/nt_lca_compare.py` | read-by-read comparison of two runs |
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
