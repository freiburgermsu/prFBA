# Best hits of reads and contigs on the `_c` genomes' gene DNA: pilot result

R2A_B_H2O.v2, Wed 2026-12-09. The rule is RULE.md, including its smoke outcome (contigs at `-N 1000`). Everything here
is a pilot on the pre-V3 step-8 run, and every count of read pairs is of step 8's 1-in-9.531 sample unless it says
"× 9.531".

## Run

- **Targets.** 4,884,825 genes with DNA from the 2,234 `_c` genomes, deduplicated on the DNA itself to 3,508,342
  unique sequences (3.64 Gb of 5.01 Gb). Built 9:45–9:49 AM CST.
- **Ceiling.** A `_c` genome holds one gene per function, so its DNA is a subset of its references' genes. Its gene bp
  over its top reference's CDS bp: median 0.48 for the 1,148 single-reference genomes (10th–90th percentile
  0.29–0.65); median 0.56 over all genomes. About half of a reference's coding sequence is not in the genome a read is
  compared against.
- **Mapping.** On FM, unit `cpg-hits-full`, 9:52–9:57 AM CST. Each minimap2 run took about 2 minutes, mostly the index
  build, with a peak RSS of 25–31 GB.
  - Reads: step 8's 2,000,000 sampled pairs, at `-N 50`.
  - Contigs: its 38,521 contigs, at `-N 1000`.
- **Corrections before these numbers.** The best-hit tables were rerun twice. Neither change touched the mapping or the
  per-fragment best hits.
  - The one pooled cluster (27) was first labelled `other`; it now reads step 9's pool outcome.
  - The per-genome totals first included the 18,232 sampled pairs that production step 6 already credits; RULE 6
    reports those apart, and they are now excluded.

## Which fragments hit a `_c` genome

| step-8 fate | read pairs | with a hit | unique best | contigs | with a hit |
|---|---:|---:|---:|---:|---:|
| clustered | 318,289 | 142,471 (44.8%) | 60,843 | 9,552 | 5,031 |
| uninformative (> 50 REFDB genomes) | 8,627 | 6,178 (71.6%) | 1,736 | 26 | 11 |
| no hit (the negative control) | 1,673,084 | 571 (0.03%) | 84 | 28,943 | 14 |

- These rows count every pool fragment, including the 57,078 clustered pairs that production step 6 now credits.
- **The negative control holds.** Step 8's no-hit fragments almost never hit, as expected: the targets are genes of
  genomes step 8 already searched.
- **The cap.** 4,791 hit pairs (3.2%) have a mate at minimap2's 50-secondary cap. 2,888 of them are step-8
  uninformative pairs. Only 2 fragments have more than 50 genomes in their top set.

Clustered and uncredited read pairs, by where taxfold and cluster_pgenome sent their cluster:

| destination of the cluster | read pairs | with a hit | best-hit identity, median | identity ≥ 0.95 | unique best |
|---|---:|---:|---:|---:|---:|
| its own `_c` genome | 110,003 | 66,761 (60.7%) | 0.961 | 58.8% | 42.7% |
| folded onto a QC-passed MAG | 66,818 | 20,849 (31.2%) | 0.957 | 55.0% | 70.1% |
| folded onto a failed-QC MAG | 55,231 | 31,510 (57.1%) | 0.960 | 59.4% | 26.2% |
| abstained: score below the 0.01 floor | 27,165 | 4,648 (17.1%) | 0.978 | 72.9% | 50.4% |
| abstained: tier below family | 836 | 347 (41.5%) | 0.975 | 66.9% | 63.1% |
| pooled cluster genome | 1,158 | 124 (10.7%) | 0.973 | 58.9% | 32.3% |

The 57,078 clustered pairs that production step 6 now credits are left out of this table; 18,232 of them hit.

## Do a `_c` genome's own members find it?

This is retention, not validation: the genome was built from these members' hits, so finding it is expected by
construction.

| `_c` members | n | hit any `_c` genome | own genome in the top set | own genome the unique best | best is another genome, own not in the top set |
|---|---:|---:|---:|---:|---:|
| read pairs | 110,003 | 66,761 (60.7%) | 56,033 (50.9%) | 23,380 (21.3%) | 10,728 (9.8%) |
| contigs | 2,952 | 1,886 (63.9%) | 1,437 (48.7%) | 472 (16.0%) | 449 (15.2%) |

- **The baseline.** In step 8, 105,668 of the 110,003 member pairs (96.1%) hit one of their own genome's references,
  and 2,893 of the 2,952 contigs (98.0%). The references' whole genomes were searched there.
  - Against the genes, the own genome is in the top set for 53.0% of those pairs and 49.6% of those contigs.
  - So about 40% of the members lose their own genome. Their sequence matched the reference but has no gene in the
    `_c` genome: non-coding DNA and RNA genes (the targets are CDS only), functions kept once, and copies taken from
    another reference. How the loss splits among these was not measured.
  - Per genome, the share of members that find their own genome has a median of 0.50 (1,390 genomes with at least 20
    member pairs). It hardly tracks the bp ceiling (Spearman 0.09).
- **Why only 21% are a unique best.** The median top set holds 2 genomes within 0.9 of the best score. Genomes that
  share a reference share its genes and tie exactly, but near-ties between relatives count too; how many ties are exact
  was not measured.
- **Why 10% land elsewhere.** Their best genome scores higher than their own genome by more than the 0.9 window. Only
  25% of those best genomes share a reference with the member's own genome. Presumably the rest carry a closer
  relative's copy of the gene; this was not measured.

## Per genome: hit mass is not cluster mass

Uncredited read pairs whose top set holds a genome, split 1 / `n_top` (`genome_hits.tsv`): 130,980 sampled pairs in
all.

| where the pairs come from | sampled pairs | share |
|---|---:|---:|
| members of the genome's own clusters | 34,750 | 26.5% |
| members of other `_c` genomes | 32,011 | 24.4% |
| clusters folded onto a failed-QC MAG | 31,510 | 24.1% |
| clusters folded onto a QC-passed MAG | 20,849 | 15.9% |
| step-8 uninformative or unclustered pairs | 6,741 | 5.1% |
| abstained clusters | 4,995 | 3.8% |
| the pooled cluster | 124 | 0.1% |

- **40% of the hit mass is reads that taxfold already folded onto MAGs.** They follow their cluster's references:
  - for 67.8% of the 52,359 folded-origin pairs with a hit, the top set holds a `_c` genome carrying their cluster's top
    reference (79.8% for failed-QC folds, 49.7% for QC-passed folds);
  - for 28.6%, it holds one carrying a step-1 reference of the MAG they were folded onto.
  - Hypothesis: they land on `_c` genomes because the MAGs are not targets here. Step 6 did search the MAG contigs and
    references and left these pairs uncredited, so this is untested; option 1 below tests it.
  - Example: `Hyphomicrobiales.16_c` (cpg.1824) was built from 9 sampled pairs. Its references are 2026785.17 and
    2026775.30, which is the step-1 reference of the failed-QC MAG maxbin2.Bin.025 (`final/selection.json`).
  - It attracts 2,004 sampled pairs (split over ties). 1,783 of them come from failed-QC folds, mostly cluster 1, which
    taxfold folded onto Bin.025.
  - 13 `_c` genomes take more than 1,000 such pairs each, 22,455 in all. Twelve are SAR11 (Pelagibacter, IMCC9063,
    Fonsibacter), and most were built from fewer than 30 sampled pairs.
- **The two abundances barely agree.** Over the 2,234 genomes, hit pairs over member pairs has a median of 0.87
  (10th–90th percentile 0.29–8.4). 468 genomes more than double and 538 fall below half. The rank correlation of the
  two masses is 0.25.
  - For the 112 genomes with at least 100 member pairs, members are a median 80% of their hit mass. But hit mass is
    only a median 0.34 of their member mass.
- **Contigs show the same pattern.** 5,056 contigs hit; 770 land on their own genome, and 2,748 come from folded
  clusters.

## How much of a read a hit covers

A hit needs only a positive score. Identity reads the aligned columns only, so a short conserved stretch can be a
"hit" at high identity: the trap RESULT.md of cluster_pgenome describes for S(top).

| uncredited read pairs with a hit | n | aligned fraction of the pair, median (IQR) |
|---|---:|---|
| `_c` members | 66,761 | 0.42 (0.17–0.87) |
| folded onto a failed-QC MAG | 31,510 | 0.90 (0.50–1.00) |
| folded onto a QC-passed MAG | 20,849 | 0.47 (0.23–0.95) |
| abstained below the floor | 4,648 | 0.13 (0.11–0.21) |
| not clustered in step 8 | 6,741 | 0.26 (0.16–0.47) |

A pair is 2 × 150 bp, so 0.5 is one whole mate. With a floor of 0.5:
- 25.0% of `_c` member pairs hit, and 22.9% have their own genome in the top set;
- the own share of the hit mass falls from 26.5% to 22.9%;
- the folded share rises from 40.0% to 53.1%;
- the abstained-floor hits fall from 4,648 to 161, so cluster 2's "hits" are short fragments.

The tables above use no floor, as the rule defined.

## What this means

- **The DNA works as a target, within limits.** The negative control is clean, and the median identity is 0.96. But the
  median `_c` member hit covers 42% of the pair, and only 25% of members hit with a whole mate's worth.
- **As an assignment rule, "best hit among `_c` genomes" is not usable yet.** Three reasons:
  - **Missing sequence.** 96% of members hit their own references in step 8, but only 53% of those find their own
    genome's genes. CDS-only targets with one gene per function leave much of each reference out.
  - **No competitors.** MAGs and REFDB genomes are not targets. Reads of clusters folded onto MAGs therefore move to
    `_c` genomes that share the MAG's reference.
  - **Double counting.** These hits overlap with taxfold's folds and the MAG pairs, so they must not be added to
    either. They are reported beside them.
- **What would make it an assignment** (Andrew's call; nothing is done):
  1. Put the competitors in the index: each MAG's contigs and references. These are the probabilistic genome's
     nucleotide stand-in, per the owner's memo.
  2. Give `_c` genomes every reference CDS, not one per function, or their references' whole contigs. Only whole
     contigs would recover reads from non-coding DNA and RNA genes.
  3. Require an aligned-fraction floor for a hit, such as one whole mate.
  4. Assign only reads that taxfold and step 6 left unassigned.
  5. Map all 19.06 M uncredited pairs instead of the 2 M sample, which removes the 9.531 factor.

## Files

- `pilot_R2A_B_H2O_v2/`:
  - `summary.json`: tallies by step-8 fate, by destination, credited pairs and `_c` members, plus the target counts;
  - `genome_hits.tsv`: per genome, the genomes.tsv columns plus hit pairs and contigs, in total and by origin
    (`hit_pairs_own`, `hit_pairs_cgenome`, `hit_pairs_fold_pass`, …) and × 9.531 (`hit_pairs`);
  - `fragment_hits.parquet`: the 154,276 fragments with a hit, with their step-8 status, cluster, destination, own
    genome, credited flag, best genome, score, identity, matched bases, top set, cap flag.
- Git-ignored, in the worktree's `mag_pipeline/runs/_cpg_hits/`:
  - `targets.fa`, `targets_map.npz`, `targets.json`;
  - `reads.paf.gz`, `contigs.paf.gz`, the smoke PAFs;
  - `run_smoke.sh`, `run_full.sh`, the logs.
- Code: `mag_pipeline/cpg_hits.py`. Tests: `mag_pipeline/tests/test_cpg_hits.py` (3).
