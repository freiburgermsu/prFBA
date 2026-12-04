# Kaiju-style protein-level read recruitment for MAG abundance

Status: exploration (started 2026-12-01). Design plus a bounded pilot on CAN_2 nanopore reads.
Nothing here is wired into the prFBA builders or the community models.

## 1. Question

MAG abundances in a metagenome come from reads that map back to the MAGs. Reads that do not map are
dropped: CoverM reports them as `unmapped`, and the nanopore sheet reports them as "Unassigned".
In EmilyKin that is 13-21% of the nanopore reads per CAN sample at >= 80% identity over >= 200 bp
(`EmilyKin/leftover_reads_analysis/REPORT.md`). About 71% of those reads align to nothing in the
catalogue and were never profiled, because no Kraken2/SingleM was available.

Kaiju classifies reads by protein-level matches, which reach more divergent sequence than
nucleotide matching does. The question is whether that logic can credit some of the leftover reads
to the MAGs, and on what terms, so that they count toward MAG abundance.

## 2. How Kaiju works

Sources: the Kaiju 1.10.4 source code (built here, `work/tools/`), the README, and Menzel, Ng and
Krogh, *Nat Commun* 7:11257 (2016), PMC4833860.

**Per read** (`src/ConsumerThread.cpp`):
1. **Six-frame translation, split at stops.** Both strands are translated in 3 frames each. Each stop
   codon ends a fragment. Fragments shorter than `m` = 11 aa are dropped, so a read shorter than
   33 nt is unclassified before any search. The mates of a pair share one fragment pool.
2. **Fragment order.** Greedy mode sorts fragments by their BLOSUM62 self-score (the best score they
   could reach). MEM mode sorts by length. Fragments are searched best-first, and the search stops
   once the next fragment cannot beat the current best. A read is classified by its single best
   fragment, not by the sum over its genes.
3. **Search.** The protein database is held as a Burrows-Wheeler transform / FM-index with a sparse
   suffix array (`kaiju-mkbwt`, `kaiju-mkfmi`).
   - MEM mode: maximal exact matches of at least `m` aa.
   - Greedy mode (default): 7-aa exact seeds, extended with up to `e` = 3 substitutions (each tried
     in BLOSUM62 order). The score is the BLOSUM62 sum and must be at least `s` = 65. An E-value
     filter (E <= 0.01, from the database length × query length × 2^-bitscore) is on by default.
4. **Low complexity.** SEG masking is on by default, and masked pieces are never searched.
5. **Ties to LCA.** All database sequences with the best score are kept (at most 20, `max_matches_SI`).
   The read gets the lowest common ancestor of their taxa in `nodes.dmp`. A tie across two genera
   lands at the family node. There is no first-hit rule.
6. **Output.** `C/U`, the read, and the taxon. With `-v`: the score, the taxa and accessions of the
   best matches, and the matched peptide(s).

**Per sample.** `kaiju2table` counts reads per taxon at a chosen rank, as percentages with or
without the unclassified reads. It does **not** normalize by genome length, and it does **not**
redistribute reads that stopped at a higher rank. (Bracken does that for Kraken: an EM step that uses
how each reference genome's own reads get classified.) `kaiju-mergeOutputs` combines Kaiju with a
nucleotide classifier per read. The paper's real-metagenome analysis merges Kaiju and Kraken this
way.

**Custom databases.** Any protein FASTA whose headers end in `_<taxid>`, plus a `nodes.dmp`. The
taxon is the text after the **last** `_`, so MAG names such as `CAN_1_bin.148` cannot be used as
headers as they are.

**What the paper shows.**
- *Exclusion benchmark:* 882 genomes from the 242 genera with 2-10 complete genomes. Each genome is
  removed from the reference in turn, its congeners stay, and its simulated reads (ART; Illumina
  100/250 nt, 454) are classified.
- At genus level, for genera with 2 genomes: Kaiju Greedy-5 sensitivity 29% (100 nt SE) and
  59% (250 nt PE), against 16% and 36% for Clark-k31. At phylum level Kaiju is about 10 points above
  Kraken and Clark. Phylum precision is above 90% for all tools, and Kaiju's is "marginally lower"
  at 250 nt.
- *Real metagenomes:* Kaiju classified 13.1-48.8% (MEM) and 17.8-56.6% (Greedy-5) more reads than
  Kraken.
- *Resources:* 5.6 GB peak RAM for the 2,724-genome index.

**What the paper says it cannot do.** These caveats are the authors':
- It cannot classify reads from non-coding DNA.
- **When the sequenced strains are in the database, it is less sensitive than nucleotide
  classifiers.**
- Short reads give short peptides, so many reads stop at higher ranks.
- The evolutionary distance to the reference is unknown in advance, so the cutoff is hard to choose.
- Strain-level typing belongs to nucleotide methods.

So Kaiju is a *complement* to nucleotide mapping, applied to what nucleotide mapping misses. That is
the cascade proposed here.

## 3. Kaiju mapped onto prFBA

| Kaiju | prFBA (this repo) | Adaptation for MAG read recruitment |
|---|---|---|
| Reference = proteins labelled with NCBI taxa | Reference = BV-BRC genomes reached by 16S alignment or MAG ANI (`mag_skani_hits.py`) | Reference = the MAGs' own proteins, each MAG a **leaf** (`scripts/build_kaiju_mag_db.py`) |
| `nodes.dmp` (NCBI tree) | GTDB / NCBI lineages of the references | A synthetic tree: root → GTDB lineage of each MAG (GTDB-Tk R232) → MAG. With dRep at 95% ANI, every leaf is its own species |
| All equally best hits → **LCA** | **Exact-tie union** over equally scoring references; tiered abstention (species/genus/family bands) | Same rule: a read tied across MAGs goes to their LCA node, not to either MAG |
| Score cut-offs (`m`, `s`, `e`, E-value), with distance "not known a priori" | Identity bands calibrated on a self-inclusion / **self-exclusion** panel (0.987 / 0.995) | A **score gate τ** calibrated the same way: recovered reads as self-inclusion truth, leave-one-MAG-out as self-exclusion (§5) |
| Genome-exclusion benchmark (congeners kept) | 10k-organism self-exclusion validation | Leave-one-MAG-out on real reads. Stricter: dRep leaves no conspecific behind |
| `kaiju2table` counts reads at a rank; no redistribution | k/n and E3 probabilities spread confidence over a tie set | Credit to a MAG leaf only above τ. Keep below-τ and tied reads as **clade mass** at the LCA node. Any redistribution (Bracken-style EM, prFBA-style probability weights) goes in a separate, labelled column |
| `kaiju-mergeOutputs` (nucleotide + protein per read) | edlib prefilter → exact Smith-Waterman cascade | Nucleotide competitive mapping first; protein recruitment **only on the leftover** |

**The pilot refuted the two "score gate τ" cells above (§5.2-5.3).** No τ separates a MAG's own reads
from reads of absent relatives. Leftover leaf calls go to `clade_mass`, not to MAGs.

## 4. Design

> **Revised after the pilot (§5).** The pilot did not support the first draft below. With a
> database of MAG proteins only, protein-level leaf calls on leftover reads **cannot be credited to
> MAGs at any controlled error rate**. So the `protein_leaf` column is **not populated** from a
> MAG-only database. What Kaiju's logic contributes here is the `clade_mass` column: a protein-level
> profile of the leftover that nucleotide mapping never classified. Unassembled reads can still
> reach MAG abundance, but by *nucleotide* routes (§6): a calibrated relaxed-alignment rule, and a
> pangenome extension built from prFBA's ANI front end. Kaiju's own paper predicts this: where the
> strains are in the reference, nucleotide methods are the more sensitive. The first draft is kept
> below, with the pilot's verdict marked on each step, because the gate it proposed is what the
> pilot tested.

The cascade, per sample, as first proposed:

1. **Nucleotide first (exists).** Competitive mapping to the 291 MAGs: minimap2 `map-ont` for
   nanopore, bwa-mem2 + CoverM for Illumina. This gives `R_nt[j]` per MAG and the leftover set `L`.
2. **Protein recruitment of `L`** with Kaiju against the MAG-leaf database (§3). The database is
   small: 992,209 pyrodigal proteins, 317 M residues, a 443 MB index built in 1 min with 1.3 GB RAM.
3. **Gate.** A read counts for MAG `j` only if Kaiju's call is the leaf `j` (no tie with another MAG)
   **and** its score is >= τ. A below-τ leaf call is demoted to the MAG's genus node. An internal-node
   call stays at its node.
   *Pilot verdict:* no τ works. A length-aware τ that holds false species credit at <= 5% admits
   1 of 21,199 leftover reads. Every leaf call on a leftover read is therefore demoted.
4. **Report three numbers per MAG per sample, never summed silently:**
   - `nt_direct` (today's value);
   - `protein_leaf` (gated recruitment). *Pilot verdict: empty from a MAG-only database. Do not
     populate it.*
   - `clade_mass`: reads at genus/family/... nodes. This stays its own column, so the "bounded
     Unassigned remainder" framing survives. A Bracken-style EM onto the leaves under each node is
     allowed only as a labelled upper bound. *Pilot verdict: this is the product.* Report it at
     family rank as well as genus rank: an absent organism's reads land on a same-genus MAG only
     when the catalogue has one (set B in §5).
5. **Where it plugs in.**
   - (a) `mag_metagenome_abundance.csv` (CoverM; the `unmapped` row is the target).
   - (b) The nanopore read-share columns of `mag_percell_abundance.csv`.
   - (c) **Not** the current community models: `community_modeling/config_r13.json` takes member
     abundances from 16S amplicons (`relative_abundance.json`) and renormalizes them over the
     modeled members. This changes them only if the abundance basis is switched to metagenome reads.
     Even then, renormalization means only *uneven* recruitment across MAGs moves anything.

**The trap the gate exists for.** The earlier leftover analysis found *Pseudoxanthomonas*.23, an
unbinned species at only 94.9% 16S identity to the nearest of four *Pseudoxanthomonas* MAGs. Protein
search will match its reads to those MAGs. Kaiju's LCA protects against this only when two or more
MAGs tie. A genus with a single MAG is a leaf, and it would absorb every congeneric read. The gate
has to be on score, calibrated against reads from organisms that are known to be absent.

## 5. Pilot (CAN_2 nanopore, 100k reads)

**Scope.** One sample (CAN_2, the lowest recovery), one seeded random subsample of 100,087 nanopore
reads, nanopore only, Kaiju greedy mode at its defaults (`e` 3, `s` 65, E 0.01, SEG on). The
direction of the results should hold generally; the percentages are CAN_2's. Run 2026-12-01
(CST) on FM with 4 threads.

**Setup.**
- Proteins: pyrodigal on `EmilyKin/dereplicated_genomes/` (291 MAGs → 992,209 proteins). The older
  `kofamscan/all_mags.faa` covers the 276-MAG catalogue and lacks 16 of the 291.
- The recovered/leftover split re-runs the earlier analysis's minimap2 index and rule (identity
  1 − de >= 0.80 over a >= 200 bp alignment). It gives **78.82% recovered**, against 78.86% in
  `leftover_reads_analysis/REPORT.md`.
- Resources: the Kaiju index took 1 min and 1.3 GB to build (443 MB on disk). Kaiju on all 100k
  reads took 1 min 48 s and 0.54 GB. minimap2 took 98 s and 5.2 GB.

### 5.1 Calibration on recovered reads (the MAG is present)

These are the 78,888 reads whose MAG is known from nucleotide mapping.

| Kaiju call | reads | share |
|---|---|---|
| the right MAG's leaf | 61,512 | 78.0% |
| climbs to an ancestor of that MAG (LCA) | 8,725 | 11.1% |
| another MAG's leaf | 6,869 | 8.7% |
| an internal node off the MAG's lineage | 266 | 0.3% |
| unclassified | 1,516 | 1.9% |

Leaf precision is 0.90, and it stays 0.90-0.91 as τ rises from 65 to 300.

The 8.7% that go to another MAG were not investigated. Likely causes are contaminating contigs in
bins, mobile elements, or a protein best hit that differs from the nucleotide best hit. Kaiju score
does not separate them from correct calls.

### 5.2 Leave-one-MAG-out (the MAG is absent)

This is the analogue of prFBA's self-exclusion test. Two databases each drop one MAG per genus.
dRep at 95% ANI means no conspecific MAG remains.
- **Set A:** 10 abundant MAGs from genera that keep other MAGs in the catalogue (Competibacter,
  Accumulibacter, Pseudoxanthomonas_A, OLB5, Leptovillus, UBA5066, Simplicispira, Dokdonella,
  Proximibacter, Zoogloea).
- **Set B:** 7 MAGs that are the only one of their genus (Thauera, Lysobacter_I, JAEULV01, CFX2,
  SpSt-398, Pseudoxanthomonas, Contendibacter).

Their 41,730 recovered reads were classified again.

| | set A (26,328) | set B (15,402) | both |
|---|---|---|---|
| credited to **another MAG's leaf** | 78.1% | 68.2% | **74.4%** |
| … of which that MAG shares the genus | 64.2% of reads | — | |
| … of which that MAG shares only the family | 6.3% | 51.9% of reads | |
| climbs to a correct clade node | 13.2% | 3.2% | 9.5% |
| an internal node off the MAG's lineage (a tie among MAGs of another genus) | 0.7% | 12.0% | 4.9% |
| unclassified | 8.0% | 16.6% | 11.2% |

So even when Kaiju's tie rule does climb for a single-MAG genus, it lands in the wrong genus about
one read in eight.

One caveat on set B: CAN_2_bin.159 (*Pseudoxanthomonas*) and CAN_5_bin.177 (*Lysobacter_I*) are
both Xanthomonadaceae and were removed together. Each therefore lost a possible same-family
recipient. That changes which MAG receives the reads, not the 68% credited to some other MAG.

The mechanism, observed directly:
- Removing *Competibacter* CAN_2_bin.85 (11,429 reads) sends 3,627 of its reads to CAN_5_bin.106
  and 1,874 to CAN_4_bin.192.
- Removing *Pseudoxanthomonas_A* CAN_2_bin.125 sends 2,060 of its 2,464 reads to CAN_3_bin.13.
  This is the *Pseudoxanthomonas*.23 trap, made concrete.
- Removing *Thauera* CAN_4_bin.236, the only Thauera MAG, sends 1,144 of its reads to
  *Azoarcus_F* coasm_bin.131.

Kaiju's LCA protects against this only when two MAGs tie exactly. With long nanopore peptides, exact
ties are rare.

### 5.3 A score gate cannot separate the two

The global τ curve:

| τ | recovered: right leaf | recovered: leaf precision | LOO: false leaf credit | leftover: leaf calls |
|---|---|---|---|---|
| 65 (default) | 78.0% | 0.900 | 74.5% | 43.6% |
| 100 | 77.7% | 0.900 | 72.5% | 39.5% |
| 150 | 76.0% | 0.902 | 64.3% | 25.6% |
| 200 | 74.0% | 0.905 | 56.3% | 16.1% |
| 300 | 68.4% | 0.911 | 42.7% | 5.6% |

Scores grow with the read's longest frameshift-free run, so a fair gate is set per read-length
stratum (`pilot/length_aware_gate.json`):

| read length | τ for ≤5% false credit | right-leaf recall kept | leftover leaf calls passing | τ for ≤10% | recall | passing |
|---|---|---|---|---|---|---|
| 200-500 | 435 | 24% | 0 | 350 | 40% | 11 |
| 500-1,000 | 715 | 24% | 1 | 535 | 42% | 1 |
| 1,000-3,000 | 1,095 | 23% | 0 | 860 | 38% | 0 |
| ≥3,000 | 1,590 | 20% | 0 | 1,270 | 35% | 0 |
| **total** | | | **1 of 21,199** | | | **12** |

The reason is visible in the median leaf-call scores per stratum:

| | own reads | LOO false calls | leftover leaf calls |
|---|---|---|---|
| median score range across strata | 354-1,218 | 194-496 | 133-188 |

Leftover leaf calls score **below even the false calls of absent congeners**. As a population they
look like reads from organisms *more* distant from every MAG than a removed congener is. They do not
look like the MAGs' own reads that nucleotide mapping happened to miss.

That reading is the likelier one, but it is not proven. Within a length stratum, score still depends
on read quality (the longest frameshift-free run), and the leftover is enriched for poorer reads.
The conclusion holds either way:
- a low-quality read from a MAG's own population cannot be credited at controlled error either;
- a read with no nucleotide alignment to any MAG is not just a degraded copy of one. (A two-component mixture fit
gave 0 own-like weight in every stratum that had data, so it adds nothing to the medians and is not
reported further.)

**What a naive run would have done.** Taking Kaiju's leftover leaf calls at face value, as
`kaiju2table` would:
- adds 9,240 reads (9.2% of all reads) to MAGs, raising the MAG read share from 78.8% to 88.1%;
- shifts the renormalized MAG shares by L1 = 0.11.

The largest relative gains go to minor MAGs in genera with an abundant relative, and to
low-completeness MAGs:
- *Competibacter* coasm_bin.55: 231 nucleotide reads plus 510 recruited, 2.2×;
- *Competibacter_A* coasm_bin.251 and CAN_4_bin.72;
- *Azoarcus_F* coasm_bin.131: 52% complete, and the Thauera recipient above.

This is the leave-out mechanism running in the full data. `pilot/per_mag_recruitment.tsv` lists every
MAG.

### 5.4 What the leftover actually is

| leftover read class | reads | % of all reads |
|---|---|---|
| read < 200 bp, aligns to a MAG at ≥ 80% identity (leftover only by the length rule) | 2,323 | 2.3 |
| read ≥ 200 bp, ≥ 80% alignment shorter than 200 bp | 1,022 | 1.0 |
| aligns to a MAG below 80% identity | 2,965 | 3.0 |
| **aligns to no MAG** | **14,889** | **14.9** |

The first three rows (6.3%) are already counted as recovered under the abundance sheet's
any-alignment convention. That is the 85.15 − 78.86 = 6.3-point gap the earlier report measured
between the two conventions. So the real target is the 14,889 reads that align to no MAG: **14.9%,
against the sheet's 14.85% "Unassigned" for CAN_2**.

Kaiju against MAG proteins on those 14,889 reads (`pilot/clade_profile_noaln.json`):
- **66.3% unclassified.** No MAG protein matches them at Kaiju's thresholds. They could be
  non-coding DNA, eukaryotes, phage or plasmids, bacteria unrelated to the catalogue, or low-quality
  reads. A MAG-only database cannot say which.
- **33.7% classified: 5.0% of all reads** as clade mass.
  - 4,490 are leaf calls, demoted to the nearest catalogue genus. Their scores have median 131
    (IQR 107-174).
  - 532 are internal-node calls.

The family roll-up (`pilot/clade_profile_noaln_genus.tsv` has the genus level):

| family | clade reads | % of all reads | ÷ the family's nucleotide-recovered MAG reads |
|---|---|---|---|
| Competibacteraceae | 1,085 | 1.08 | 0.04 |
| Rhodocyclaceae | 1,054 | 1.05 | 0.05 |
| Chitinophagaceae | 209 | 0.21 | 0.12 |
| Burkholderiaceae_C | 205 | 0.20 | 0.09 |
| Xanthomonadaceae | 204 | 0.20 | 0.03 |
| Rhizobiaceae | 154 | 0.15 | 0.42 |
| Weeksellaceae (*Kaistella*) | 137 | 0.14 | **2.98** |
| Flavobacteriaceae | 134 | 0.13 | 0.32 |

A high ratio flags a lineage whose unbinned relatives are abundant compared with what was binned.
Candidates for targeted binning, or for a lineage-level prFBA member (§6):
- *Kaistella* (Weeksellaceae), 3.0×;
- the genera *Azoarcus_F*, *Hoeflea* and *Phreatobacter*, each about 0.5×;
- *Defluviicoccus*, 0.46×;
- *Competibacter_A*, 0.33×.

## 6. Recommendation and open items

**Answer.** Kaiju's logic does adapt to prFBA, but its value is not in crediting the leftover to
MAGs. From a database of MAG proteins, a protein-level match on a read that nucleotide mapping
missed is evidence of a **relative** of a MAG, not of the MAG. The leave-one-MAG-out test shows that
such reads go to the nearest MAG 74% of the time, and that no score gate separates them. Crediting
them to MAGs would inflate minor MAGs that have abundant relatives (coasm_bin.55, 2.2×) and would
shift the renormalized shares by L1 ≈ 0.1. What the adaptation **does** deliver is a
**clade-mass profiler for the leftover that was never profiled**. It replaces the missing
Kraken2/SingleM, it uses the MAGs' own lineages, and it gives prFBA something it can model.

**Proposed abundance table per MAG and sample:**

| column | source | status |
|---|---|---|
| `nt_strict` | ≥80% identity over ≥200 bp (today's `recovered`) | exists |
| `nt_relaxed` | adds sub-threshold alignments: the short reads and partial alignments of §5.4, 6.3% in CAN_2 | the sheet already counts these. It needs a calibration like §5 (leave-one-MAG-out at nucleotide level), which this pilot did not run |
| `clade_mass` per node | Kaiju on the no-alignment leftover, leaf calls demoted to genus and family | piloted here; 5.0% of CAN_2 reads |
| `unassigned` | the rest, 9.9% of CAN_2 reads | profile it with a broad database (next steps) |

**Next steps, with costs:**
1. **Nucleotide pangenome extension: the route that can legitimately add unassembled reads to a
   MAG.**
   - Add the genomes of each MAG's same-species references (≥ 95% ANI, AF-pass) from
     `EmilyKin/mag_skani_hits/mag_top20_skani_hits.gtdb_r226.json` to the competitive minimap2
     index. 105 of 291 MAGs have such a reference.
   - Credit a read that maps best to a reference-only region of MAG `j`'s species to MAG `j`.
     prFBA's per-function probability `p` can weight such reads, as evidence that a gene missing
     from the MAG is present in the population.
   - Calibrate it like §5.2: hold out a MAG, keep its references, and check that its reads return to
     the right leaf.
   - Cost: download and index a few hundred GTDB genomes. minimap2 memory scales with reference
     size: the 1.1 GB reference here (3 GB `.mmi`) mapped in 5.2 GB RAM.
   - Kaiju is the wrong tool for this step. At ≥ 95% ANI, nucleotide mapping is more sensitive and
     more precise.
2. **Decoy/context proteins** (GTDB genomes of the genera in that same JSON) in the Kaiju database.
   - Reads from unbinned relatives then tie with, or prefer, a non-MAG reference, and the LCA climbs.
     That makes `clade_mass` sharper. It cannot raise the MAG-creditable count above the roughly
     zero measured here.
   - Cost: a few hundred genomes; pyrodigal about 1 h at 4 processes; the index build scales from
     1.3 GB per 317 M residues.
3. **Profile the 66% that Kaiju left unclassified** with Kaiju's own broad databases. The README
   gives the RAM to run each: `refseq_ref` 66 GB, `progenomes` 102 GB, `nr_euk` 250 GB.
   - This is the profiling the earlier report lacked: it would separate eukaryotes, phage and
     plasmids from bacteria outside the catalogue.
   - Placement: `refseq_ref` fits FM only with the 40 GB floor respected, and not beside other
     large jobs. `nr_euk` belongs on poplar.
4. **Clade mass → prFBA members.** prFBA already models a query that resolves only to family tier.
   A clade node with large mass could become a lineage-level member:
   - its reference set: the prFBA references of the MAGs under the node, or BV-BRC genomes of the
     clade;
   - its `p(function)`: PGFam prevalence in the clade, which the E3 family/order catalogue
     (`bvbrc_cache/e3_clade_catalogue.json`) already holds. Its taxonomy is NCBI, so it needs a
     GTDB→NCBI name join.
   
   The candidates are the high-ratio lineages of §5.4. This matters to the community models only if
   their abundance basis moves from 16S to metagenome reads (`community_modeling/config_r13.json`).
5. **Illumina arm.** Kaiju was built for Illumina reads. The CoverM `unmapped` row of
   `mag_metagenome_abundance.csv` is the target. Not run here. The bwa-mem2 BAMs were deleted after
   CoverM, so this needs a re-map.
6. **Open.** Why 8.7% of nucleotide-recovered reads get a protein leaf call to a *different* MAG
   (§5.1).

## 7. Larger references through KBDL and BERDL (inventory, 2026-12-01)

The pilot used only the 291 MAGs. Much larger references already exist on Chris's infrastructure.
All counts below were read live on 2026-12-01 (CST) with your KBase token: the KBDL object list via
an SSH tunnel to poplar:8791, and BERDL via `hub.berdl.kbase.us/apis/mcp/delta`.

**KBDL (poplar; reachable from the KBase 2.0 JupyterHub pods).** 86,857 objects are visible to you,
including 59,119 `GenomeArchive` objects (1.49 TB):

| corpus | archives |
|---|---|
| AllTheBacteria `atb.assembly.*` | 28,051 |
| SPIRE (`spire_*`, `spire_novel_*`) | 12,981 |
| MGnify | 5,055 |
| GTDB r220/r232 (reps, fills, new genomes) | 9,287 |
| BV-BRC | 2,926 |
| your wetland MAGs | 527 |

Other objects:
- 12 `SKANIDB`s. They include `gtdb_r232_consolidated` (199,923 representatives, 85 GB),
  `gtdb_r220_consolidated`, `novel_all_representatives` (27 GB) and `novel_all_consolidated`
  (54 GB).
- 1,481 `GeneCallSet` parquets (SPIRE and AllTheBacteria archives).
- Bakta full, CheckM2 (UniRef100-KO) and KOfam databases, and an MMseqs2 `FitnessRefDB`.

`KBDLReadAbundance` takes `genomes` as archive subsets (per-archive `genome_ids`), so reference
genomes can be used in place without copying.

**BERDL lakehouse (the KBase 2.0 environment).** 57 databases.

Protein sequences inline:
- `refdata.uniprot_2026_02__raw.protein`: 203,130,941 rows. UniRef clusters are in `cluster`.
- `globalusers.kepangenome_parquet_1.protein`: 253,173,194 rows.

File pointers:
- `refdata.all_the_bacteria.assembly_file_index`: 2,763,297 assemblies, as public OSF URLs.
- `refdata.jgi_gem.genome_files`: 52,515 GEM MAGs; `.faa`/`.fna` tarballs in the lake's internal
  MinIO (`s3a://cdm-lake/...`).
- `refdata.spire.representative_genome_index`: 107,008 species representatives with GTDB
  lineages.

Metadata: `refdata.smag`, `refdata.bvbrc` (features carry `aa_seq_hash` only, no sequence), and
`refdata.taxonomy.gtdb_ncbi_tax_map` (GTDB↔NCBI names).

**Relevance to these sludge lineages** (representative genomes per genus):

| genus | SPIRE | AllTheBacteria |
|---|---|---|
| *Azonexus* | 76 | 8 |
| *Pseudoxanthomonas_A* | 41 | 36 |
| *Kaistella* | 41 | 14 |
| *Zoogloea* | 19 | 1 |
| *Dokdonella* | 13 | 1 |
| *Thauera* | 10 | 1 |
| *Accumulibacter* | 9 | 0 |
| *Competibacter_A* | 8 | 0 |
| *Competibacter* | 6 | 0 |
| *Azoarcus_F* | 1 | 0 |

AllTheBacteria is isolate- and pathogen-dominated (*Salmonella* 706k, *E. coli* 415k), so the
uncultured sludge lineages come from the MAG catalogues (SPIRE, MGnify, GEM), not from
AllTheBacteria.

**What each next step (§6) can use:**
1. **Nucleotide pangenome extension.**
   - Find same-species references: `KBDLSKANI` (multi) of the 291 MAGs against
     `gtdb_r232_consolidated` + `novel_all_representatives`. This covers SPIRE, MGnify and
     AllTheBacteria novel representatives, not just GTDB, so it should beat the 105/291 found with
     GTDB r226 alone; that is untested.
   - Then run `KBDLReadAbundance` (CoverM) on the MAGs plus those archive subsets.
   - Blockers:
     - the job is unmerged (`feat/read-abundance`, needs Chris);
     - its CoverM index hard-codes `minimap2 -x sr` (`read_abundance.py:460`), so nanopore needs a
       `map-ont` preset parameter;
     - reads on a MAG's references need summing to the MAG, with read counts rather than CoverM's
       length-normalized share.
2. **Decoy/context proteins for the clade profiler.** Use the SPIRE representatives of the
   catalogue's genera and families. Their proteins may already exist as `GeneCallSet` parquets.
   Their GTDB lineages slot into the synthetic taxonomy directly.
3. **Broad profiling of the 66% unclassified.** UniProt 2026_02 (203 M) or the KE pangenome
   (253 M) are nr-scale.
   - A Kaiju index of that size needs about 200 GB+ RAM (README figures for `refseq_nr`), so it
     belongs on poplar as a KBDL job, not on FM.
   - The BERDL REST API is read-only and paged, so the sequences must be extracted with Spark inside
     the BERDL JupyterHub and handed to KBDL as an object.
   - Taxon IDs for UniProt entries were not located in the tables checked (`entity`, `cluster`).
   - No KBDL job does read-level protein search yet. A new job type (Kaiju, or MMseqs2
     `easy-taxonomy` via the already-configured MMseqs2 binary) is required.
4. **Clade members.** `refdata.taxonomy.gtdb_ncbi_tax_map` gives the GTDB→NCBI join that the E3
   family/order catalogue needs.

**Gotcha found.** `kbutillib.KBBERDLUtils.query` returns empty `data` for every query. The API now
answers `{"result": [...], "pagination": {...}}`, and the client reads only `data`/`rows`
(`kb_berdl_utils.py`, the `response.json()` parse). The client also looks up its token under the
`berdl` namespace, while `~/.kbase/token` loads as `kbase`. Calling the endpoint directly works.

## 8. Step 1 through KBDL: crediting unassembled reads by species pangenome (2026-12-01)

This is §6 step 1, run through Chris's KBDL with new functionality.
- **Branch:** `feat/read-survey` in `/scratch1/afreiburger/kbdl_readmap/KBDLJobRunningPrototype`.
- **Patches:** `/scratch1/afreiburger/kbdl_readmap/patches/read-survey/`.
- **Record:** `agent-io/work-records/read-survey.md`.
- **Artefacts:** `step1/`.

All numbers are on the same 100,087-read CAN_2 nanopore subsample as §5.

**References.**
- The live `KBDLSKANI` search of the 291 MAGs against GTDB r232 (199,923
  representatives) and `novel_all_representatives` found 136 MAGs whose best
  hit is ANI ≥ 0.95, ANI only.
- With alignment fractions (a new `KBDLSKANI` field), GTDB's species rule
  (ANI ≥ 95%, AF ≥ 50%), species expansion through the r232/r220 load
  manifests, and `skani dist` re-verification:
  - **78 MAGs have at least one same-species reference genome** that KBDL
    holds (160 references; 40 of them read out of `gtdb.r220_fill` archives);
  - requiring each reference to be same-species to ONE MAG leaves
    **75 MAGs / 152 references**.
- The 8 shared references mostly belong to three *Competibacter* MAGs that sit
  on dRep's 95% boundary.

**Read credit** (`KBDLReadAbundance`, CoverM `map-ont`, ≥ 200 bp aligned, `genome_groups` = reference → MAG):

| identity | MAG-only assigned | + exclusive references | the 75 MAGs | other MAGs | L1 shift |
|---|---|---|---|---|---|
| 95% (species level) | 61.0% | **63.7% (+2.6 points)** | ×1.16 | −898 reads (676 = the *Competibacter* trio) | 0.095 |
| 80% | 75.5% | 81.0% (+5.4) | ×1.23 | −3,234 | 0.23 |

- At 80% read identity, references move reads ACROSS species: *Competibacter*
  CAN_2_bin.85 rose ×1.71 while its congener fell to ×0.73. This is §5's trap
  at the nucleotide level, milder. **Species-level identity is required.**
- The 95% figure on Q17-22 nanopore is a lower bound, because own-population
  reads with errors drop below 95%. The Illumina CoverM table, where 95% is
  the norm, is the production target.
- Leave-out control (the 75 MAGs removed, their references kept): the
  references alone recover 0.88× of their MAGs' reads.

Five samples (100k-read seeded subsamples each, 95% identity, exclusive references; `step1/step1_five_samples_95.json`):

| sample | MAG-only assigned | + references | gain (points) | the 75 MAGs | other MAGs | L1 shift |
|---|---|---|---|---|---|---|
| CAN_1 | 65.7% | 68.2% | +2.55 | ×1.12 | −2.2% | 0.087 |
| CAN_2 | 61.1% | 63.7% | +2.62 | ×1.16 | −2.3% | 0.095 |
| CAN_3 | 62.4% | 64.9% | +2.52 | ×1.15 | −2.4% | 0.093 |
| CAN_4 | 74.0% | 77.2% | +3.18 | ×1.08 | −1.0% | 0.075 |
| CAN_5 | 75.4% | 78.2% | +2.77 | ×1.07 | −0.6% | 0.053 |

**Answer to "can unassembled reads contribute to MAG abundance?":** yes, at the
nucleotide level and at species-level identity. For 75 of 291 MAGs, each MAG's
same-species reference genomes add 2.6% of all reads to the MAGs that own them.
At protein level from a MAG-only database, no (§5).

**MAGs with no same-species reference (155 by ANI alone).** Same-genus
genomes exist for many of them in BERDL's other catalogues:
- SPIRE (all 1.16 M MAGs): 85;
- JGI GEM: 43;
- sMAG: 40;
- AllTheBacteria: 28;
- 65 have none.

Only GEM adds sequences step 1 could not already reach:
- SPIRE's novel MAGs feed `novel_all_representatives`, and its other MAGs fall
  in GTDB species.
- AllTheBacteria is reached through GTDB and the `atb_novel` databases.
- sMAG is forest soil and metadata only.
- GEM's files sit in BERDL's internal MinIO, reachable only from inside the
  BERDL JupyterHub (`step1/misses_catalog_pools.json`).

**Protein survey through KBDL.**
- `KBDLBuildProteinSurveyDB` / `KBDLReadProteinSurvey` work end to end with
  real Kaiju.
- On a 3.5 M-record UniRef90 subset the survey's MAG subtraction reproduced
  §5's split (78,890 vs 78,888 subtracted).
- Classification of the leftover was 16% with spurious eukaryotic hits, as
  expected from a 3% slice of the database.
- The full UniRef90 export (BERDL `uniprot_2026_03__xml.uniref90`, 121.5 M
  representatives, 45.5 G residues) finishes around 5 PM CST on 2026-12-02;
  the full index build and the surveys follow.

## Files

| path | what |
|---|---|
| `scripts/call_mag_proteins.py` | pyrodigal over `dereplicated_genomes/` → `work/db/mags291.faa` |
| `scripts/build_kaiju_mag_db.py` | Kaiju DB with a MAG-leaf GTDB taxonomy; `--exclude` for leave-out DBs |
| `scripts/subsample_reads.sh` | seeded Bernoulli read subsample |
| `scripts/split_reads_by_mapping.py` | minimap2 PAF → recovered/leftover split, truth MAG, best sub-threshold alignment |
| `scripts/run_pilot.sh` | stages `map`, `db`, `kaiju`, `loo` (run each under `systemd-run --user`) |
| `scripts/analyze_pilot.py` | calibration, LOO, τ curve, abundance effect → `pilot/pilot_results.json`, `pilot/per_mag_recruitment.tsv` |
| `scripts/length_aware_gate.py` | per-length-stratum gate → `pilot/length_aware_gate.json` |
| `scripts/clade_profile.py` | clade mass of the no-alignment leftover → `pilot/clade_profile_noaln.json`, `pilot/clade_profile_noaln_genus.tsv` |
| `pilot/leftover_subthreshold_nt.json` | the leftover read classes of §5.4 |
| `work/` | reads, DBs, Kaiju outputs, the Kaiju 1.10.4 and zlib 1.3.1 builds (large; not for git) |

Reproduce:
```bash
P=~/Documents/prFBA/kaiju_read_recruitment
# subsample, genes, DB, split, Kaiju, leave-outs (each as a systemd-run --user unit, as in §5)
$P/scripts/subsample_reads.sh ~/Documents/EmilyKin/meta/longreads/CAN_2_nanopore.fastq.gz 7055580 100000 42 $P/work/reads/CAN_2.sub100k.fastq
~/Documents/py_venv/bin/python $P/scripts/call_mag_proteins.py --mag-dir ~/Documents/EmilyKin/dereplicated_genomes --out $P/work/db/mags291.faa --procs 4
$P/scripts/run_pilot.sh db; $P/scripts/run_pilot.sh map; $P/scripts/run_pilot.sh kaiju
TAG=A EXCLUDE=$(cat $P/work/loo_A.txt) $P/scripts/run_pilot.sh loo
TAG=B EXCLUDE=$(cat $P/work/loo_B.txt) $P/scripts/run_pilot.sh loo
cd $P/work && ~/Documents/py_venv/bin/python ../scripts/analyze_pilot.py --split out/reads_split.tsv \
  --kaiju out/kaiju_full.out --taxa db/full/taxa.tsv --mag-meta ~/Documents/EmilyKin/mag_percell_abundance.csv \
  --loo "A:out/kaiju_loo_A.out:$(cat loo_A.txt)" --loo "B:out/kaiju_loo_B.out:$(cat loo_B.txt)" --out ../pilot
~/Documents/py_venv/bin/python ../scripts/length_aware_gate.py . ../pilot/length_aware_gate.json 0.05 0.10
~/Documents/py_venv/bin/python ../scripts/clade_profile.py . ../pilot
```
