<!-- Written 2026-12-02 ~11:50 PM CST by a research workflow (local evidence on FM/poplar, external sources on sylph; design, adversarial review, synthesis). Storage figures below predate the lean-storage decision (README). -->

# Tier 3: sylph on poplar, or a GPU screen

## 1. What tier 3 is for

Tiers 1–2 credit only project MAGs. On the five finished salterns samples they make species calls for 1.5–5.7% of pairs. 49–83% of all pairs go on to tier 3, which is 93–97% of the unassembled pairs, counting genus-only calls.

Tier 3 maps those pairs to external genomes. It can credit:
- external GTDB species
- project MAGs, through same-species GTDB references grouped with them (reported separately)
- genus or family mass

It cannot credit species that lack a ≥95% ANI representative, resolve strains, explain viruses, plasmids or eukaryotes, or correct a false tier-2 species call.

## 2. Option A: sylph selects, the GPU maps

1. **Sketch all reads as pairs:** `sylph sketch -1 R1 -2 R2` ([sylph](https://github.com/bluenote-1577/sylph)).
   - Paired input turns on duplicate removal. The wetland pilot sketched single-end.
   - Sketch all reads, not just the leftovers, because sylph assumes even coverage.
2. **Profile** with `-u` against `gtdb-r232-c200-dbv2.syl2db` (20 GB, `storage.googleapis.com/sylph-stuff/`). Poplar can download it (HTTP 200 at 11:20 PM CST).
3. **Select** genomes at adjusted ANI ≥95. 99.4% of their FASTAs are already on poplar.
4. **Group with project MAGs** by GTDB name plus skani (ANI ≥0.95, AF ≥0.5, exactly one group). Drop the projects' own deposited MAGs.
5. **Map** with `--calls parquet`.
6. **Score guard:** accept a tier-3 species or clade call only if its `best_AS` beats the best tier-1–2 score. A tie goes to the LCA.

**3a** is the GTDB representatives of species already named in project MAGs: salterns 229 (2 parts), wetlands 1,908 (17 parts). It can be built now, without sylph. **3b** is sylph-detected species that match no MAG.

**The read cutoff decides 3b.** sylph's 95% is genome ANI, not per-read identity (`mag_read_lca.py`, `_decide_batch`).
- At 0.95, a 149 bp mate may carry 7 mismatches. At 0.995 it must be perfect.
- I modelled 0.5% sequencing error and uniform divergence. Either mate is perfect for ~72% of a genome's own pairs, and against a representative at 99%, 98% or 97% ANI for ~20%, 4.5% or 1%.
- So at 0.995, 3b credits only representatives at ≥99% ANI.
- But for reads of species absent from the index, 0.95 gave 19.4% false species calls. Getting under 5% took 0.995 (`kaiju_read_recruitment/UNASSEMBLED_READS.md`).

| Cost | Estimate |
|---|---|
| CPU | 63–275 core-h, at most 9 h of one 32-thread slot |
| Disk | 20 GB database, ~215 GB of sketches |
| GPU, wetlands | ~25 min per run, 200–330 GPU-h, scaled from FM's 17–54k pairs/s. H100 speed unmeasured. |
| GPU memory | Tier 2 plus 3a ≈ 90 GB, too much for one 94 GB H100. Use one card per tier. |

**Storage.** Wetland outputs need ~6 TB before tier 3 and 9–10 TB with it (from salterns' 176–247 B per unassembled pair).
- Poplar's `/scratch1` has 11 T free. FM has ~5.4 TB free in total, at most 2.2 TB on any one disk.
- So the 224 re-downloaded runs (~0.8 TB, processed one at a time) belong on poplar.
- Measure the lean store on the first runs.

**Per run or union.** `unassembled_campaign/lean.py` keeps no unresolved FASTQ, so tier 3 re-reads its input from ENA.
- **Inline per run:** needs no re-download.
- **Deferred union:** one ~23 h re-download. It catches species that fall below sylph's floor in a single run: ~300–400 pairs of a 4 Mbp genome near 100% ANI, ~750–870 at 95%.

**Yield is unmeasured.** A rough bracket is 1–12% of all pairs. At least ~85% of the tier-3 input stays without a species call.
- EmilyKin's grouped references added 2.4–3.2 points.
- GTDB alone explained 17.4–25.5% of reads in other environments, before assembly (Shaw & Yu, *Nat Biotechnol* 2024).
- Wetland tier-3 input may be smaller: its catalogue covered 70–82% of sequence abundance.

**Risk.** Contamination, rRNA operons and mobile elements can pull in reads from absent species. Check each genome's leaf pairs and contig spread against sylph's coverage.

## 3. Option B: GPU screen in gpusw

- **What it takes:** re-implementing sylph's sketching, containment and coverage-adjusted ANI on the GPU, fused into the first pass, then validating it against sylph on ≥10 samples.
- **Effort:** roughly 3–5 days plus upkeep. I found no published GPU profiler.
- **Memory:** the c=200 table is ~39 GB, which fits an H100 but not FM's card.
- **Return:** it saves 63–275 core-h and adds no capability.

**Defer.**

## 4. Why not map to all of GTDB

- **Index:** 654.7 Gbp makes 1,637 parts, 2.23 TB (4.45 TB with caches).
- **Fit:** two H100s hold ~138 parts, 12× too few, so parts must stream.
- **Speed:** 587–1,344 pairs/s, an optimistic range. That is 4.4–10.2 h per salterns sample and 301–690 GPU-days for ~35 G pairs.
- **Gain:** only genomes below sylph's floor, and no ANI gate.

**Rejected.**

## 5. Recommendation and decisions

**Now:** add a paired `sylph sketch` to `wetland/reasm1k/reasm1k_driver.sh`, before `rm -rf "$w"`, including `HANDOFF_SKIP` runs, on every driver host. Poplar's driver has run since 10:40 PM CST.

**Pilot:** one wetland run on poplar, plus R2A_A_D1. Gate on GPU-mapped 3b leaf pairs as a share of the tier-3 input, at both 0.95 and 0.995:
- under 1%: 3a only
- over 3%: add 3b
- between: your call

**Decisions:**
1. A, with B deferred and C rejected?
2. Build 3a now?
3. GTDB r232 first, with novel representatives later (skani-deduplicated against all of `gtdb_r232_consolidated`)?
4. Genomes at 90–95% ANI: exclude them, or cap them at genus?
5. Headline cutoff 0.95 or 0.995? Both are reported either way.
6. Adopt the score guard?
7. Wetlands: inline, or deferred union?
8. Does "only use poplar for the wetlands jobs" reserve poplar for wetlands?
   - If yes: salterns and GROW sylph runs on FM, which needs a binary, and 24 salterns samples have no host.
   - If no: they and R2A_A_D1 can use poplar.

---

<details><summary>Design notes (draft before the adversarial review; the summary above applies its corrections)</summary>

# Tier 3 for the unassembled-read cascade: sylph selection plus GPU mapping, a GPU screen, or mapping to all of GTDB

## Short answer

- **Use sylph to pick the genomes, then map on the GPU (option A).**
  - sylph's CPU cost for the whole campaign is roughly 60–95 core-hours. That is about 3 hours of one 32-thread slot, so it costs nothing that matters against the user's "save CPU" rule.
  - The GPUs still do the heavy part: mapping about 35 G pairs.
- **Don't build a GPU screen now (option B).**
  - It would save about 60–95 core-hours.
  - In exchange it means re-implementing and validating sylph's statistics: coverage-adjusted ANI, k-mer reassignment and deduplication. No published GPU implementation of that kind of profiler exists.
- **Mapping against all of GTDB r232 (option C) is not feasible for the campaign.**
  - The index would be 1,637 parts and about 2.2 TB, against 188 GB of H100 memory.
  - It would map about 590–1,340 pairs/s per GPU, which is about 300–690 GPU-days for the campaign.
- **Split tier 3 in two:**
  - **3a, references anchored to project MAGs:** the GTDB representatives of species already named in the project's MAGs, credited to those MAGs' species groups. That is 229 representatives (0.66 Gbp) for salterns and 1,908 (6.56 Gbp) for wetlands. These can be built today without sylph. This is the EmilyKin precedent, which added 2.4–3.2 points of reads.
  - **3b, external species chosen by sylph:** GTDB species present in the sample that match no project MAG.
- **Wetlands must run tier 3 inline, one run at a time, on poplar, because of storage.** Holding the tier-3 input until the end would take about 5.9 TB of gzipped FASTQ against 11 T free on poplar's shared `/scratch1`.
- **Yield is unmeasured.** A derived bracket is about 1–12% of all pairs, compared with 3.1% from tiers 1 and 2 on R2A_A_D1. The first step should be a roughly 10-minute sylph pilot that measures it, with a go/no-go gate.

## Premise corrections and new measurements (2026-12-02, late evening CST)

| Item | Brief said | Measured / corrected |
|---|---|---|
| **Tier-3 input** | 87.7% of unassembled pairs | **96.2%** (21,500,603 of 22,338,855 for R2A_A_D1). 87.7% is the share with no call at any rank. Pairs with only a genus- or family-level call in tiers 1–2 also go on to tier 3. That is 78.7% of all 27,305,278 pairs. |
| **GTDB r232 representatives, total size** | Unknown | **654.71 Gbp** over 199,923 genomes, from `bac120/ar53_metadata_r232.tsv.gz` on poplar: bacteria 189,801 genomes / 637.28 Gbp (mean 3.36 Mbp), archaea 10,122 / 17.43 Gbp (mean 1.72 Mbp). 160,761 (80.4%) are tagged as derived from metagenomes or environmental samples. |
| **GPU index on disk** | 3.3 GB per Gbp | 3.4 GB per Gbp for the `.npz` parts (part_0 = 1.36 GB per 400 Mbp). Each part also has an extracted `part_N.npy.d` cache of the same size (1.3 G), so the whole directory is **6.3 GB per Gbp** (wetland: 122 G for 19.24 Gbp). |
| **Index build time** | — | Wetland, 49 parts: `db.codes` at 10:02:38 PM CST, `index.json` at 10:18:50 PM, caches finished at 10:22:31 PM. That is **about 20–24 s per part**. |
| **Mapping speed in practice** | ~200k pairs/s (kernel) | R2A_A_D1 tier 2, 21.78 M pairs against 11 parts: about 9 minutes within a 560 s resumed run. That is **about 40k pairs/s wall time** on FM's shared GPU, including parsing and parquet writing. |
| **Read length** | Assumed 2×150 | 2×149 (mean of 100 reads from the unresolved FASTQ). |
| **Size of the tier-3 input** | — | **217 bytes per pair**, gzipped (4.66 GB for 21.5 M pairs). Tier-2 mapping parquet is 134 bytes per input pair (2.92 GB). |

**Carried as found, not resolved:**
- The novel representative count is 78,132 in one source and 78,133 in another.
- The wetland catalogue is described in the README as 6,198 representatives, while the build file lists 13,164 genomes.
- chenry's r232 load is recorded as both 324,181 and 324,381 genomes.

**Writes on poplar:** one command wrote a temporary species list (`/dev/shm/afr_sp.<pid>`) and deleted it within the same command.

## How many pairs reach tier 3

| Project | Pairs | Unassembled | Tier-3 input (× 0.96) | Gzipped FASTQ at 217 B/pair |
|---|---|---|---|---|
| salterns | 1.04 G | about 75% *(assumed; three samples gave 81.8, 87.2 and 60.1%)* | about 0.75 G | about 0.16 TB |
| wetlands | 43 G | 66% *(1 − median mapping of 0.34, used as the mean)* | about 27.2 G | **about 5.9 TB** |
| GROW | 12.3 G | 50–80% *(assumed)* | 5.9–9.4 G | 1.3–2.0 TB |
| **Total** | | | **about 34–37 G pairs** | |

Read bases for sylph sketching, at 298 bp per pair:
- salterns: 310 Gbp
- GROW: 3.67 Tbp (the read length is assumed)
- wetlands: 12.8 Tbp

## Option A: sylph selects the genomes, the GPU maps the reads (recommended)

### Pipeline for each sample or run

1. **Sketch all of the sample's reads, not only the leftovers.** Run `sylph sketch -1 R1 -2 R2` at the defaults, c = 200 and k = 31.
   - Pass the mates as a pair. The earlier wetland pilot interleaved them and sketched them as single-end, which the sylph docs warn against.
   - Paired input also enables sylph's PCR-duplicate removal and counts a k-mer seen in both mates only once.
   - **Why all reads:** sylph assumes each genome is sampled evenly. Leftover reads of a species partly captured by a MAG are patchy, which biases its coverage and ANI estimates. Using all reads also gives more detection power, and the sketch can be made during the first pass while the reads are still on disk.
2. **Profile against the database.** Run `sylph profile gtdb-r232-c200-dbv2.syl2db *.sylsp -u --read-seq-id 99.5 -t N`.
   - Batch many samples per call so the 20 GB database loads once.
   - `--read-seq-id 99.5` follows the paper's advice for soil and ocean samples.
3. **Select genomes.** Keep every row `sylph profile` reports: adjusted ANI ≥ 95 at the version 1.0.0 defaults (`-M 10`, `--min-contain 7`), including rows where the coverage correction could not run.
   - Add no coverage cut-off; the mapping step decides at read level.
   - Genomes at 90–95% ANI (from `sylph query -m 90`): see decision 4.
4. **Fetch the FASTAs.** Both trees on poplar are read-only for us.
   - chenry's new-in-r232 tree has 93,062 representatives.
   - fliu's r220 tree (`genome_paths.tsv`) has 105,700.
   - That covers 198,762 of 199,923 (99.4%). 1,161 are missing and would be fetched from NCBI or skipped.
5. **Group, so the same species never appears as two leaves.** If it did, reads would tie between the two genomes and the call would drop to genus.
   - **GTDB representatives against project MAGs:** join on the GTDB species name in `lineages.tsv`. GTDB-Tk's species call is already ANI ≥ 95% against that representative. A matching genome goes under the MAG's species group and is credited as a reference grouped to a MAG.
   - **Novel representatives against GTDB (phase 2):** drop the 22,718 novel representatives that are the same species as an r232 genome, using chenry's `novel_named_summary.txt`.
   - **Novel representatives against project MAGs:** use skani with ANI ≥ 0.95, AF ≥ 0.5, and the exactly-one-MAG rule from `db_ext`.
6. **Build and map.**
   - Build with the existing DB builder (`--genomes`, `--taxonomy` from the GTDB r232 taxonomy, `--genome-groups`).
   - Map the pairs tier 2 passed on, with `--calls parquet`, so every candidate alignment is kept.
7. **Add a score guard across tiers (a new rule).** The cascade merge takes the first tier with a species-level call. So a pair whose tier-2 hits tie at 0.97 identity, giving only a genus call, could get a species call in tier 3 at 0.951. Accept a tier-3 species call only if its alignment score is at least the pair's best tier-2 score, which is already saved in the parquet (`bas`).

### Two parts with different scopes

| | 3a: references anchored to MAGs | 3b: external species chosen by sylph |
|---|---|---|
| What it holds | The GTDB representative of each species named in the project's MAGs | Species sylph detects at ≥ 95% that match no project MAG |
| Size (measured for 3a) | salterns: 229 representatives, 0.655 Gbp, **2 parts**. wetlands: 1,908, 6.56 Gbp, **17 parts** | *Assumed* 50–300 species per sample: 0.16–1.0 Gbp, 1–3 parts |
| Needs sylph | No. It can be built now, about 1–7 min. | Yes |
| Credited to | The project MAG's species group | A GTDB species, not a MAG |
| Scope | One per project, kept resident in GPU memory | Per run (wetlands) or one union for the project (salterns) |

Caveat for 3a: some GTDB representatives may be this project's own MAGs, deposited to NCBI. Those add nothing.

### Costs

**CPU (sylph):**
- Sketching costs 0.224 core-min per Gbp: 1.4 min × 1.76 cores ÷ 11 Gbp, from the pilot on a loaded poplar.
  - salterns: 310 × 0.224 = 69 core-min
  - GROW: 3,670 × 0.224 = 822 core-min, or 13.7 core-h
  - wetlands: 12,800 × 0.224 = 2,870 core-min, or 47.8 core-h
  - Total: about 63 core-h.
- Profiling: *assumed* at most about 2 core-min per sample, since the database load is shared across a batch. Against 12,859 MAGs the pilot took 33 s, 26 s of it loading. Over 953 samples that is at most about 32 core-h.
- **Total CPU: about 63–95 core-h.**
  - In the wetland runs on poplar this is about 2 threads for about 1.5 min per run, counted within our 160-thread cap.

**Memory:**
- Sketching: 1.4 GB.
- Profiling: about 5 GB against GTDB r232 according to the sylph README. The README does not say which file that figure is for; it is probably the two-stage `.syl2db`. Profiling against the 24 GB single-stage c = 200 file would need more than 26 GB.

**Storage:**
- Database: 20.0 GB.
- Read sketches: about 12.7 MB per Gbp, from the pilot's 134–147 MB per 10.7–11.4 Gbp sample. That is about 163 GB for wetlands, 47 GB for GROW and 4 GB for salterns.

**GPU, wetlands (per run, inline):**
- Index build: 3b is 1–3 parts × 20–24 s, at most about 75 s. 3a is built once.
- Mapping, *assumed* at FM's measured wall rate:
  - 3a (17 parts) and 3b (1–3 parts) together are about 40% of tier 2's 49 parts. If mapping time scales with the number of parts, tier 3 adds about 0.4× tier 2's GPU time.
  - Per run: 35 M pairs ÷ 40k pairs/s ≈ 15 min.
  - All 781 runs: about 195 GPU-hours. That is about 4 days on poplar's two H100s if each is only as fast as FM's 5070 Ti. H100 speed is unmeasured.

**GPU, salterns (one union for the project):**
- *Assumed* 300–1,500 genomes: 1–4.9 Gbp, 3–13 parts, about the size of tier 2.
- About 9 min per sample on FM, about 6 hours for all 39.

### One pass per run, or a union across the project

- **Wetlands: one pass per run.**
  - A union across the project needs every run sketched before any tier 3 runs. That means keeping about 5.9 TB of tier-3 FASTQ, or downloading everything again.
  - The tier-2 parquet alone already comes to about 27.9 G × 134 B ≈ 3.7 TB, against 11 T free on `/scratch1`.
- **Salterns: a union is possible**, because the reads persist on FM.
  - It also catches species that fall below sylph's detection floor in one sample but are detected in another.
- **sylph's detection floor**, derived from the paper's formulas:
  - The coverage correction needs at least 3 k-mers seen once and 3 seen twice. For a 4 Mbp genome that means an effective coverage λ of about 0.02.
  - That is a true depth of about 0.025–0.03×, or about 300–400 pairs of that genome among the sample's reads.

### Expected yield (no point estimate; derived bracket)

Using R2A_A_D1:
- Tiers 1 and 2 gave species calls for 559,864 + 278,388 = 838,252 pairs, **3.07%** of all pairs.
- Tier 3 receives 78.7% of all pairs.

| Source | Implies |
|---|---|
| EmilyKin same-species references (+2.4 to +3.2 points of reads) | 3a: about 1–3 points of all pairs *(by analogy; salterns has only 229 anchored species)* |
| sylph paper, GTDB only: 15.5% (biofloc), 17.4–22.8% (ocean), 25.5–36.1% (plant) of **all** reads at species level | This is a ceiling. Even if GTDB-matching reads were spread evenly between assembled and unassembled reads, tier 3 would reach 12–20% of all pairs. Assembly removes the abundant organisms first, so the real figure should be far lower. |
| Salterns Kaiju pilot: 27% and 18% of unassembled pairs reach species with MAGs + nr, but 45% of Kaiju's species calls are false | Roughly 10–15% of unassembled pairs at species level, including what tiers 1–2 already found (3.7%). Different samples and protein-level matching. |
| Wetland census: 49.5% of MAGs are not known GTDB species; 34.8% have no r232 reference of any kind | Much of the leftover will stay unresolved |

- **Bracket for 3a + 3b:** about 1–12% of all pairs, or 0.43–3.2 M pairs per sample like R2A_A_D1. That is 0.3–4× the current 3.07%.
- **More than 70% of pairs stay without a species call in every scenario.**

### Organisms not in GTDB

- sylph does not report them and does not fall back to genus.
- They are not in the tier-3 database, so their reads stay unresolved. The minimizer seeds (k = 19, w = 10) rarely seed below about 90% identity, so a distant relative in the index rarely even catches them.
- The danger runs the other way: a read from a novel species can map at ≥ 0.95 to a related genome that is in the index. In the leave-one-MAG-out test, 19.4% of such reads got a false species call at 0.95 (6.3% without the near-conspecific Competibacter case); keeping it ≤ 5% needed 0.995.

## Option B: a GPU screen in gpusw

**What would have to be built and validated:**
1. A FracMinHash sketcher for the references (k = 31, c = 200).
2. A read sketcher on the GPU, fused into the first pass, with sylph-style pair handling and PCR-duplicate removal.
3. A GPU containment join of each sample's sketch against the reference table.
4. Per-genome statistics: k-mer multiplicity counts, the λ estimate, coverage-adjusted ANI, bootstrap confidence intervals, and winner-take-all reassignment of shared k-mers.
5. Validation against sylph on at least 10 samples across the three projects: the same genome set at ≥ 95%, and a Spearman correlation of at least 0.99.

*Assumed* 3–5 days of work, plus upkeep.

**Memory** (8-byte hash + 4-byte genome id = 12 B per k-mer; the hash count checks out against sylph's files):

| Sketch | GTDB r232 (654.7 Gbp) | + novel-only representatives *(assumed 55,414 × 2.5–3.3 Mbp = 139–183 Gbp)* | Fits |
|---|---|---|---|
| c = 200 | 3.27 G k-mers. 26.2 GB of hashes, matching sylph's 25.87 GB file. 39.3 GB as a table. | 47.6–50.3 GB | One H100. Not FM's 16 GB card. |
| c = 1000 | 0.655 G. 5.24 GB of hashes (sylph's file: 5.22 GB). 7.9 GB as a table. | 9.6–10.1 GB | FM's card, but it would crowd out the mapper's resident index |

**Speed:** the GPU part is seconds per sample. Hashing about 9 Gbp and joining about 45 M sampled k-mers against 3–4 G table entries are both small jobs. Wall time is dominated by gzip decompression and parsing, which is also most of sylph's own cost. B only comes out ahead if fused into the first pass.

**What it buys:** at most about 63–95 core-hours, and no new scientific capability.

**Verdict:** defer. Reconsider only if tier 3 has to be re-screened repeatedly against many databases.

## Option C: map directly against all of GTDB r232

- **Index:** 654.7 ÷ 0.4 = **1,637 parts**.
  - 2.23 TB as `.npz`, or 4.45 TB including the extracted caches, plus about 1.3 TB for `db.fna` and `codes`. That is about 5.8 TB of the 11 T free.
  - Build time: 1,637 × 20–24 s = 9–11 hours.
- **Memory:** two H100s hold about 188 ÷ 1.36 ≈ 138 parts *(assuming GPU footprint ≈ `.npz` size)*. That is 12× too small. Pinning 2.23 TB in poplar's shared 2.3 TB of free RAM is not possible.
- **Speed:**
  - Streaming the parts: 1,637 × (0.06 + 0.2 s) = 426 s per 250k pairs, so **587 pairs/s**.
  - Upper bound, scaling from 200k pairs/s at 11 parts: 200k × 11 ÷ 1,637 = **1,344 pairs/s**.
  - One 21.5 M-pair salterns sample: 4.4–10.2 hours.
  - The campaign, 35 G pairs: 2.6–6.0 × 10⁷ s, or **301–690 GPU-days**. Even an *assumed* 8× from two H100s leaves 38–86 days.
- **What it would add over A:**
  - Only genomes below sylph's detection floor. Each is at most about 400 pairs, under 0.002% of a 21.5 M-pair input. Across a long tail of rare species the total is unknown.
  - Unlike sylph selection, C has no population-level 95% ANI gate, so it invites the 19.4% false species calls described above.
- **Verdict:** rejected for production. As a check on what sylph misses, comparing the salterns union database with each sample's own selection measures the below-floor gain much more cheaply.

## Side-by-side

| | A: sylph + GPU mapping | B: GPU screen + GPU mapping | C: GPU, all of GTDB |
|---|---|---|---|
| New code | Selection, grouping and the score guard (small) | A, plus a sylph re-implementation and its validation | None |
| CPU, whole campaign | about 63–95 core-h | about 0 | about 0 |
| GPU, whole campaign | Order of tier 2 (×0.4 for wetlands) | Same as A | 300–690 GPU-days |
| Extra disk | about 0.25 TB of sketches and database | Database only | about 5.8 TB of index |
| Validated | sylph is published. Our pilots agreed with CoverM: Spearman 0.989 (wetlands), 0.990 (salterns) | Needs its own validation | Same engine as tiers 1–2 |
| Ready | Database download; selection code | Days of work | Never at this scale |

## What tier 3 can and cannot tell you, and how to report it

**It can:**
- Credit pairs to **external GTDB species**.
- Credit pairs to **project MAGs only through grouped same-species references** (3a, and 3b references matched to MAGs). These two kinds of credit must be reported separately.
- Add clade-level mass where an external genome is the best hit below 0.95.

**It cannot:**
- Tell you anything about species with no ≥ 95% ANI representative. Their reads stay unresolved.
- Resolve strains.
- Explain viruses, plasmids or eukaryotes. GTDB has none. sylph's prebuilt IMG/VR 4.1 viral database is an optional extra; that viruses are a notable share in salterns brines is an assumption, not measured.
- Fill those gaps itself. The complement is protein-level classification at genus rank and above (Kaiju or DIAMOND; Kaiju's species calls were 45% false), cross-checked against the salterns marker genus profile.

**Report per sample:**
- pairs, unassembled, and the tier-3 input
- species calls by kind: own MAG; project MAG; reference grouped to a MAG; external GTDB species; external novel species (phase 2)
- clade mass by rank, using the existing genus and family tables
- unresolved pairs

**Also report:**
- External species calls at both 0.95 and 0.995, recomputed from the saved parquet without remapping.
- sylph's own per-sample profile (taxonomic abundance, sequence abundance, and its estimate of the share of reads explained at species level) as an independent check.
  - The sylph paper found mapping reads to sylph-selected genomes agreed with sylph's own estimates (R = 0.95 for abundance and 0.98 for coverage).

## Recommendation and decisions for you

**Time-sensitive: the reads exist only once.** Add a paired `sylph sketch` step to every wetland run on poplar now, before its reads are deleted, including the 224 runs being downloaded again. It costs about 2 threads × 1.5 min and about 140 MB per run.

**Pilot before anything else:**
1. Get `gtdb-r232-c200-dbv2.syl2db` (20.0 GB). Whether poplar can reach the internet is unverified; if not, download on FM and copy it over.
2. On salterns R2A_A_D1, plus one more sample, sketch all reads and the unresolved FASTQ separately.
3. Run `sylph profile -u --read-seq-id 99.5` on both.
4. From the results, count the species-level share that matches salterns MAG species (3a) and the share that doesn't (3b).

**Gate:**
- If 3b explains less than about 1% of the tier-3 input, ship only 3a and put the effort into protein-level classification or novel representatives.
- If it explains more than about 3%, go ahead with 3b.

The pilot runs in about 10 minutes. On FM it needs a sylph binary first: copy poplar's or install one.

**Decisions:**
1. **Option:** A, with B deferred and C rejected.
2. **Tier split:** build 3a now (229 salterns and 1,908 wetland representatives), without waiting on sylph?
3. **Database scope:**
   - Phase 1: GTDB r232 only (prebuilt; FASTAs on poplar for 99.4%).
   - Phase 2: novel representatives, which need the FASTAs extracted from KBDL through its API. Coverage looks modest: they include 506 of the 4,171 new wetland clusters.
   - Or GlobDB r232 (346,233 species; 30 GB two-stage sylph database, which the sylph docs recommend). Whether the selected genomes' FASTAs can be downloaded from GlobDB is unverified.
4. **Selection:** sylph profile defaults (≥ 95). For genomes at 90–95%: exclude them, or include them as genus-only? Including them gives clade mass for nearly novel organisms, but needs a small code change to cap their rank.
5. **Species-call threshold for external genomes:** headline at 0.95 or 0.995. Both are reported either way.
6. **Score guard across tiers:** adopt it?
7. **Database scope per project:** wetlands per run (forced by storage); salterns as one union.
8. **Where it runs:**
   - Wetlands: entirely on poplar, per your rule. sylph threads count within the 160-thread cap; mapping on the H100s.
   - salterns and GROW: on FM. That needs sylph installed there and the selected FASTAs copied from poplar, a few GB.
   - Or should "only use poplar for the wetlands jobs" also allow sylph for salterns on poplar?
9. **Order:** the salterns pilot, then wetlands inline, then GROW once its assemblies arrive.

</details>

<details><summary>Adversarial review</summary>

**Adversarial review of the tier-3 draft (checked 2026-12-02, 11:15–11:35 PM CST)**

Nothing was written on poplar or FM. One process note: one local command included a no-op `python3 -c 1`, which ran the system Python against your rule. It did nothing.

## A. Corrections

**1. A 0.995 headline is not a reporting choice: it removes most 3b leaf calls.**
- **What I checked.** `mag_read_lca.py` `_decide_batch` (lines ~1019–1069) filters and scores each candidate per mate: `col >= cov_min*L` uses that mate's length, and identity is matches/columns of one mate's alignment. A pair's leaf identity is the best tied mate.
- **Why 0.995 means a perfect mate.** For a 149 bp mate, 148/149 = 0.9933, so 0.995 needs zero mismatches.
- **Chance that either mate of a pair is perfect** (divergence = (1 − ANI) + about 0.5% sequencing error):

  | Reads from | Either mate perfect |
  |---|---|
  | The genome itself | about 72% (consistent with EmilyKin's 49.3% own-read recall per read) |
  | A rep at 99% ANI | about 20% |
  | A rep at 98% ANI | about 4.5% |
  | A rep at 97% ANI | about 1% |

- **At 0.95** (at most 7 mismatches per mate), roughly 68%, 87% and 97% of pairs qualify for reps at 95%, 96% and 97% ANI. This ignores uneven divergence along the genome, which lowers all of these.
- **Should say:** sylph's 95% genome ANI is not per-read identity ≥ 0.95. 3b yield depends strongly on each selected rep's ANI. At 0.995, 3b only credits reps at ≥ 99% ANI.

**2. The pilot gate measures the wrong thing.**
- sylph's `-u` share counts all reads of a detected genome: assembled ones, and ones below the leaf cutoff.
- The draft's own uniform-sampling argument says sketching the unresolved FASTQ is biased, so treat that only as a diagnostic.
- **Should say:** gate on GPU-mapped leaf pairs on the selected 3b genomes, at both 0.95 and 0.995, as a share of the tier-3 input. This is about one sample-tier of GPU time.
- The gate also leaves 1–3% undefined.

**3. The wetland GPU time contradicts the draft's own scaling.**
- The 40k pairs/s was measured on an 11-part index; tier 3 is 18–20 parts.
- If time scales with parts, the rate is about 23k pairs/s: about 25 min per run and about 330 GPU-h, not 195.
- The five finished samples' tier-2 rates (from the `.dataset.mappings` meta and parquet mtimes) range from 17k to 54k pairs/s, median about 43k. FM's GPU was shared with a second salterns worker at the time.
- **Should say:** about 200–330 h at 5070 Ti speed; H100 speed unmeasured. The "0.4× tier 2" ratio is also unmeasured, because no wetland tier 2 has run yet.

**4. "Wetlands must run tier 3 inline because of storage" contradicts the lean-storage decision.**
- `unassembled_campaign/lean.py` records your decision at 11:10 PM CST: no unresolved FASTQ is kept, and wetland tier 3 re-reads its input from ENA through masks.
- So the 5.9 TB of FASTQ is moot, and a project-wide union is possible at the cost of re-downloading. The pilot README estimated about 23 h at 80 MB/s for 12.2 Tbp.
- **Should say:** there are two choices.
  - Inline per run: no re-download, selection per run.
  - Deferred union: one re-download pass, union selection.
- Sketching inline now is right either way.

**5. Output storage is understated, and the lean savings are unmeasured.**
- Outputs other than FASTQ under the full store, five samples: 176–247 B per unassembled pair (9.2, 10.2, 5.3, 8.0 and 7.6 GB per sample).
- Wetlands: about 28 G unassembled pairs × about 210 B ≈ 6 TB before any tier-3 parquet, not 3.7 TB. Adding tier 3 at up to 134 B per pair gives about 9–10 TB.
- `/scratch1` has 11T free and is 86% used by everyone.
- No lean run exists yet (no `*.mask.npy` anywhere). Size the lean store on the first runs before committing all of wetlands to `/scratch1`.

**6. Correction to decision 8, where things run.**
- **FM free space:** `/mnt/hot` 2.2T, `/` 1.5T, `/mnt/cold` 926G, `/mnt/warm` 778G. That is about 5.4 TB total, 2.2 TB at most on one disk.
- **Poplar free space:** `/scratch1` 11T, `/scratch` 307G.
- So "FM has more storage" holds only against poplar's local `/scratch`. Poplar `/scratch1` can hold the 224 re-downloaded runs, which are processed one at a time (about 0.8 TB of reads by the earlier estimate).
- Your rule leaves 24 salterns samples without a host: 18 have reads only on poplar, and 6 have no local assembly. A salterns union would therefore cover only the 15 samples on FM unless reads are copied.
- **Should say:** sylph for salterns and GROW runs on FM, and FM needs a sylph binary first.

**7. The tier-3 input factor of 0.96 comes from salterns only.**
- In the wetland sylph pilot, the wetland MAG catalogue covered 70–82% of sequence abundance (`summary.json`), against a median of 34% of reads mapping to the run's own assembly.
- The catalogue was built from these same runs, so tiers 1–2 may resolve much more in wetlands. The 27.2 G pairs and 5.9 TB are upper-end figures.
- **Should say:** give a range, and measure it on the first wetland runs (the README already plans `mates_aligned_share`).
- 553 + 224 = 777, not 781; four runs are unaccounted for.

**8. Replace the one-sample figures with the five finished salterns samples.**

| Measure | Five samples |
|---|---|
| Unassembled share of pairs | 51.0–87.2% (mean 76.8%); the draft cites "81.8, 87.2, 60.1" |
| Tier-3 input, share of unassembled | 92.7–97.0% |
| Tier-3 input, share of all pairs | 49.4–82.5% |
| Species calls from tiers 1–2, share of all pairs | 1.5–5.7%: R2A_B_H2O 1.52, R2A_A_D1 3.07, R2A_A_D2 3.51, R2A_B_D2 4.77, R2A_C_D1 5.73 |

**9. The yield table has four errors.**
- **sylph paper percentages:** 22.8% (ocean) and 36.1% (plant) are after adding ocean and soil MAG catalogues. The GTDB baselines are 17.4% and 25.5%. The biofloc 15.5% includes IMG/VR viruses, and the paper used GTDB R214.
- **"Ceiling":** this is an analogy across environments, not a bound.
- **Pair counts:** 1–12% of 27.3 M is 0.27–3.3 M pairs, not 0.43–3.2 M.
- **"More than 70% stay without a species call in every scenario"** fails at the top of the range: 78.7 − 12 = 66.7% of all pairs. It should say "at least about 85% of the tier-3 input".

**10. The Kaiju row cites the wrong study.** The 45% false species calls come from the EmilyKin leave-one-MAG-out test (`kaiju_read_recruitment/UNASSEMBLED_READS.md`). The salterns Kaiju pilot reported genus accuracy of 96% and 70%. Label the 10–15% figure as combining the two.

**11. The score guard needs tightening, and the merge has a clade-level gap.**
- **Guard rule:**
  - Require a strictly higher score; on a tie, take the LCA across tiers.
  - Compare against the best score from tiers 1 and 2 together, not tier 2 alone.
  - The column is `best_AS` in `<tier>.calls.parquet` and `final.parquet`; `bas` is only an internal name in the TSV path.
- **Merge rule:** `_merge_parquet_calls` picks the deepest clade, with the earlier tier winning at equal depth, and never compares scores. So a tier-3 genus call from a lower-scoring alignment would override a tier-2 family call that came from a high-scoring tie. Apply the guard to clade calls too.
- **Taxids:** they are per database (`final.meta.json`: "node in that tier's DB taxonomy"). Genus and family tables across tiers must be joined by GTDB r232 name.
- **Limitation to state:** tier-2 leaf calls are never re-examined, so tier 3 cannot correct a false tier-2 species call.

**12. Profiling CPU is unsupported, but the conclusion holds.**
- "At most 2 core-min per sample" has no source. The paper's 724 samples in under 4 h on 40 cores bounds it at about 13 core-min per sample, or up to about 210 core-h for 953 samples.
- Inline per-run profiling cannot share one database load across a batch. With the 24 GB `.syldb`, the pilot's load rate implies about 6–7 min per load. The seekable `.syl2db` should load much faster per call, but that is unmeasured.
- **Should say:** about 63–275 core-h in total, still at most about 9 h of one 32-thread slot.

**13. The detection floor assumes ANI near 100%.** E[N_a] carries a factor τ^k. At 97% ANI the floor is about 1.6× higher, and at 95% about 2.2×. That is roughly 550–650 and 750–870 pairs of a 4 Mbp genome, not 300–400.

**14. 3a cannot be "kept resident" with the current code.**
- Wetland tier 2 (49 parts) plus 3a (17 parts) at 1.36 GB each is about 89.7 GB, or 83.5 of the H100's 93.6 GiB, before working memory.
- Commit 65711e6 keeps one resident index per process.
- FM's `--gpu-share 3` slices have already logged OOM failures (`salterns/runs/events.log`, 8:57–10:21 PM CST).
- **Should say:** run tier 2 on one H100 and tier 3 on the other, or stream parts.

**15. 3a and 3b need checks before they are built.**
- **Own MAGs among GTDB reps:** 80.4% of r232 reps are metagenome-derived. Check the 1,908 wetland and 229 salterns reps for these projects' own deposited MAGs, by BioProject or by skani ANI ≥ 99.9% against the group's MAG, and drop them.
- **Mixed labels:** two salterns species groups carry more than one species label.
- **3b needs skani as well as the name join.** GTDB-Tk leaves a MAG unnamed when AF < 0.5 or ANI is just under the radius. A 3b rep of the same species would then be credited as an external species. Use the `db_ext` rule (ANI ≥ 0.95, AF ≥ 0.5, exactly one group).

**16. Novel-representative deduplication is incomplete.**
- `chenry/gtdb-r232/novel_named_summary.txt` matched the novel set only against the 324,381 genomes that are new in r232, not against all 199,923 representatives.
- 8,545 novel reps are at ≥ 99.99% ANI to new r232 genomes, so part of the novel set is stale.
- **Should say:** deduplicate with skani against `gtdb_r232_consolidated`.

**17. The sketch hook has three gaps.**
- It must run before the driver's `rm -rf "$w"` on every run, including `HANDOFF_SKIP` runs, on every driver host. A poplar driver is running now (`wetland_reasm1k`, `big_and_rescue` list, started 10:40 PM CST).
- Per-run cost: the mean run is 16.4 Gbp, so about 2.1 min at 1.76 cores and about 210 MB of sketch, not 1.5 min and 140 MB.
- FM has no sylph binary.

**18. Two items listed as unresolved are now resolved.**
- **Wetland catalogue:** `build_info.json` (genomes 13,164, refs_grouped 6,966), `reps.txt` (6,198 lines) and `species_groups.json` (6,966 members on 2,241 reps) agree: 13,164 = 6,198 in the index (19.24 Gbp) + 6,966 grouped. The README's "61 GB" is the `.npz` files only; with the caches it is 122G.
- **Poplar internet:** `curl -I` from poplar to `storage.googleapis.com/sylph-stuff/gtdb-r232-c200-dbv2.syl2db` returned HTTP/2 200 (about 11:20 PM CST), so the database can be downloaded there. A wetland run on poplar, where sylph is already installed, is a valid pilot under your rule.

**19. Four claims are worded more strongly than their evidence.**
- Bias from patchy leftover reads is an inference; no source tested it.
- "No GPU profiler exists" rests on two web searches; it should say "none found".
- The R = 0.95 and 0.98 agreement between alignment and sylph comes from 50 gut samples.
- Our CoverM agreements (Spearman 0.989 and 0.990) were against project-MAG databases, with wetland reads sketched single-end. They do not validate selection at GTDB scale.

**20. Option C wording overreaches.** The 19.4% / 6.3% leave-one-MAG-out rates are the closest measured analogue, not a prediction for C. C's speed uses the kernel's per-part cost, so it is optimistic; its rejection stands anyway.

**21. A missing risk: false calls from contaminants and conserved regions.**
- Metagenome-derived reps can carry up to about 10% contamination, plus rRNA operons and mobile elements.
- Because selection is per sample, a conserved region can pull in reads from absent species at ≥ 0.95 when the competing genome is not in the index.
- **Mitigation:** a per-genome consistency check, comparing a genome's leaf-pair count and how many of its contigs they span with the count expected from sylph's coverage.

**22. Small points.**
- `-I/--read-seq-id` only changes the `-u` estimates, not which genomes pass.
- "Rows where the coverage correction could not run" in practice means the HIGH case. At LOW coverage the naive ANI is about 0.88, which fails the 95 cutoff.

## B. Claims that survive

- **Tier-3 input for R2A_A_D1:** 21,500,603 pairs, 96.2% of unassembled and 78.7% of all pairs. Clade-called pairs are passed on.
- **Per-pair sizes:** 217 B per pair of gzipped FASTQ, 134 B per pair of tier-2 parquet, 2×149 bp reads.
- **GTDB r232 representatives:** 654.71 Gbp over 199,923 genomes.
- **Index format:** an index part holds codes at 1 B per base plus minimizers, with density 0.182 = 2/(w+1). That gives 1.36 GB per 400 Mbp, so GPU footprint ≈ `.npz` size is plausible. With caches it is 6.3 GB per Gbp (122G / 19.24 Gbp).
- **Index build:** about 22 s per part (`build_db.out`: 1,082 s for 49 parts). Hashing and sorting run on the GPU (`seedmap.build_index` uses cupy).
- **Option C arithmetic:** 1,637 parts, 2.23 TB (4.45 TB with caches), 587–1,344 pairs/s, 301–690 GPU-days. It is rejected.
- **Option B memory:** 3.27 G k-mers, 26.2 GB of hashes (sylph's file is 25.87 GB), 39.3 GB as a table, about 48–50 GB with the novel reps. c = 1000 gives about 10 GB. Deferring B is right.
- **sylph sketching cost:** 0.224 core-min per Gbp, so 69 core-min for salterns, 13.7 core-h for GROW and 47.8 core-h for wetlands. Sketches take about 12.7 MB per Gbp (about 163, 47 and 4 GB).
- **sylph 1.0.0 on poplar:** it has `-1/-2`, read deduplication on by default and no interleaved mode. The wetland driver keeps separate `_1`/`_2` files, so paired sketching works.
- **3a sizes:** 229 salterns and 1,908 wetland GTDB species names. Each name maps to exactly one species group in both projects, so the name join is one-to-one. 0.655 Gbp is 2 parts and 6.56 Gbp is 17 parts.
- **Detection floor near 100% ANI:** λ ≈ 0.017–0.02, about 300–400 pairs of a 4 Mbp genome.
- **FASTA coverage:** 99.4% of representatives on poplar (93,062 + 105,700), 1,161 missing.
- **Poplar at 11:17 PM CST:** both H100s idle (4 MiB used, 0% utilization), load 468 / 452 / 429, `/scratch1` 11T free (86% used), `/scratch` 307G free (97% used).
- **Overall ranking:** A (sylph selection plus GPU mapping) over B and C. sylph's CPU cost stays small next to your GPU-first rule even at the corrected upper bound. Sketching inline now is time-sensitive, because the reads exist only once until they are downloaded again.

Files checked:
- /home/freiburger/Documents/prFBA/mag_read_lca.py
- /home/freiburger/Documents/prFBA/unassembled_campaign/lean.py
- /home/freiburger/Documents/unassembled_nt_lca/salterns/runs/events.log
- /home/freiburger/Documents/unassembled_nt_lca/wetland/db_dataset/build_info.json
- /home/freiburger/Documents/unassembled_nt_lca/wetland/meta/build_db.out
- /home/freiburger/Documents/unassembled_nt_lca/wetland/meta/species_groups.json
- /home/freiburger/Documents/MicrobiomeNotebooks/wetland/reasm1k/reasm1k_driver.sh

</details>
