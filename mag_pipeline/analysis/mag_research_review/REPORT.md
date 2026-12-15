# Review of ry-xu/mag-research (X post "How an amateur biologist ...") compared with our mag_pipeline

Scope: I read their article and their repo (single commit e03c9bf, "Initial public release", 2026-12-08 10:09 AM CST) without building or running any of it. On our side I read the pipeline docs and outputs; I ran nothing and changed nothing. Their files are cited relative to the repo root (`mag-research/`). Labels: **[code]** what their or our source does; **[docs]** what docs or the article claim; **[measured]** numbers from our files; **[DK]** domain knowledge. Some numbers come from review subagents and nobody has checked them; I flag those as **critic-computed, unreviewed**. I re-derived the key planted-benchmark numbers myself today (section 5, R8).

## 1. Bottom line

- **What they built.** One method that assembles and bins together, and is fully reference-free. A self-written multi-k de Bruijn assembler (k up to 119) feeds a greedy, Leiden-like solver. The solver assigns graph unitigs to genomes by minimising one energy that adds up:
  - per-unitig negative-binomial depth fit, with a fixed 18% systematic depth floor;
  - tetranucleotide composition plus self-supervised embeddings;
  - a penalty for open (unconnected) unitig ends;
  - single-copy-marker duplication.
- **Their benchmarks, stripped of framing:**
  - Out-of-sample wins on simulated and mock communities: CAMI Airways-10 and GI-10 multi-sample (against MEGAHIT co-assembly baselines), CAMI Airways and GI single-sample, ZymoBIOMICS D6331 (9/9 vs SemiBin2 9/7), and the held-out nondev_ncbi20_s2 (19/16 vs 17/12; 15 vs 7 at 95/2) (`docs/benchmarks.md:19-23,44-49`).
  - On real wild samples in single-sample mode (the mode that built their catalogue) they trail a standard assembler plus binner on GUNC-pass MQ in all 4 completed comparisons (monkey gut 59 vs 63, Yellowstone 5 vs 14, Hakuba 5 vs 12, shallow control 3 vs 6). On monkey gut HQ they match the MEGAHIT binners (28 vs 24–28) but trail metaSPAdes + best binner (28 vs 66/30), the baseline closest to our SPAdes rollout. Only after their post-hoc drop of <1 kb contigs (68/31) do they lead there.
  - Their real advantage is genomes per CPU-hour against stock tools.
  - The release cannot reproduce their tables or catalogue.
- **How it relates to ours.** Their goal is novel genome discovery. Ours is BV-BRC-annotated probabilistic genomes for genome-scale metabolic models (GEMs), plus honest accounting of unbinned sequence. Their method has nothing for unbinned or no-hit sequence and produces no functional output. Ours abstains wherever references run out: 20 of 42 MAGs on R2_C_D2, and 485 of 1,394 across the cohort.
- **Whether their method reaches our biggest gap is unmeasured.** 99.7% of R2_C_D2's no-hit fragments are read pairs, and a contig binner run on our ≥1 kb contigs would see only 29,030 no-hit contigs (49.9 Mbp). But their assembler keeps graph-connected unitigs down to 200 bp, and 38% of R2_C_D2's scaffold bp is under 1 kb, so part of the no-hit pairs may sit on short sequence their graph would keep. The deciding number, the share of no-hit pairs that map to sub-1 kb scaffolds, has not been measured (section 6).
- **Most important lesson: pooling samples, not their solver.** Our own data agree with their "multi-sample helps" result:
  - Site co-assemblies found 212 species (36% of 585) that the per-sample rollout missed, and mag_pipeline never sees them.
  - Of R2_C_D2's species-level calls on unassembled reads, 94% land on co-assembly MAGs (critic-computed, unreviewed).
- **Second lesson: their scorer exposes a blind spot we share.** I confirmed it on our planted data. At planted contamination of 17–23%, 45 of 72 same-genus or same-family MAGs still pass CheckM2+GUNC KEEP. Our reference audit's bp-recall for such donors, when the donor is absent from the database, is only 0.04–0.09.

## 2. What they actually built (from code, not the marketing)

**Assembler (bm-graph, Rust)** [code]
- Iterative multi-k assembly in the IDBA-UD/MEGAHIT style. Default k list is 21–119, capped at read length − 11 (`crates/bm-graph/src/main.rs:1346,1515-1525`).
- Multi-sample mode is one pooled co-assembly with per-read sample tags (`paths.rs:597`).
- "Lossless" is opt-in (`--lossless-unitigs`). By default every k stage pops bubbles (ratio 0.15 single-sample, 0.05 multi-sample) and cuts low-coverage branches. Single-sample runs also pop microdiversity bubbles (`main.rs:1356-1357,1415-1416`; `graph.rs:1437-1482`).
- The production flags are not in the repo.

**Depth** [code]
- The solver's coverage is "read touch": the count of error-corrected reads whose exact k=119 k-mers hit a unitig (`paths.rs:516-621`; `python/opus_onephase/graph.py:544`).
- `docs/pipeline.md` §2 says the k=19 mapper produces it. That is wrong; the k=19 mapper fills other columns.

**Energy** (`engine.py:1-11,1388-1628`) [code]
- Depth term: per-unitig NB2 deviance with r = 1/(α + 1/(SY+0.5) + sys_depth²), where α = 0.04 and sys_depth = 0.18 is fixed (`:45-46`).
- Composition: TNF Hellinger plus the per-run embedding cost.
- "Kirchhoff" is a **dangling-end penalty**, not flow conservation. Each end pays β·(1 − closure), with β = min(1 + 0.6·kmer_cov, 12) nats (`:57-59,1497,1508-1514`). Closure weights: GFA edge 1.0, paired-end link 0.5 (`:349-409`).
- Also an SCG duplication term (γ1 7, γ 22) and κ = 1 per genome.
- The solver is greedy: node moves plus exact-ΔF merges and kNN merges. There is no ILP/LP/flow solver.
- Unitig membership is one genome, a pair {A,B}, or copy-2 (`:1531-1593`).
- **Every single-sample run goes through a different solver**, `bucket_solver` (`:227-228,3614-3616`). Yet 3 of the 4 ablation tiers are multi-sample (`docs/ablations.md:9-13`), so the production path was barely ablated.

**Other components** [code]
- Embeddings: per-run, self-supervised (InfoNCE on two crops of the same unitig; `crates/bm-uemb`).
- Readout: copy-budgeted walks; repeats are crossed only on spanning read pairs (`join_policy="spanned"`, `engine.py:91-120`).
- Post-solve purity steps: soup split, strain peel, marker-conflict "shield peel" (`replicon_filter.py:743,886,1014`). All are reference-free.
- The "eukaryote" class is a size/marker-sparsity rule (`replicon_filter.py:965`). In merges it switches off the SCG penalty and lifts the genome ceiling from 16 to 45 Mb (`engine.py:2119-2126`).
- 129 tunable fields in `Params` (`engine.py:44-245`). Many comments name dev samples ("cook2024", "jin-ms8", "reims").

**What is new vs prior art** [DK]
- Every ingredient has precedent:
  - graph-aware binning: GraphBin/GraphBin2, MetaCoAG, GraphMB, RepBin, UnitigBIN;
  - multi-sample unitig-graph strain work: STRONG/BayesPaths, DESMAN;
  - crop embeddings: COMEBin, SemiBin;
  - multilevel optimisation: Leiden.
- What is new is the integration into one energy over their own k=119 graph, read-touch depth with no BAM step, contigs spelled after binning, and heavy CPU engineering.
- There is no independent or peer-reviewed evaluation.

## 3. How credible are their results

| Claim | Verdict | Why |
|---|---|---|
| "Slightly better than state of the art" | Partial | Out-of-sample wins on CAMI Airways-10 (62/36 vs 46/18), GI-10 (89/56 vs 80/46), the single-sample CAMI and D6331 panels, and held-out nondev_ncbi20_s2 (19/16 vs 17/12); all simulated or mock; Marine-10 is in-sample (`docs/benchmarks.md:31-33`). Baselines were MEGAHIT co-assemblies. VAMB ran without `-o` and scored 0/0 on 3 panels (`:37`). COMEBin is named but never reported (`:51`). Real multi-sample: HMP2 loses 25/11 vs 33/12; Wetland PRJEB41770 roughly ties, 11/1 vs 10/1 (`:34-35`). |
| "All benchmarks out-of-sample except CAMI Marine" (article.md:73) | Unsupported as stated | The assembler code records a former "D6331 component minor-AF lock" (`softflow.rs:438,883`). A "dev control" row sits in the "Unseen" table (`benchmarks.md:65`). The <1 kb fix was chosen by forensics on the wild test runs and then reported on them (`:107-113`). Plant/mouse-gut dev tiers are probably CAMISIM siblings of Airways/GI (inference). Only nondev_ncbi20_s2 is shown to be held out. |
| Respectable in single-sample mode | Partial | GUNC-pass MQ vs best MEGAHIT binner: monkey gut 59 vs 63, Yellowstone 5 vs 14, Hakuba 5 vs 12, shallow control 3 vs 6 (`:60-65`). With their post-hoc <1 kb drop, monkey gut becomes 68/31 (`:111`). Their own summary: MEGAHIT+SemiBin2 recovers ~1.07× more per sample (`:124-125`). |
| Three components drive performance (graph, ≥200 bp unitigs, 18% floor) | Partial | Effects are large and sign-consistent within their model on 4 in-sample tiers: adjacency −30.7, depth bundle −34.0, <1 kb −18.0 HQ, against a ~90 HQ baseline (`ablations.md:24-35`). Not on the single-sample production path. 0.18 was never swept, and the same literal is hard-coded outside Params (`walks.py:190,214,277`; `replicon_filter.py:155,228`). The ablation harness is unshipped, so whether the "sys_depth only" arm reached those literals cannot be checked. |
| >10× speedups and per-CPU-hour economics | Speed partial; economics unsupported | Their own accelerated standard stack is 13.88× faster than stock, but on a non-deterministic rewrite. Bit-exact megahit_exact gives ~2.95×; their pipeline gives 6.97–9.69× (`speedups.md:48-58`). Their 2.56–11.94× edge is measured against stock tools. The "$71k" counterfactual has no shipped data. |
| ~200k new species | Holds only at MQ | 204k at the study-blocked floor; the article's table uses the upper-bound row 4b, 242.5k with 8,302 unscreened (`quality_and_validation.md:34-37`). At GTDB's QS>50 bar: 178k, floor 155k. An unshipped GBDT pre-filter dropped 74.4% of bins before CheckM2 (`speedups.md:60`; claimed MQ recall 99.17%). HQ is not MIMAG HQ. Catalogue has 14.4% of genomes at ≥5% contamination vs 5.0% in GlobDB (`:61-62`). |
| Giant viruses and eukaryotes | Unsupported as discovery | 7,600 viral and 997 eukaryote species, not deduplicated against GVMAG/GOEV/TOPAZ/SMAGs. 3,642 viral cards carry a placeholder contamination of 10.0. Tiara/compleasm/CheckV code is not in the repo (`quality_and_validation.md:68-76`). |
| Reproducibility | Not reproducible | Not shipped: production command line, fleet presets, cloud worker, marker HMMs, bm-qc/bettercheck weights, bench truth tiers, `refree.py`, baseline commands, the catalogue. One squashed commit, no CI, docs self-labelled AI-generated (README:5). |

Their scorer has two gaps of its own:
- The shared-contig guard compares names only. Their readout gives each bin unique contig names, so duplicated sequence is never flagged (`bench/score.py:392-399`; `readout.py:336-341`). Credit still goes only to bins whose genome truly contains the sequence (`score.py:433-437`).
- The scorer computes `contaminated_hidden_from_checkm2(_and_gunc)` (`score.py:917-923`), but no document reports it.

The same samples get different numbers in different tables because of reruns and different hosts (Hakuba baselines 12/4 vs 10/2). That variation is as large as several claimed margins.

## 4. Pros and cons, adversarially checked

| Dimension | Theirs | Ours | Verdict (claim ids) |
|---|---|---|---|
| Goal and output | FASTA bins plus taxonomy; no annotation or metabolic output (`run.py:180`) | BV-BRC PATRIC probabilistic genomes for GEMs. In silico model-vs-model test: Biolog Jaccard 0.686 vs nulls 0.286/0.087 (`gem_flux_validation/RESULTS.md:34-40`) | Ours fits prFBA; theirs is not directly usable. Our validation is in silico (truth = the source genome's GEM), as simulated as their CAMI panels (pro_ours-03, goal_fit-13) |
| Reference dependence | None in the energy (`engine.py:1-11`). GUNC and a skani pre-strip only gate or deduplicate whole bins | A MAG gets a genome only with a reference at ≥83% ANI and AF ≥15%. R2_C_D2: 20/42 abstain (16 of 33 KEEP). Cohort: 485/1,394 abstain, 77 have no reference anywhere. MAG genomes are n=1 (p=1.0) | Real con for us. Their bins exist regardless, but they cannot feed a BV-BRC-only GEM either (pro_theirs-09, -10, goal_fit-09) |
| Novel lineages | Their whole purpose, but they do worst in extreme environments (Yellowstone, Hakuba) | The novel DB (335 C+B-self MAGs, Prodigal+RAST) is read by no production stage. The only archaeal-marker bin on R2_C_D2 is a chimera (Bin.057) | Neither produces GEMs for novel lineages. Whether RAST self-annotation counts as "BV-BRC only" is your call (goal_fit-09) |
| Unbinned / no-hit sequence | Parked in `unbinned_shards`; no read-level accounting (a bp/k-mer fate ledger exists, `readout.py:366-395`) | Every read pair and every ≥1 kb contig bp is accounted for. But 77% of R2_C_D2's step-8 pool is no-hit, the clearinghouse only records calls, and 0 of 6,934 greedy genomes pass pool QC | Our accounting is better, but it yields nothing usable today. How much of the 99.7% of no-hit that is read pairs their graph would reach is unmeasured (pairs on <1 kb scaffolds would be inside it) (pro_theirs-01, pro_ours-10, goal_fit-16) |
| Short sequence | Keeps graph-connected unitigs of any length; prunes only isolated, tip or discordant <1 kb at S=1 (`graph.py:347-378`; `readout.py:510-540`). Admits <1 kb admixture drives GUNC failures (`benchmarks.md:117`) | 157.5 Mbp (38%) of R2_C_D2 scaffold bp is <1 kb and enters only as read pairs (22–62% across 15 samples). Binners' effective floor is 1 kb (MaxBin2) | Their −18 HQ (1 kb arm) is in-sample. Short sequence helps as links and hurts as members (pro_theirs-05, -06, goal_fit-12) |
| Multi-sample | Joint graph; strongest on CAMI multi-sample | Per-sample SPAdes in default mode, by design (`--meta` only as a fallback after two failed default attempts, salterns_rollout_local/README.md:105; all 15 local params.txt lack `--meta`); within-site depth from 9–12 libraries; site co-assemblies exist but are not inputs to mag_pipeline | Their numbers don't transfer, but the principle does: 212 co-assembly-only species in our own catalogue (pro_theirs-03, -04, pro_ours-13) |
| Contamination control | Energy rewards closing open ends (β up to 12/end). Docs: +1.1 to +3.2 pp contamination and more misjoins (`ablations.md:64`); 5 over-merged Yellowstone bins at 11–52% (`benchmarks.md:118`). Reference-free post-solve purity steps exist | Reference audit, combined:031: bp-precision 0.982 / recall 0.650 on real chimeras, plus a QC gate and an independent CheckM1 check | Ours has a reference channel they lack, but 0.982/0.650 is in-sample and the best of 80 grid points on the same 13 samples. Same-genus donor-absent recall is 0.04–0.09 (verified below). No head-to-head on the same bins (pro_ours-01, -07, goal_fit-10, Gap 1/2) |
| QC blind spots | Same CheckM2+GUNC; catalogue has 14.4% at ≥5% contamination; "hidden" metric computed but never reported | Planted gate arm (verified today): 34/173 contaminated MAGs (dose >0.05) show CheckM2 ≤5 with GUNC pass, all same-genus or same-family. At dose ≥0.2 (true share 17–23%), 45/72 congeneric MAGs pass KEEP; different-phylum 0/40 | A shared blind spot. On this axis the two pipelines are symmetric (pro_ours-02, Gap 1) |
| Validation rigour | Leakage, one run per panel, no confidence intervals, 129 params tuned over ~38 dev cycles | Pre-declared criteria, held-out and leave-MAG-out controls, some bootstrap CIs. But the cluster_sim PASS was reached on criterion v3 after failures at v1 and v2, is bound to retired k-means, and greedy G1m is "uncalibrated" | Ours is better in degree, not in kind (pro_ours-05, -08, -18, Gap 2) |
| Compute | All CPU; speedups measured on Apple ARM toy tiers; catalogue fleet on x86 GCP. GPU only as an Apple Metal k-mer counter | GPU for step-6 read classification (gpusw.seedmap; R2_C_D2 classify 160.6 s on FM), with a documented +3.6% credit shift. Steps 7–8 on CPU minimap2 (AS scale) | Their cascade concept helps our pool QC (R4). Their tools themselves are unusable (no weights) (pro_ours-12, -16, goal_fit-15) |
| Reproducibility | Not reproducible (section 3) | Frozen contracts, code hashes per run. But the greedy build is uncommitted, and DESIGN §1/§9 still describe k-means | Ours is better, with a known doc and commit gap (pro_ours-11) |

**Sub-claims the verifiers refuted (all claims came back weakened; none was refuted outright):**
- "They have no post-binning contaminant removal." Wrong: soup split, strain peel and shield peel exist (pro_ours-07).
- "CheckM2/GUNC cannot see <1 kb admixture." Wrong: GUNC flagged it (15/74 bins). How much CheckM2 misses is unmeasured (pro_ours-02).
- "Reference-free binning is the only route for no-hit sequence." Overstated: co-assembly, our novel DB or a REFDB extension are alternatives. How much of the no-hit read pairs a graph assembler could reach is unmeasured (pro_theirs-12, goal_fit-05).
- "Depth for greedy contigs needs re-mapping." Wrong: per-library `<lib>.d1000.txt` tables cover every ≥1 kb contig for all 39 samples. `metabat_depth.txt` starts at 2.5 kb (pro_theirs-08, goal_fit-08).
- "Their shared stems would double-count abundance in our pipeline." Wrong: step 6 would turn them into ambiguous or cluster-level credit and lose the abundance instead (goal_fit-02).
- "None of their tools targets our steps." Wrong: the CheckM2/GUNC cascades and skani_turbo do, though they are unusable as shipped (goal_fit-15).
- "mag_pipeline never sees the majority of our best representatives." Wrong: it misses the 212 co-assembly-only species, not a majority (pro_theirs-03).
- "skani's short-query floor explains our 91% no-hit contigs." Unlikely: contigs ≥5 kb are about 95% no-hit too (pro_theirs-15).
- "A size pre-gate before pool QC is results-safe." Wrong: a 150 kb bin scored 48.2% completeness.

## 5. What we should change

Ranked, all kept by both critics. For every one: shadow only, writing outside `runs/` while `magp-s78-lane` runs. The pipeline session relayed your approval of a greedy stage (about 5:16 PM CST); I have not verified it, and nothing below depends on it.

**R1 (high). Validate greedy G1m against simulated truth before its genomes are pooled or turned into genome objects.**
- **Basis:** the idea comes from their scorer: a per-genome loss split (`bench/score.py:676-701`) and the hidden-contamination count (`:917-923`). The need is ours: the cluster_sim PASS is bound to k-means `cluster.py` 1b2aa994 (DESIGN.md:1381-1393), and the label is "uncalibrated" (DESIGN.md:1445-1460).
- **Where it plugs in:** `validation/cluster_sim/{sim.py,score.py,PREREGISTRATION.json}`. A G1m backend adapter is needed first, because `sim.py:40,73` calls `cluster.run`. Build it against the merged greedy stage, not the taxfold worktree.
- **Compute:** CPU only, because the 0.9×best rule needs minimap2 AS. The remap at `-N 1000 -p 0.2` is unavoidable (the old PAFs are `-N 50 -p 0.5`) and peaks at about 30–40 GB per index part. That rules out TF (the 24 GB rule). FM had 69 GB free at load 86 at 5:57 PM CST, with the lane running, and `run_full_fm.sh` needs 88 GB. Poplar is barred from new CPU jobs under the current exception. So it waits for the FM lane, or needs your OK for poplar. The greedy build itself (~8.9 GB) fits on TF.
- **Risks:**
  - A purity-only gate rewards over-splitting.
  - Simulation may not reproduce real no-hit structure.
  - With an empty MAG-target source, the FG fold cannot run.
- **First experiment (merged from both critics):** freeze a criterion v4-greedy before any run.
  - Design: 120 sources, one seed. Strata by source-to-nearest-reference ANI (species present excluded, 85–95%, <85%), mixed to match R2_C_D2's top-hit tiers (species 45% / genus 55%). Declare the MAG-target source (synthetic MAGs from source genomes) in advance.
  - Gates:
    - C1: gene-capture F1 vs V4, CI lower bound > −0.02.
    - C2: purity ≥0.80.
    - C3: ARI ≥0.50.
    - C4: mixture genomes (purity <0.80) hold ≤10% of greedy read pairs.
    - C5: median per-source best-genome share ≥0.5, to guard against over-splitting.
  - Reported, not gated: the loss split (best / other greedy / folded / unclustered / no-hit), and hidden contamination with its N (likely near zero).
  - Stage B (family-level holdouts, 75% ± 5% no-hit) runs only if this passes.
  - On FAIL, genomes stay "uncalibrated" and are not pooled.
- **Your decision:** whether greedy genomes may be pooled or get genome objects before this passes, and the thresholds.

**R3 (high). Bring the site co-assembly MAGs into mag_pipeline.**
- **Basis:**
  - [measured] 212 co-assembly-only species (comparison_rollout/README.md:44-48). `runs.py:33-50` reads only rollout DAS Tool bins.
  - Critic-computed, unreviewed: 938,613 of 939,095 own-tier species calls on R2_C_D2's step-8 no-hit pairs land on 220 R2_sediment co-assembly MAGs.
  - Caveat: in final_dereplicated.tsv, 178 of the 212 have no GTDB species name, so many may abstain in step 1.
- **Inputs:** 520 kept FASTAs are local (`~/Documents/salterns/reassembly_2026/work/coasm_mags_kept`). The assemblies (1.66–2.24 Gbp) are on KBase or poplar.
- **Compute:** stage 0 is a skani lookup on CPU (FM or TF, under an hour). A depth re-map later is CPU bowtie2/minimap2 on TF (CLAUDE.md keeps CPU minimap2 for binning depth).
- **Risks:**
  - Duplicate organisms if the 225 shared species are included.
  - Cross-sample credit semantics.
  - The recruit_holdout harness has never held out co-assembly targets.
- **First experiment:**
  - Stage 0: step-1 reference selection only (≥83% ANI, AF ≥15%) on the 212 co-assembly-only representatives, plus the 220 R2_sediment MAGs hit by R2_C_D2. Report the tier distribution, and the share of the 938,613 no-hit pairs that land on MAGs with a genome.
  - Pre-declared: <25% referenced, so stop (they become novel-DB/KBDL candidates only). ≥25%, so stage 1.
  - Stage 1: steps 2–5 without depth channels on R2_sediment. PASS: ≥60% stay KEEP, with no GUNC pass→fail.
  - Stage 2: step-6 targets on R2_C_D2 (sediment, not R2A_B_H2O water), gated on an extended holdout with held-out precision ≥0.99. Recruitment gains are reported, not gated.
- **Your decision:** cross-sample credit, and all 520 MAGs vs only the 212 co-assembly-only species.

**R8 (high, now partly answered). Measure what CheckM2+GUNC miss, and whether it matters for step 1.**
- **Observed (re-derived by me today from `/home/freiburger/Documents/prFBA/mag_pipeline/validation/planted/work/gate/gate.tsv`):**
  - Hidden at dose >0.05: 34/173 (19.7%; 22 same-genus, 12 same-family).
  - KEEP pass at dose ≥0.2: 45/72 for same-genus or same-family (28/43, 17/29); 0/40 for different-phylum.
- **Audit bp-recall, combined:031 (`.../panel/run/score/cells.tsv`):**

  | regime | same-genus | same-family | different-phylum |
  |---|---|---|---|
  | include.donor_absent | 0.04 | 0.26 | 0.91 |
  | exclude.donor_absent | 0.09 | 0.44 | 0.87 |
  | exclude.donor_present | 0.43 | | |

  Same-genus bp-precision in the exclude regimes is about 0.77–0.87, below the 0.90 per-class bar. That bar is applied only to the chimera arm.
- **Next experiment (read-only, CPU, seconds to minutes):**
  - Re-score per-MAG audit recall on the 34 hidden MAGs vs the 139 that were flagged (not stored; needs re-scoring).
  - Rerun only the step-1 lookup on the planted vs clean versions of those 34: does the reference or tier change?
  - Pre-declared: recall ≥0.5 on the hidden set means "audit covers it". <0.3, or any step-1 reference change, opens a same-genus audit follow-up.
  - Interpretation is one-sided. Planted donors are whole contigs, the easy case, so a low rate certifies nothing about sub-1 kb admixture.
  - Add QS = C − 5·Cont and MIMAG columns as report-only. State the ANI/AF-direction dedup convention in novelty counts.
- **Your decision:** only on any later change to KEEP or KEEP_SHORT.

**R2 (high, cheap). Add a "cohort MAG" accounting tier for no-hit reads.**
- **Observed on R2_C_D2 (critic-computed, unreviewed):**
  - 7.75 M of 9.27 M step-8 no-hit pairs join to the campaign's unassembled set. The remainder sit on ≥1 kb unbinned contigs.
  - Species-leaf calls: own tier 10.1% of all no-hit pairs, dataset tier 3.75%; 13.9% total, or 16.6% of joinable pairs.
  - These are at seedmap identity 0.95, not step 6's 0.98/0.96. They are accounting, not credit, and it is our own idea, not theirs.
- **Next experiment:** R2A_B_H2O and SF2_C_D2, fixed denominator (step-8 no-hit ∩ campaign-unassembled).
  - Report species-leaf shares at best_identity ≥0.98 split into: (a) this sample's own mag_pipeline MAGs, a step-6 miss diagnostic; (b) co-assembly or other site MAGs; (c) other-site MAGs. Also report the share landing on MAGs with a step-1 genome.
  - Pre-declared: on referenced cohort MAGs ≥5% → draft a `cohort_mag` tier for DESIGN §9.1. <2% → accounting label only.
- **Compute:** CPU, minutes, about 3 GB. The GPU calls already exist for all 39 samples.
- **Your decision:** whether cross-sample or co-assembly MAGs may receive credit.

**R4 (medium). Run GUNC only on bins that pass the CheckM2 part of KEEP.**
- **Where:** main's `mag_pipeline/cluster_pool.py` (the pipeline session's code; the review cited an older copy in the taxfold worktree). The change belongs in cluster-pool or the new greedy stage, not in taxfold code. On R2_C_D2, GUNC took 17:50 of the 30:43 pool-QC step (3:02:54–3:20:44 PM CST); `time_pool.txt`'s 42:02 includes the clearinghouse. 0 of 2,080 bins reached ≥50/<10, so KEEP is identical by construction.
- **Change:**
  - Gate = KEEP completeness − 20, as a parameter with an "all" setting (R1 and R8 want GUNC on sub-50 bins).
  - Put the gate in the DONE.json cache key.
  - Land it in the merged greedy stage.
  - No cross-sample batching (per-sample fingerprints).
- **Compute:** CPU only; CheckM2, GUNC and DIAMOND have no GPU path. Saves about 18 min per sample, about 12 h over 39 samples.
- **Test:**
  - A unit test replays `outcome()` on the stored R2_C_D2 table and must give an identical 0 / 2,080 / 4,854.
  - Positive control: 5 KEEP MAGs mixed with 20 greedy bins must get GUNC run and be POOLED, reading the same CheckM2 column `outcome()` uses.
- **Your decision:** whether reports may show GUNC as not run (NA) for bins below the gate. The change is the pipeline session's to make.

**R5 (medium). Multi-library depth coherence as greedy-genome QC.**
- **Basis:** their NB depth model with a systematic floor (`engine.py:45-46,1240-1257`). Calibrate our own floor; don't copy their 0.18.
- **Inputs:** d1000 tables exist for all 39 samples (12 or 9 libraries).
- **Fix to calibration circularity:** KEEP-MAG contigs were binned on this very depth, so calibrate instead on step-7 own-genome contigs grouped by resolved species-tier reference, or on KEEP_OWN contigs, stratified 1–2.5 kb vs ≥2.5 kb, with a GC term (haloarchaeal GC bias [DK]).
- **Compute:** CPU, seconds, under 2 GB. A GPU is unnecessary at this size.
- **Experiment:**
  - Calibration PASS: ≥95% of held-out same-reference contigs fall inside their own 99% envelope.
  - Discrimination: ≥70% rejection of contig pairs from different genera; co-abundant (within 2×) and same-genus pairs reported separately.
  - Only then report the outside-envelope bp per greedy genome. ≥25% in genomes with ≥10 contigs adds a depth-veto arm to R1.
  - Reaches only the 2,080 contig-bearing genomes.
- **Your decision:** none for QC; a membership veto needs it.

**R6 (medium). SPAdes graph adjacency as a greedy-genome coherence check (QC only).**
- **Basis:** in-sample adjacency effect −30.7 HQ on their k=119 graph (`ablations.md:28`), which may not transfer to default-mode SPAdes graphs.
- **Inputs:** R2_C_D2's `assembly_graph_with_scaffolds.gfa` (447 MB, 331,966 P lines) shares NODE names with contigs.fa. Graphs exist only for the 15 FM-assembled samples; the 24 poplar samples are unverified.
- **Compute:** CPU on FM or TF, 5–15 GB, minutes.
- **Experiment:**
  - Fix path length (≤3 sub-1 kb segments) and the repeat filter (depth >2× flanks) before scoring.
  - Precision on a length- and coverage-matched subset of KEEP-MAG contigs (1–2.5 kb, bottom-half depth). PASS: ≥95% of single-MAG closure calls point to the contig's own MAG.
  - Greedy coherence against a degree-preserving rewired null (100 permutations).
  - A step-6 channel only if this passes and R1 shows mixtures. Adding contigs to MAGs does not change an n=1 genome anyway.
- **Your decision:** any change to MAG FASTAs from graph evidence; copying the poplar graphs back to FM.

**R11 (low). Find out what the no-hit reads are.**
- **Experiment:** run SingleM on R2_C_D2's 9.27 M step-8 no-hit pairs and on a size-matched random sample of all pairs.
- **Pre-declared:**
  - ≥40% of marker reads placed at GTDB species or genus → a BV-BRC coverage gap; prioritise R2 and reference work.
  - ≥40% unplaced at ≥10× → novel, assemblable lineages; prioritise R3.
  - ≥40% unplaced at <3× → depth or assembly limit.
- **Add a eukaryote control.** SingleM, sylph, skani and REFDB are all blind to algae, and our waters are Dunaliella-rich: map R2A_B_H2O's no-hit pairs to *Dunaliella* nuclear, chloroplast and mitochondrial references (CPU minimap2 on TF, or seedmap on GPU).
- **Compute:** SingleM is DIAMOND-based, CPU only, TF; it is not installed locally.
- **Your decision:**
  - The Sandpiper accession lookup: salterns runs are public SRRs. It is zero-compute but sends accessions to an outside service.
  - CPU time.

**R7 (low). Wider depth for upstream binning.**
- **Gate 0 (free):** from mags_three_way.tsv, count species clusters with members at more than one site. <20% of R2A species elsewhere → drop R7.
- **Otherwise:** on a sediment sample, three arms, each with 2 binner seeds for a noise floor:
  - A: existing depth;
  - B: the 21 local R2+R2A libraries;
  - C: A + SemiBin2 (not installed locally).
- **PASS** on our objective: MAGs that pass KEEP after refine *and* get a step-1 reference must exceed A by more than A's seed range + 2, with GUNC fails not higher.
- **Compute:** CPU mapping on TF. A 39-library arm (~344 Gbp) is poplar-class and needs your OK under the current poplar rule.

**Dropped:**
- R9 (send 150–999 bp scaffolds through E1): near-zero gain. Greedy pools 0, E1's population view is below V4, the 150 bp floor is unvalidated at `-N 1000 -p 0.2`, and it changes a frozen contract and the read denominators.
- R10 (de novo binning of the 26,371 still-no-hit contigs): three binners already declined them (82% are 1–2 kb), the ≥3-bin PASS has no null, and any bin would abstain in step 1. It hinges first on your ruling on self-annotated genomes, plus R2/R3 results. If revived, start with a free single-copy-marker census.

**Their tools:**
- `megahit_exact` (bit-exact at `-t 1`, ~2.95×) is the only one worth considering for the wetland reasm. It needs a security review of the untrusted 2,505-line patch, an x86 build (it sets `-mcpu=native`), and a same-thread concordance check against stock.
- Everything else either changes results or needs unshipped weights.

## 6. Open questions and what would settle them

0. **What share of R2_C_D2's no-hit read pairs maps to its sub-1 kb scaffolds?** This decides whether a graph method (theirs, or SPAdes-graph rescue as in R6) can reach the no-hit pool at all. Settle it by mapping the 9.27 M no-hit pairs to the full `scaffolds.fasta` (seedmap on the GPU, or CPU minimap2 on TF).
1. **Are greedy genomes fragments of one organism or mixtures?** R1's simulation, plus R5/R6 as truth-free checks. Until then, 0/6,934 pooled cannot tell the two apart: leftover contigs averaging about 14 kb would fail completeness even if perfectly coherent.
2. **Does congeneric contamination that passes KEEP change step-1 references?** R8's next experiment. If yes, salterns, rich in congeneric halophiles [DK], is exactly where it bites.
3. **Is our 0.982/0.650 audit figure held up out of sample?** It was chosen on the same 13 R2/R2A samples. R1 and SF2 never entered the benchmark. Settle it with a planted arm on 2–3 R1/SF2 samples under the frozen rule.
4. **What is the eukaryote share of the no-hit pool, especially in waters?** Not determined. Marker proxies are gene-copy shares, not DNA shares. The *Dunaliella* mapping control in R11 settles it.
5. **The archaeal share varies by habitat.** Marker reads are 0.087 archaeal on R2_C_D2 but 0.62–0.97 in R1/R2 waters (critic-computed). The "21% archaeal greedy mass" finding from a sediment will not generalise; repeat greedy_vs_fold on a water sample.
6. **Would their method even run well here?**
   - 2×151 reads fit k=119.
   - Our 6–12 Gbp samples land in their 28–95 GB RAM slots (FM-class), and a 9–12-library joint graph in their 185 GB class (poplar).
   - Marker HMMs and production flags must be supplied or guessed.
   - Their documented low-coverage assembly deficit (Hakuba 16 vs 30 Mb) and extreme-environment losses point against them on R2A/SF2 sediments (60–91% unassembled).
   - Their eukaryote cap (45 Mb) cannot hold *Dunaliella* (~340 Mb) [DK].
   - A head-to-head would take a security review plus a poplar run. I would not do it before R1 and R3.
7. **Do the poplar-assembled samples' SPAdes graphs exist on /scratch1?** This decides whether R6 can go cohort-wide; checking needs ssh to poplar.
8. **Do salterns sites share species?** R7's gate 0 answers it from existing tables.
9. **Policy decisions that gate several items:**
   - Self-annotated (RAST) genomes in GEMs: R10, and the novel DB.
   - Cross-sample and co-assembly credit: R2, R3.
   - Pooling greedy genomes before calibration: R1.
## 7. Verification notes (main session, Fri 2026-12-11 ~6:15 PM CST)

The workflow had 16 agents: 5 readers, 3 advocates, 3 verifiers, 1 recommender, 2 critics, a completeness critic and the writer. Of 52 claims, 12 were confirmed, 40 weakened (several sub-points refuted; section 4), 0 refuted outright.

I re-checked these against primary sources:
- Their benchmark tables (`docs/benchmarks.md` lines 25–66 and 105–126): all numbers quoted in sections 1 and 3 match.
- Planted gate (`validation/planted/work/gate/gate.tsv`, 240 rows):
  - dose >0.05: 34 of 173 have CheckM2 contamination ≤5 with GUNC pass (22 same-genus, 12 same-family);
  - dose ≥0.2: KEEP passes for 28/43 same-genus and 17/29 same-family, and 0/40 different-phylum.
- Co-assembly-only species: 212 of 585 (`salterns/reassembly_2026/comparison_rollout/README.md`, section 2b).
- R2_C_D2 pool manifest: 16 of 33 KEEP MAGs have no references (step-1 abstention).
- No-hit composition: 9,273,390 of 9,302,420 no-hit fragments are read pairs (99.7%).
- SPAdes mode: per-sample assemblies ran in default mode by design.

Corrections made to the agents' text after review:
- "Wins only on two CAMI panels" was wrong. They also win D6331 and the held-out nondev_ncbi20_s2 (`benchmarks.md:19-23,44-49`).
- Monkey-gut HQ trails metaSPAdes + best binner (28 vs 30).
- "Cannot reach our biggest gap" was an inference from the 99.7% read-pair share, not a measurement. It is now stated as unmeasured (section 6, item 0).
- The SPAdes mode is a deliberate default.
- R4 lives in main's cluster_pool.py. Numbers marked "critic-computed, unreviewed" (R2's 94% / 938,613 pairs, the archaeal shares) were not re-checked.
