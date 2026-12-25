# 16S classifier benchmark vs prFBA

*prFBA's three depth-100 validation panels run through the leading 16S taxonomy classifiers on one shared reference. Run 2026-12-17 to 12-18 (CST) on FM, TF and poplar.*

## Bottom line

**Self in reference (include mode)**
- prFBA consensus calls the correct genus for 89.4% of keys. No classifier at any tested setting beats that over all regions.
  - Next best: RDP at confidence 0.5 (84.7%) and QIIME 2 classify-sklearn trained on the region (82.4%).
  - The VSEARCH top hit matches it on the mean (89.4%). It is ahead on 2 of the 3 panels (+1.1 and +1.7 points) and behind on the original (−2.9).
- On full-length 16S, prFBA, the VSEARCH top hit and Emu all reach 95–98% at genus.

**Novel organism (exclude 0.987: references at least 98.7% identical, the same genome and the same taxon removed)**
- Over all keys, prFBA is well below the classifiers: genus 35.1%, against 48.6–57.4% for RDP, the region-trained QIIME 2 classifier and VSEARCH.
- Most of that gap comes from how prFBA is tested here, not from prFBA itself:
  - prFBA's fixed 100-hit record is filtered after the search, so 8–41% of keys have nothing left and prFBA abstains.
  - The classifiers instead search the whole masked reference.
- On the keys where prFBA's record keeps at least one hit (common support), prFBA (55.1%):
  - is level with the region-trained QIIME 2 classifier (55.6%);
  - is below only RDP at confidence 0.5 (58.4%, +2.9 to +3.8 points);
  - is above every other classifier.
- At family and above, RDP 0.5 (by 7–11 points) and the region-trained QIIME 2 classifier (by 5–9 points) beat prFBA even on common support.
- When prFBA does call a genus for a novel organism, it is right 70.4% of the time. That is less often than RDP 0.8 (87.5%), SINTAX 0.8 (89.3%) or the region-trained QIIME 2 classifier (84.5%).
  - prFBA's consensus calls a rank whenever one name is the most common among its selected genomes (a plurality with no minimum share). It abstains only on a tie or an empty record.
  - Those classifiers need 70–80% bootstrap or posterior support.
- prFBA over-calls species for novel organisms. For about 80% of keys the true species is masked out, so the right answer is no species call. The table shows how often each method names a species anyway:

  | Method | Species named where the true species is absent, % of all keys, novel-organism mode |
  |---|---|
  | prFBA consensus | 45.5% |
  | prFBA anchor | 66.7% |
  | RDP 0.8 | 20.6% |
  | QIIME 2 VSEARCH consensus | 14.9% |
  | SINTAX 0.8 | 12.4% |

**QIIME 2**
- At its defaults (classify-sklearn trained on full-length references), QIIME 2 is 17–23 genus points below prFBA in include mode.
- Training it on the amplified region, as the QIIME 2 docs recommend, gains 13.6 points. It is then QIIME 2's best arm and is level with prFBA at genus for novel organisms (common support).
- classify-consensus-vsearch is cautious: in include mode it makes no genus call for 24% of keys.

**Validation**
- The three GPU ports and the VSEARCH consensus reimplementation reproduce the official tools:

  | Port | Agreement with the official tool |
  |---|---|
  | QIIME 2 classify-sklearn | 100.00% same call |
  | QIIME 2 classify-consensus-vsearch | 100.00% same call |
  | RDP 2.14 | 99.5–99.9% at genus |
  | SINTAX | 96.6–98.1% at genus (random subsampling) |

- The masked runs equal a classifier retrained without the excluded references.
- The exclusion sets equal prFBA's own self-exclusion on every key.

## What was run

**Panels (from prFBA's three-panel validation, depth 100)**

| Panel | Keys | Source genomes | Unique sequences |
|---|---|---|---|
| original (stratified) | 67,991 | 9,746 | 60,461 |
| kmeans | 74,704 | 9,963 | 62,449 |
| random | 75,328 | 9,987 | 56,426 |

- Each key is one amplicon of one genome in one of 8 regions:
  - FullLength16S;
  - V1-V2, V1-V3, V3-V4, V4, V4-V5 and V4-V5_944R;
  - V7-V9.
- 155,000 distinct sequences in total.
- **Shared reference for every method:** 459,301 BV-BRC 16S sequences of at least 200 bp, each labelled with its representative genome's lineage. That gives 51,548 species leaves and 5,787 genera.
- **prFBA arms:** its d100 validation records, re-scored with the same scorer:
  - consensus (exact-tie, the shipped default);
  - anchor (exact-tie);
  - consensus and anchor on the legacy tree.

**Classifiers**

| Method | Version | Implementation | Modes |
|---|---|---|---|
| RDP naive Bayes, confidence 0.8 and 0.5 | RDP Classifier 2.14 | GPU port; official run as a check | all three |
| QIIME 2 classify-sklearn, confidence 0.7 (q2 default) | QIIME 2 2026.10, scikit-learn 1.7.1 | GPU port; official run as a check | all three |
| same, trained on the region (q2 extract-reads with each region's primers) | QIIME 2 2026.10 | GPU port, one model per region | all three |
| SINTAX, cutoff 0.8 and 0.5 | vsearch 2.33.0 | GPU port; official run as a check | all three |
| QIIME 2 classify-consensus-vsearch (top 10 hits, consensus 0.51) and the VSEARCH top hit | QIIME 2 2026.10, vsearch 2.33.0 | vsearch on CPU; masking emulated (below) | all three |
| IDTAXA, threshold 60 and 50 | DECIPHER 3.6.0 (R 4.5.3) | official | include |
| Kraken 2, confidence 0 | 2.17.2 | official | include |
| Emu (full-length keys only) | 3.6.2 (minimap2 2.31) | official, two ways (below) | include |

**Modes**
- **include:** the key's own genome is in the reference.
- **exclude_0.995 and exclude_0.987 (novel organism):** each key gets an exclusion set E, the references that are any of:
  - at least tau identical to the key (prFBA identity for references in its record, exact vsearch identity elsewhere);
  - from the same genome;
  - from the same taxon.
- For every method that can be retrained, E is masked from the whole reference for each key separately. That is the same rule prFBA applies to its record.

**Metrics**
- **Population accuracy:** correct calls ÷ all keys with a defined truth.
- **Accuracy when called:** correct calls ÷ calls made.
- **Outcome shares:** correct, misclassified, over-classified, no call.
- Results are panel means, with min–max over the panels.
- Paired differences against prFBA consensus come with a 95% CI from a bootstrap over source genomes (2,000 replicates).
- **Common support:** keys whose prFBA masked record keeps at least one hit.

## Results

### Genus

Population accuracy, % (mean over panels, min–max). "When called" is accuracy when called.

| Method | include | include, when called | exclude 0.987, all keys | exclude 0.987, common support | exclude 0.987, when called |
|---|---|---|---|---|---|
| **prFBA consensus (shipped)** | **89.4** (86.1–93.9) | 96.4 | **35.1** (26.9–45.3) | **55.1** | 70.4 |
| prFBA anchor | 85.9 (82.9–90.2) | 89.5 | 33.9 (25.9–43.8) | 53.2 | 66.2 |
| RDP, conf 0.8 | 79.5 (75.2–84.8) | 93.0 | 48.6 (45.6–50.3) | 49.9 | 87.5 |
| RDP, conf 0.5 | 84.7 (81.3–89.1) | 90.6 | 57.4 (54.0–59.1) | 58.4 | 78.2 |
| QIIME 2 classify-sklearn (default) | 68.8 (63.2–76.4) | 83.3 | 44.4 (41.6–46.0) | 44.3 | 68.8 |
| QIIME 2 classify-sklearn, region-trained | 82.4 (78.1–89.1) | 95.4 | 56.8 (52.3–60.0) | 55.6 | 84.5 |
| SINTAX, cutoff 0.8 | 66.0 (59.4–74.4) | 92.4 | 28.5 (27.8–29.5) | 31.1 | 89.3 |
| SINTAX, cutoff 0.5 | 79.1 (75.2–83.7) | 88.4 | 49.6 (44.7–52.5) | 48.7 | 81.3 |
| QIIME 2 classify-consensus-vsearch | 70.6 (55.5–79.0) | 92.9 | 49.6 (39.1–55.5)† | 46.1† | 78.2† |
| VSEARCH top hit | 89.4 (87.8–91.1) | 93.2 | 54.4 (49.2–57.1)† | 53.3† | 64.9† |
| IDTAXA, threshold 60 | 66.3 (58.2–78.6) | 98.9 | include only | | |
| IDTAXA, threshold 50 | 72.5 (65.5–83.4) | 98.3 | include only | | |
| Kraken 2 | 50.7 (39.1–67.8) | 99.8 | include only | | |

† Masked VSEARCH is an emulation. In include mode it reads 3.0 points high for the consensus and 1.9 points high for the top hit (see Validation).

![Genus population accuracy](../classifier_benchmark/results/figures/pop_acc_genus.png)

**Include mode**
- prFBA consensus beats every classifier except the VSEARCH top hit at genus, on every panel:

  | Classifier | Classifier minus prFBA consensus, genus points (original / kmeans / random) |
  |---|---|
  | RDP 0.5 | −4.9 / −4.5 / −4.8 |
  | QIIME 2 region-trained | −4.8 / −8.4 / −8.0 |
  | SINTAX 0.5 | −10.2 / −10.0 / −10.9 |

  All of these CIs exclude 0.
- The VSEARCH top hit, minus prFBA consensus: −2.9 / +1.1 / +1.7. All three CIs exclude 0, so it is behind on the original panel and ahead on kmeans and random.
- The QIIME 2 VSEARCH consensus makes no genus call for 24% of keys. Its 10 hits at 80% identity or more often span several genera; the top hit alone is right 89.4% of the time.
- IDTAXA is the most cautious classifier with a threshold. It is right on 98–99% of its genus calls but declines to call a genus for 26% (threshold 50) to 33% (threshold 60) of keys. prFBA consensus leads it by 10.5–27.9 genus points.
- Kraken 2 is almost never wrong when it calls (99.8%), but it calls a genus for only half the keys. For short amplicons, the k-mer lowest common ancestor stops above genus.
- By region, prFBA's lead is smallest on full-length and largest on short V4:

  | Region | prFBA | VSEARCH top hit | RDP 0.5 | QIIME 2 region-trained | SINTAX 0.5 | IDTAXA 50 |
  |---|---|---|---|---|---|---|
  | Full-length 16S | 97.4 | 97.6 | 89.2 | 87.4 | 93.6 | 91.6 |
  | V4 | 84.4 | 79.8 | 80.0 | 72.8 | 69.0 | 61.0 |

**Novel organism (exclude 0.987; exclude 0.995 orders the methods the same way)**
- **All keys:** prFBA trails RDP 0.5, the region-trained QIIME 2 classifier, VSEARCH, SINTAX 0.5 and RDP 0.8. The gap is widest on the panels where prFBA's record is emptied most often:

  | Panel | Records emptied at 0.987 | Records emptied at 0.995 |
  |---|---|---|
  | original | 8.2% | 4.8% |
  | kmeans | 29.3% | 22.1% |
  | random | 40.6% | 32.4% |

  - The classifiers barely move between all keys and common support (by at most 3.5 points).
  - prFBA moves 20 points.
  - The original panel, with the fewest emptied records, gives the cleanest all-keys comparison. There prFBA consensus is below RDP 0.5 by 8.8 points and level with RDP 0.8 (+0.3, CI includes 0).
- **Common support,** classifier minus prFBA consensus, genus points (original / kmeans / random):

  | Method | Genus | Family |
  |---|---|---|
  | RDP 0.5 | +3.2 / +3.8 / +2.9 | +9.3 / +9.4 / +7.3 |
  | QIIME 2 region-trained | +1.6 / +0.4 / −0.4 (last two n.s.) | +6.2 / +6.0 / +4.8 |
  | RDP 0.8 | −4.8 / −4.9 / −5.9 | +2.6 / +3.3 / +1.8 |
  | VSEARCH top hit† | −1.4 / −1.6 / −2.3 | −1.6 / −2.1 / −2.9 |
  | SINTAX 0.5 | −6.1 / −6.3 / −6.7 | −3.9 / −3.7 / −4.1 |
  | QIIME 2 VSEARCH consensus† | −12.7 / −7.0 / −7.3 | −3.0 / 0.0 / −0.7 |
  | QIIME 2 classify-sklearn (default) | −8.7 / −11.1 / −12.4 | −6.7 / −6.2 / −8.0 |

- **Precision:** prFBA misclassifies the genus of 12.4% of novel-organism keys. RDP 0.8 misclassifies 5.9% and the region-trained QIIME 2 classifier 8.8%. Classifiers with a confidence threshold trade calls for precision. prFBA's plurality consensus does not.
- Even common support is not fully like-for-like: prFBA works from a thinned record, while the classifiers see every remaining reference. Only re-running prFBA's own search against each key's masked reference would remove that asymmetry; it was not done here.

### Species

| Method | include | include, when called | exclude 0.987: species named where the true species is absent (% of all keys) | exclude 0.987: correct call or correct no-call |
|---|---|---|---|---|
| prFBA consensus (shipped) | 58.6 (53.0–66.4) | 97.8 | 45.5 | 34.8 |
| prFBA anchor | 70.6 (65.8–77.6) | 71.4 | 66.7 | 13.7 |
| RDP, conf 0.8 | 36.8 (25.4–53.0) | 60.4 | 20.6 | 59.6 |
| RDP, conf 0.5 | 43.5 (31.4–60.7) | 52.0 | 44.0 | 36.4 |
| QIIME 2 classify-sklearn (default) | 25.9 (14.8–43.5) | 45.1 | 32.3 | 47.9 |
| QIIME 2 classify-sklearn, region-trained | 38.5 (24.7–60.3) | 71.4 | 31.4 | 49.8 |
| SINTAX, cutoff 0.8 | 47.5 (42.7–52.9) | 77.8 | 12.4 | 68.0 |
| SINTAX, cutoff 0.5 | 61.1 (57.7–64.5) | 70.5 | 34.0 | 47.6 |
| QIIME 2 classify-consensus-vsearch | 28.6 (7.0–40.1) | 67.8 | 14.9† | 65.7† |
| VSEARCH top hit | 75.4 (72.9–76.9) | 76.1 | 78.2† | 3.8† |
| IDTAXA, threshold 60 | 40.7 (32.6–51.9) | 98.5 | include only | |
| IDTAXA, threshold 50 | 46.7 (37.9–58.9) | 95.9 | include only | |
| Kraken 2 | 43.2 (36.5–53.0) | 98.6 | include only | |

**Include mode**
- prFBA consensus (97.8%), Kraken 2 (98.6%) and IDTAXA (95.9–98.5%) are the most precise species callers when they call. All three abstain often: prFBA on 40% of keys, Kraken 2 on 56%, IDTAXA on 51–59%.
- prFBA anchor (70.6%) and the VSEARCH top hit (75.4%) find the most species.

**Exclude modes**
- The same-taxon rule removes the true species for about 80% of keys, so population accuracy is about 1% for every method and says nothing.
- What matters is whether a method declines to name a species:
  - SINTAX 0.8, the QIIME 2 VSEARCH consensus and RDP 0.8 decline most often.
  - prFBA consensus names a species that cannot be right for 45.5% of keys, prFBA anchor for 66.7% and the VSEARCH top hit for 78.2%.

### Full-length 16S and Emu (include, full-length keys only)

| Method | Genus | Species |
|---|---|---|
| prFBA consensus | 97.4 | 93.5 |
| prFBA anchor | 97.5 | 94.4 |
| VSEARCH top hit | 97.6 | 94.0 |
| Emu, each sequence as its own sample | 95.5 | 93.4 |
| SINTAX 0.5 | 93.6 | 77.5 |
| IDTAXA, threshold 50 | 91.6 | 69.4 |
| RDP 0.5 | 89.2 | 53.0 |
| QIIME 2 classify-sklearn | 87.4 | 46.0 |
| Kraken 2 | 76.1 | 66.5 |

- Emu is an abundance estimator for long-read samples. Run on the whole panel as one "sample", it reaches only 18.9% at genus: its EM step and low-abundance cut-off favour the abundant taxa. That use is shown in the tables but left out of the headline.

## QIIME 2 classifiers vs prFBA

| QIIME 2 method, minus prFBA consensus (genus points, original / kmeans / random) | include | exclude 0.987, all keys | exclude 0.987, common support |
|---|---|---|---|
| classify-sklearn, default (full-length training) | −17.5 / −21.4 / −22.9 | −3.7 / +12.5 / +19.1 | −8.7 / −11.1 / −12.4 |
| classify-sklearn, region-trained | −4.8 / −8.4 / −8.0 | +7.0 / +25.2 / +33.1 | +1.6 / +0.4 (n.s.) / −0.4 (n.s.) |
| classify-consensus-vsearch | −38.4 / −9.3 / −8.9 | −6.2 / +21.2 / +28.6 † | −12.7 / −7.0 / −7.3 † |

Every difference has a CI excluding 0, except the two marked n.s.

- **Ports:** both QIIME 2 runs were reproduced on the shared reference and checked against official QIIME 2 2026.10 on TF.
  - classify-sklearn: 100.00% same call, apart from 1 key at genus.
  - classify-consensus-vsearch: 100.00% same call.
- **Region training matters most for short amplicons.** Genus, include mode:

  | Region | Full-length training | Region training |
  |---|---|---|
  | V4 | 58.1 | 72.8 |
  | V1-V2 | 67.1 | 85.6 |
  | Full-length | 87.4 | 87.4 (same model) |

  - extract-reads keeps only 55–66% of the references per region (252,966–303,255 of 459,301). The rest lack primer sites or the region.
- **The default classifier is over-confident on short regions.** In include mode it misclassifies the genus of 13.7% of keys, against 4.0% for the region-trained one.
- **Against prFBA:** in include mode prFBA beats every QIIME 2 arm at every rank. For novel organisms on common support:
  - the region-trained classifier is level with prFBA at genus and ahead by 5–9 points from family up to phylum;
  - the default classifier and the VSEARCH consensus stay below prFBA at genus.
- **Out of design:** QIIME 2's pre-trained SILVA and Greengenes2 classifiers use another reference and taxonomy, so they cannot be scored against these labels.

## Validation

| Check | Result |
|---|---|
| RDP port vs RDP 2.14 official (include, same call per rank, 3 panels) | genus 99.5–99.9%, species 98.1–99.7%, higher ranks ≥99.7% |
| SINTAX port vs `vsearch --sintax` official | genus 96.6–98.1%, species 93.5–96.7%. SINTAX draws random subsamples, so calls near the cutoff differ. Accuracy differs by ≤0.5 points |
| q2 classify-sklearn port vs official | 100.00% at every rank (1 kmeans key differs at genus) |
| q2 classify-consensus-vsearch (this run) vs official | 100.00% at every rank |
| Masked runs vs a classifier retrained without E (CPU, keys whose call masking changed) | RDP, SINTAX, q2 NB: 12/12 keys same call each, confidence difference 0. Region-trained q2 NB: 13/13 (all 8 regions, \|E\| 1–25,020), difference 0 |
| Exclusion sets vs prFBA's own self-exclusion | removed record hits equal on 100% of keys; the same records emptied (all 3 panels, both tau) |
| Boundary pairs (printed identity equal to tau) re-aligned exactly | 9,105,657 pairs, 0 disagreements with the printed value |
| Exclusion-search recall (canary: prFBA record hits at ≥ tau that vsearch missed) | keys with a miss: 3.9–5.3% at 0.987, 0.6–1.0% at 0.995. Dropping them moves no result by more than 2 points |
| Masked VSEARCH emulation with E empty vs the real include run | genus 73.6 vs 70.6 (consensus), 91.3 vs 89.4 (top hit). Same genus node for 87.6% of 3,000 test keys |
| Masked VSEARCH vs a brute-force deep search (300 keys with small E) | same genus consensus 92.3% (0.987) and 94.0% (0.995). Same top-hit genus 93.7% and 95.3% |

## Deviations, caveats and data quality

- **VSEARCH and QIIME 2 VSEARCH use `--strand plus`** (q2's default is both).
  - Queries and references are all in rRNA orientation.
  - On this reference, the minus strand only adds references with long N runs. vsearch scores N as a match: in a 40-query test, all 241 minus-strand hits were such references and 25 calls changed.
- **Masked VSEARCH is emulated.** A per-key database would mean 310,000 vsearch runs against the full reference. Instead:
  - the hit list is the 10 most identical references outside E with identity ≥0.8 and query coverage ≥0.8;
  - it is built from the exclusion search's candidates, re-aligned exactly;
  - keys short of 10 hits get the next 64+ references ranked by shared 8-mers on the GPU, also re-aligned exactly.

  QIIME 2 itself takes the first 10 accepts in vsearch's k-mer order. The include-mode check above measures the difference: the emulation reads 2–3 points high. Within the method, compare exclude rows with the emulated include, not with the official include.
- **IDTAXA, Kraken 2 and Emu run in include mode only.** Masking them would need a separate database build for every key.
- **IDTAXA** ran once at threshold 0 (`strand = "top"`) and was cut at 60 and 50 afterwards. This gives the same calls as its threshold argument, because its confidence never rises from one rank to the next.
- **Kraken 2** is built for shotgun reads, and **Emu** for long-read samples; scoring them per sequence is outside their design.
  - Emu was run two ways: the panel as one sample, and each sequence as its own sample.
- **Exclude asymmetry:** prFBA filters its existing 100-hit record, while the classifiers search the whole masked reference (see the novel-organism results). The all-keys figures understate what prFBA would do on a truly novel organism.
- **Region-trained classifier:** references the primers do not amplify are dropped from the model. Any leaf left without a reference cannot be called, as in a real region-trained model.
- **QIIME 2 2026.10:**
  - the amplicon distribution is now named rachis;
  - extract-reads requires `--o-read-extraction-stats`;
  - extract-reads was run at its 2026.10 default identity.
- **Data quality:**
  - 3,399 references hold a run of 20 or more N. VSEARCH runs without them ("noN" rows in the full tables) give the same results.
  - One panel query is almost all N.

## Compute: where each step ran

| Step | Host | GPU or CPU | Why |
|---|---|---|---|
| RDP, SINTAX and q2 NB ports (include and masked), q2 NB region-trained | poplar, 1 H100 | GPU | Per-key masking is a per-key retrain. On the GPU it is a subtraction of E's counts per key, over about 650,000 key-modes. poplar allowed GPU jobs only (Bakta exception) |
| Official RDP, SINTAX, QIIME 2 (fit, classify, consensus-vsearch, extract-reads), IDTAXA, Kraken 2, Emu, VSEARCH include search | TF | CPU | These tools have no GPU path. TF has fast cores, and each job fits its RAM |
| Exclusion search (vsearch ≥95.5%, 274 M hits), boundary re-alignment, exclusion sets | FM | CPU | vsearch has no GPU path; the data are on FM |
| Masked VSEARCH: exact re-alignment (48 M pairs) | FM | CPU | vsearch alignments |
| Masked VSEARCH: fallback ranking (64,260 sequences against 459,301 references by shared 8-mers) | FM, RTX 5070 Ti | GPU | Sparse matrix product: 8 min, against about 20× longer for a vsearch fallback on CPU |
| Region feature hashing, masking checks, scoring and bootstrap | FM | CPU | scikit-learn and numpy, small |

## Files

- **Scripts:** `prFBA/classifier_benchmark/scripts/`
  - `score_all.py`, `make_report.py`;
  - `gpu_classify.py`, `vsearch_masked.py`, `build_exclusion.py`;
  - the `check_*.py` validators;
  - `tf/` and `poplar/` hold the launchers for those hosts.
- **Full tables:** `prFBA/classifier_benchmark/results/tables/report_tables.md`. Every rank, region, outcome share, subset and paired CI.
- **Raw scores:** `results/counts.csv` and `results/paired.csv`.
- **Predictions:**
  - `out_gpu/` (ports);
  - `out_vsearch/` (VSEARCH, real include plus masked emulation);
  - `out_official/` (official tools).
