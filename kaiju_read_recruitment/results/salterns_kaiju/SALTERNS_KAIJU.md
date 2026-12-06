# Salterns: UniRef90 Kaiju on every read pair, split by what the nucleotide campaign did with it

Andrew asked on 2026-12-04 for Kaiju on all salterns reads. It ran on poplar from 10:51 AM CST on Fri 2026-12-04 to
3:21 PM CST on Sat 2026-12-05:
- Kaiju 1.10.4 `kaiju-multi`, greedy defaults (`-e 3 -s 65 -m 11 -E 0.01`, SEG);
- UniRef90 2026_03 database (the same index as NUCLEOTIDE_LCA.md §10);
- 16 threads, `nice 10`, in batches of 4 samples;
- input: all `map_1/map_2.fq.gz` pairs of the 39 samples, i.e. the reads the unassembled campaign uses;
- total: 1,042,076,444 pairs.

`kaiju2table` (phylum, family, genus, species) ran per sample from 4:48 to 4:59 PM CST on 12-05.
The analysis ran on FM: `scripts/salterns_kaiju_profile.py join` and then `report`.

**Joining to the campaign.** Each Kaiju pair is joined on `read_id` to the campaign's `<S>.final.parquet`
(unassembled_campaign/README.md) and put in exactly one class:

| class | meaning |
|---|---|
| assembled | pair maps to the sample's own assembly (pass 0), so it is not in the cascade |
| nt_leaf | unassembled; the own or dataset tier placed it on a MAG species leaf |
| nt_above_leaf | unassembled; placed only at genus/family/higher (a MAG hit at 80–95% identity) |
| nt_unclassified | unassembled; no reliable MAG hit |
| **tier-3 input** | nt_above_leaf + nt_unclassified: what the external tier still has to explain |

**Checks.**
- In every sample, the class totals equal the campaign's own `lean.json` counts: raw pairs, cascade pairs and tier-3
  pairs (0 mismatches over 39 samples).
- Every unassembled pair was found in the Kaiju output.
- The script's genus roll-up equals `kaiju2table`'s genus table on all 260,160 sample × genus rows.

## Result 1: the MAGs leave half the pairs unexplained, and Kaiju names under a third of those

Pooled over the 39 samples:

| class | pairs (% of all) | Kaiju classifies | Kaiju reaches species / genus / family / above (% of the class) | domain of Kaiju's calls: Bacteria / Archaea / Eukaryota / Viruses | genus calls in a catalogue genus |
|---|---|---|---|---|---|
| assembled | 482.4 M (46.3%) | 49.2% | 30.6 / 12.2 / 2.6 / 3.9 | 69.5 / 27.5 / 1.7 / 1.1% | 55.5% |
| nt_leaf | 51.6 M (5.0%) | 45.8% | 30.4 / 9.9 / 2.4 / 3.0 | 88.3 / 10.9 / 0.6 / 0.04% | 45.7% |
| nt_above_leaf | 45.1 M (4.3%) | 74.6% | 45.6 / 16.3 / 5.0 / 7.7 | 79.9 / 19.0 / 0.8 / 0.05% | 33.3% |
| nt_unclassified | 462.9 M (44.4%) | 26.0% | 18.9 / 4.2 / 1.2 / 1.6 | 87.4 / 8.0 / 4.0 / 0.5% | 18.4% |
| **tier-3 input** | **508.0 M (48.8%)** | **30.3%** | 21.3 / 5.3 / 1.6 / 2.1 | 85.8 / 10.4 / 3.3 / 0.4% | **21.5%** |
| all pairs | 1,042.1 M | 39.8% | 26.0 / 8.7 / 2.1 / 3.0 | 76.6 / 20.2 / 2.2 / 0.8% | 42.2% |

How to read this table:
- **The campaign's leftover is much larger here than in CAN.** In salterns, 48.8% of pairs reach no MAG species
  leaf after the own and dataset tiers. In CAN nanopore it was 13–21% of reads (§10).
- **Kaiju places 30.3% of the tier-3 input (14.8% of all pairs).** The other 34.0% of all pairs are unknown to both
  the MAGs and UniRef90.
- **Kaiju's reach on these 2×150 bp pairs is limited even where the answer is known.** It classifies only 45.8% of the
  pairs the nucleotide tiers place on a MAG leaf at ≥ 95% identity. Its 26.0% on nt_unclassified pairs is therefore
  about 57% of the reach it shows on reads known to come from catalogue MAGs.
- **Pairs with a distant MAG hit are Kaiju's best class (74.6%).** These are relatives of catalogue MAGs, which
  protein search finds. Report them as clade mass under the MAG's genus or family, as in CAN.
- **The leftover is prokaryotic.** Kaiju's calls on the tier-3 input are 85.8% Bacteria and 10.4% Archaea. Eukaryotes
  (3.3%) matter only in water samples (Result 3). Viruses are 0.4%.

## Result 2: most genus calls in the leftover fall outside the catalogue's named genera, with a large caveat

- In the tier-3 input, 21.5% of Kaiju's genus calls name one of the catalogue's 378 GTDB genera. For nt_leaf pairs the
  figure is 45.7%, against 55.5% for assembled pairs.
- **45.7% is the ceiling that name matching can reach.** nt_leaf pairs come from catalogue MAGs by construction, yet
  fewer than half of their genus calls match a catalogue genus name, for two reasons:
  - 258 of the 378 catalogue genera (68%) are GTDB placeholders with no NCBI name, such as `UBA1234` or `JAAZ01`.
  - 970 of the 1,455 MAGs belong to such genera.
- **Measured against that ceiling,** roughly half of the leftover's genus calls look like catalogue genera. In CAN,
  55–61% of the leftover's genus calls were catalogue genera, even though 103 of that catalogue's 183 genera are
  placeholders too. So the salterns leftover lies further from its catalogue than CAN's does.
- **Leading catalogue genera in the tier-3 input:**
  - *Roseovarius* 2.04 M pairs, *Haloarcula* 1.81 M, *Halanaerobium* 1.31 M, *Marinobacter* 1.23 M;
  - *Halorubrum* 1.02 M, *Fodinibius* 0.98 M, *Ca.* Pelagibacter 0.76 M, *Ilumatobacter* 0.71 M.
- **Leading non-catalogue genera:**
  - Bacteria: *Desulfosarcina* 1.30 M, *Draconibacterium* 0.70 M, *Pontiella* 0.66 M, *Maribellus* 0.65 M,
    *Desulfuromonas* 0.62 M, *Desulfonema* 0.56 M, *Novipirellula* 0.49 M;
  - Archaea: *Halorussus* 0.76 M, *Halorientalis* 0.63 M, *Halobellus* 0.54 M;
  - Eukaryotes: *Ostreococcus* 0.49 M, *Artemia* 0.40 M (brine shrimp), *Skeletonema* 0.36 M.
- **"Not in the catalogue" means not by name.** For example, part of *Desulfosarcina* may sit in GTDB placeholder
  genera of the Desulfosarcinaceae that the catalogue does have. Use the per-sample tables for genus-level work, and
  read the split as a lower bound on catalogue membership.

## Result 3: water and sediment differ

| samples | assembled (% of pairs) | MAG leaf | tier-3 input | Kaiju classifies of tier-3 | catalogue share of tier-3 genus calls | Eukaryota / Archaea in tier-3 calls |
|---|---|---|---|---|---|---|
| all 39 (median, range) | 49.2 (8.5–91.0) | 3.6 (1.0–12.8) | 44.0 (5.9–85.7) | 29.5 (11.8–42.3) | 19.1 (8.8–60.4) | 1.9 / 9.9 |
| water, 13 | 66.6 | 1.5 | 29.9 | 27.1 | 18.3 | 9.4 / 1.3 |
| sediment, 26 | 41.7 | 6.0 | 46.9 | 32.5 | 23.2 | 1.4 / 11.9 |

- **Water samples assemble better and leave less, but their leftover carries the eukaryotes.** Eukaryotes are 29.8% of
  R1_A_H2O's tier-3 calls, 17.1% of SF2_C_H2O's and 15.6% of SF2_B_H2O's: algae and *Artemia*. Prokaryotic
  references in tier 3 cannot explain these.
- **The R2 water samples (A, B, C) are haloarchaeal.** 88–90% of their tier-3 calls are Archaea, and about 60% of the
  genus calls are catalogue genera, the highest share of any sample.
- **The R2A_A, R2A_B and SF2 sediments leave 78–86% of pairs to tier 3.** The R2A_C sediments have the lowest
  catalogue share (8.8–9.4%).
- Per-sample values are in `per_sample.tsv`.

## Consequences

- **The external tier (GTDB r232 + KBDL novel representatives) is where the salterns gain lies.** The unexplained
  mass is half of all pairs, overwhelmingly bacterial and haloarchaeal, and mostly outside the catalogue's named
  genera.
- **UniRef90 Kaiju is a coarse profiler here, not a recruiter.**
  - It names 30% of the leftover, and only at genus/family level in practice. Per-pair species calls go to the
    nearest relative (§3).
  - It misses more than half of even the MAG-explained pairs at 150 bp.
- **About 34% of all salterns pairs are unexplained by both methods.** Only the external nucleotide tier, or new
  assemblies, can say what these are.

## Files

| file | what |
|---|---|
| `run_salterns_kaiju.sh`, `kaiju_run.status` (copy of poplar's `status.log`) | Kaiju run on poplar (`/scratch1/afreiburger/salterns_kaiju_uniref90`, outputs `out/<S>.kaiju.out.gz`, 4.7 GB) |
| `run_tables.sh`, `tables.status` (copy of poplar's `tables_status.log`) | per-sample `kaiju2table` and per-taxid counts; each sample is checked against its pair count |
| `kaiju2table_phylum_family_genus.tar.gz` | the per-sample phylum, family and genus tables (species tables, 73 MB, and taxid counts stay in `work/salterns_kaiju/tables/` on FM and in `tables/` on poplar) |
| `salterns_kaiju_profile.json` | per sample and pooled, per class: pairs, Kaiju reach, rank reached, domain, catalogue genus/family shares; top genera (all, tier-3 input, nt_unclassified; in and out of the catalogue); the `kaiju2table` cross-check |
| `per_sample.tsv` | one row per sample: class shares, Kaiju reach of the tier-3 input, domains, catalogue shares |
| `../../scripts/salterns_kaiju_profile.py` | `join` (Kaiju × `final.parquet` → per-class taxid counts, `work/salterns_kaiju/joined/`, 10 s and 3.6 GB per sample) and `report` |

Reproduce on FM (about 8 min, after copying `out/` from poplar):
```bash
K=~/Documents/prFBA/kaiju_read_recruitment; W=$K/work/salterns_kaiju
~/Documents/py_venv/bin/python $K/scripts/salterns_kaiju_profile.py join --kaiju-dir $W/out \
  --runs-dir ~/Documents/unassembled_nt_lca/salterns/runs --out-dir $W/joined
~/Documents/py_venv/bin/python $K/scripts/salterns_kaiju_profile.py report --joined-dir $W/joined \
  --taxonomy $K/work/uniref90_survey/taxonomy --lineages ~/Documents/unassembled_nt_lca/salterns/meta/lineages.tsv \
  --tables-dir $W/tables --out $W/salterns_kaiju_profile.json
```
