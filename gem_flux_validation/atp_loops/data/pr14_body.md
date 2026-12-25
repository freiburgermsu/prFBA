## Problem

These 14 reactions are reversible in the genome-scale templates, but in growing cells they run one way. Run backwards, 13 of them closed loops that let gapfilled models make ATP from water and protons alone.

We found such loops in 1,840 of 9,996 models, built from BV-BRC genomes with the v7.0 templates plus #11 and gapfilled on glucose minimal medium. In 1,587 of the 1,840, the loop runs one of these 14 backwards. CMP nucleosidase (rxn00362) alone is in 1,017.

The cause was a gapfiller defect: the check that should reject such solutions did not work. cshenry/ModelSEEDpy#110 (merged) fixed it, and cshenry/ModelSEEDpy#116 (open) fixes two smaller bugs that #110 exposed. This PR removes the wrong directions those solutions used. It does not replace the gapfiller fixes.

## Change

In the Archaea, GramNeg and GramPos templates of v5.0, v6.0 and v7.0, each reaction gets `direction` and `GapfillDirection` `>` (from `=`), `lower_bound` 0 and `maxrevflux` 0.0. Nothing else in the templates changes, and the Core templates contain none of these reactions. `validation/apply_gapfill_loop_directions.py` makes the edit, and `--check` verifies it.

| Reaction | Enzyme | Forward (now the only direction) | Database | BiGG models | ATP loops |
|---|---|---|---|---|---|
| rxn00362 | CMP nucleosidase | H2O + CMP -> ribose-5-phosphate + Cytosine | `>` | CMPN 69/69 | 1,017 |
| rxn02154 | deamido-NAD+ pyrophosphatase | H2O + Deamido-NAD -> AMP + 2 H+ + Nicotinate ribonucleotide | `>` | DNADDP 5/7 | 258 |
| rxn05563 | glucose-6-phosphate:phosphate antiport | 2 phosphate + D-glucose-6-phosphate[e] -> 2 phosphate[e] + D-glucose-6-phosphate | `=` | G6Pt6_2 3/3, G6Pt6_2pp 68/68 | 92 |
| rxn00749 | acetaldehyde:PQQ oxidoreductase | H2O + Acetaldehyde + Pyrroloquinoline-quinone -> Acetate + H+ + PQQH2 | `>` | none found | 73 |
| rxn13647 | nitrite reductase (ubiquinol) | 2 H+ + Nitrite + 3 Ubiquinol-8 -> 2 H2O + NH4+ + 3 Ubiquinone-8 | `=` | NTRIR3pp 65/65 | 39 |
| rxn00697 | ADP-glucose pyrophosphatase | H2O + ADPglucose -> AMP + 2 H+ + Glucose-1-phosphate | `>` | ADPGLC 5/5 | 24 |
| rxn08166 | L-aspartate oxidase (ubiquinone) | L-Aspartate + Ubiquinone-8 -> H+ + Iminoaspartate + Ubiquinol-8 | `>` | ASPO3 62/62 | 21 |
| rxn00797 | uridine nucleosidase | H2O + Uridine -> Uracil + D-Ribose | `>` | URIH 69/69 | 20 |
| rxn00007 | trehalase | H2O + TRHL -> 2 D-Glucose | `>` | TREH 74/74, TREHpp 62/62, TREHe 5/5 | 20 |
| rxn13648 | nitrite reductase (menaquinol) | 2 H+ + Nitrite + 3 Menaquinol 8 -> 2 H2O + NH4+ + 3 Menaquinone 8 | `>` | NTRIR4pp 66/66 | 19 |
| rxn00940 | NMN nucleosidase | H2O + Nicotinamide ribonucleotide -> H+ + ribose-5-phosphate + Nicotinamide | `>` | NMNN 69/69 | 14 |
| rxn01375 | ADP-ribose pyrophosphatase | H2O + ADPribose -> AMP + 2 H+ + Ribose 1-phosphate | `>` | none found | 11 |
| rxn00232 | acetyl-adenylate hydrolase | H2O + Acetyl adenylate -> AMP + Acetate + 2 H+ | `>` | none found | 10 |
| rxn00131 | AMP nucleosidase | H2O + AMP -> ribose-5-phosphate + Adenine | `>` | AMPN 74/74 | 0 |

- **Database:** the direction in ModelSEEDDatabase v2.2.0.
- **BiGG models:** models in which the reaction's lower bound is 0, out of all that have it. Where the count is above 60, most are *E. coli* and *Shigella* strains.
- **ATP loops:** leaky models, of 1,840, whose ATP loop runs the reaction backwards. One loop per model was examined, the one with the least total flux. The column adds up to 1,618, not 1,587, because some loops use two of the 14.

## Tests

We rebuilt models from their gene content with and without the 14 edits.

| Rebuilt models | n | Make ATP from nothing | Grow on glucose | Growth change, median (range) | Growth up / down by more than 1% |
|---|---|---|---|---|---|
| Leaky, original gapfiller | 100 | 100 -> 19 | 100 -> 100 | -64.8% (-75% to +2%) | 1 / 85 |
| Healthy, original gapfiller | 60 | 0 -> 2 | 60 -> 60 | 0.0% (-17% to +1%) | 3 / 5 |
| Bacteria, corrected gapfiller | 67 | 0 -> 0 | 67 -> 67 | 0.0% (-21% to +43%) | 3 / 7 |
| Archaea, corrected gapfiller | 30 | 0 -> 0 | 30 -> 30 | 0.0% (-3% to +1%) | 1 / 5 |

- Arrows show the result without and with the 14 edits. Both sides use the v7.0 templates with #11 applied. v5.0 and v6.0 get the same edit but were not tested.
- **Original gapfiller:** the October 2026 fork version our models were built with (freiburgermsu/ModelSEEDpy@c2e31a0), which has the defect. **Corrected gapfiller:** the same version plus the change of cshenry/ModelSEEDpy#110 and prototypes of the two fixes in cshenry/ModelSEEDpy#116.
- **Leaky** and **healthy** are random samples of the models that did and did not make ATP from nothing. **Bacteria** were drawn from the genomes with a full-length 16S gene (one of the 67 is an archaeon). **Archaea** are a random sample of all archaeal models.

What the tests show:
- **With the corrected gapfiller there are no leaks to remove.** All 97 models still grow. Growth can move either way, because the gapfiller picks different reactions.
- **With the original gapfiller, the edits clear 81 of 100 leaky models, but 2 of 60 healthy ones start to leak.** Growth of the leaky models falls because it had been fed by the free ATP.
- **Existing models should be rebuilt, not edited.** Closing the 14 directions in the 1,840 saved models stops the free ATP in 1,566, but only 1,020 of those still grow.

## Please check

`validation/gapfill_loop_directions/README.md` gives the reasons for each direction. The weakest points:
- **rxn05563 (UhpT)** is a reversible exchanger, and efflux has been shown in de-energised cells. Import-only is the modelling convention (71 of 71 BiGG entries).
- **rxn13647 and rxn05563** are reversible in the database.
- **rxn00131** was in no observed loop. It is the same hydrolysis as rxn00362, with AMP instead of CMP.
- **rxn01375** may not be a real bacterial reaction: characterised enzymes release ribose 5-phosphate, not ribose 1-phosphate.

## Not included

I can add the first two groups here if you agree.
- **Close relatives that can close the same loops.**
  - Sugar-phosphate antiporters rxn05554, rxn05562 and rxn08879. Without them, closing rxn05563 is only partly effective: of the 100 leaky models we rebuilt, four had a loop through rxn05563, and two of those switched to rxn05554 or rxn05562.
  - Aspartate oxidases rxn08167 (closed by #11, in v7.0 only), rxn13760, rxn13761, rxn08168 and rxn05227. None was in a loop here.
- **(R)-lactate:cytochrome c oxidoreductase (rxn00146).** With the original gapfiller it carries 5 of the 21 leaks that remain or appear after the edits, including both new ones. No open PR changes it.
- **Reactions that #14 and #15 correct.** They carry 14 of those 21 leaks. Those PRs, like #11, correct them in v7.0 only, so v5.0 and v6.0 keep the errors.

## Merging

- No open PR sets the direction of any of these 14. #13 and #14 change the `reverse_penalty` of four of them, which has no effect once the reverse direction is closed.
- Five of the template files are single-line JSON, so they conflict with every other open PR that edits them. Keep the other version and run `python validation/apply_gapfill_loop_directions.py`.
- The change logs conflict with #16 to #21. Keep both entries.

🤖 Generated with [Claude Code](https://claude.com/claude-code)
