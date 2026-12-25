Follow-up to #22, and built on its branch: **please merge #22 first.** Until then the diff below also shows #22's commit.

## Problem

- **Eight close relatives of #22's reactions stayed reversible.** Run backwards, each can close an ATP-generating loop by itself.
- **Four reactions take electrons from cytochrome c when they run backwards,** 86 to 760 kJ/mol uphill, and gapfilled models use them. Of 9,995 models built with the corrected gapfiller (cshenry/ModelSEEDpy#110 and #116) but without #22, on glucose:

| Reaction | Backwards it makes | Models that run it backwards | With a gene (for the oxidation) |
|---|---|---|---|
| rxn48586 | tetrathionate from sulfate | 2,068 | 0 |
| rxn48583 | thiosulfate from sulfate | 301 | 293 |
| rxn00146 | D-lactate from pyruvate | 129 | 115 |
| rxn00145 | L-lactate from pyruvate | 80 | 57 |

Each of the four can close an ATP-generating loop too. The two sulfur reactions need to go together: with rxn48586 (and rxn00145) closed but rxn48583 left open, 81 of 100 rebuilt models ran rxn48583 backwards, against 0 before.

**#14 needs rxn00145 closed:** #14 corrects the cytochrome c count of rxn14414, and with that count rxn00145 backwards, rxn08793, rxn14414 and the ATP synthase make ATP from nothing.

## Change

Twelve reactions become forward-only in the nine non-core templates (v5.0, v6.0, v7.0). Same fields as #22: `direction` and `GapfillDirection` `>` (from `=`), `lower_bound` 0, `maxrevflux` 0.0. Open pull request #11 has the same edit for rxn08167, in v7.0 only.

| Reaction | Enzyme | Forward (now the only direction) | Database | BiGG models | ATP loops | Corrected models with it | Run it backwards |
|---|---|---|---|---|---|---|---|
| rxn00146 | D-lactate dehydrogenase (cytochrome c) | 2 Cytochrome c3+ + D-Lactate -> Pyruvate + 2 H+ + 2 Cytochrome c2+ | `?` | D_LACDm 2/2, D_LACDcm 1/1, D_LACDHm 1/1, HMR_3859 1/1 | 20 | 1,065 | 129 |
| rxn00145 | L-lactate dehydrogenase (cytochrome c) | 2 Cytochrome c3+ + L-Lactate -> Pyruvate + 2 H+ + 2 Cytochrome c2+ | `?` | L_LACDcm 3/3, L_LACD 2/2, L_LACDm 1/1, L_LACD2cm 1/1, LLDH_ferr_m 1/1, LLDH_ferr_x 1/1 | 14 | 1,953 | 80 |
| rxn48583 | thiosulfate oxidation (cytochrome c) | 5 H2O + H2S2O3 + 4 Cytochrome c3+ -> 2 Sulfate + H+ + 10 H+[e] + 4 Cytochrome c2+ | `?` | none found | 1 | 594 | 301 |
| rxn48586 | tetrathionate oxidation (cytochrome c) | 10 H2O + Tetrathionate + 7 Cytochrome c3+ -> 4 Sulfate + 20 H+[e] + 7 Cytochrome c2+ | `?` | none found | 0 | 2,068 | 2,068 |
| rxn05554 | fructose-6-phosphate:phosphate antiport | 2 phosphate + D-fructose-6-phosphate[e] -> 2 phosphate[e] + D-fructose-6-phosphate | `=` | F6Pt6_2 2/2, F6Pt6_2pp 67/67 | 0 | 0 | 0 |
| rxn05562 | glucose-1-phosphate:phosphate antiport | 2 phosphate + Glucose-1-phosphate[e] -> 2 phosphate[e] + Glucose-1-phosphate | `=` | G1Pt6_2 1/1 | 0 | 0 | 0 |
| rxn08879 | mannose-6-phosphate:phosphate antiport | 2 phosphate + D-mannose-6-phosphate[e] -> 2 phosphate[e] + D-mannose-6-phosphate | `=` | MAN6Pt6_2 2/2, MAN6Pt6_2pp 68/68 | 0 | 33 | 0 |
| rxn08167 | L-aspartate oxidase (menaquinone-8) | L-Aspartate + Menaquinone 8 -> H+ + Iminoaspartate + Menaquinol 8 | `>` | ASPO4 61/61, ASPO4_1 1/1 | 0 | 2 | 0 |
| rxn13760 | L-aspartate oxidase (menaquinone-7) | L-Aspartate + Menaquinone 7 -> H+ + Iminoaspartate + Menaquinol 7 | `?` | none found | 0 | 0 | 0 |
| rxn13761 | L-aspartate oxidase (methylmenaquinone-7) | L-Aspartate + methylmenaquinone 7 -> H+ + Iminoaspartate + methymenaquinol 7 | `?` | none found | 0 | 0 | 0 |
| rxn08168 | L-aspartate oxidase (fumarate) | L-Aspartate + Fumarate -> Succinate + H+ + Iminoaspartate | `?` | ASPO5 67/67, ASPO5_1 1/1 | 0 | 1,186 | 9 |
| rxn05227 | L-aspartate oxidase (FAD) | FAD + L-Aspartate -> FADH2 + Iminoaspartate | `?` | ASPOcm 1/1, ASPOcm_1 1/1 | 0 | 55 | 0 |

- **Database:** the direction in ModelSEEDDatabase v2.2.0; `?` means it gives none.
- **BiGG models:** models in which the reaction's lower bound is 0, out of all that have it, per BiGG identifier (identifiers with the same equation;
  protons may differ). Most are *E. coli* and *Shigella* strains. The entries for D-lactate, for aspartate oxidase with FAD and most of
  those for L-lactate are from eukaryotes.
- **ATP loops:** of the 1,840 leaky models described in #22, those whose ATP loop runs the reaction backwards. All were built with #11, which
  already closes rxn08167.
- **Corrected models with it / run it backwards:** of 9,995 models built from BV-BRC genomes with the corrected gapfiller on the v7.0 templates with
  #11 but without #22. None of them makes ATP from nothing; "backwards" is in the minimal-flux solution on glucose.
  Together, 2,432 of them run rxn00145, rxn48583 or rxn48586 backwards.

## Tests

**rxn00145, rxn48583 and rxn48586:** v7.0 templates with all open pull requests here (#9, #11 to #22) and the other nine, without and with the three.

| Rebuilt models | n | Run one of the three backwards on glucose | Make ATP from nothing | Grow on glucose | Glucose growth, median change (range) | Complete-medium growth, median change (range) |
|---|---|---|---|---|---|---|
| Random models that ran rxn48586 backwards | 100 | 33 -> 0 | 0 -> 0 | 100 -> 100 | 0.0% (-27% to +46%) | 0.0% (-75% to +46%) |
| Random sample: 200 of all models, 60 more archaea | 260 | 32 -> 0 | 0 -> 0 | 260 -> 260 | 0.0% (-72% to +21%) | 0.0% (-80% to +15%) |

**The other nine:** v7.0 templates with #11 and #22, without and with the nine.

| Rebuilt models | n | Make ATP from nothing | Grow on glucose | Glucose growth, median change (range) | Complete-medium growth, median change (range) |
|---|---|---|---|---|---|
| Corrected gapfiller: all 97 models that depended on the nine | 97 | 0 -> 0 | 97 -> 97 | 0.0% (-34% to +17%) | -3.5% (-33% to +18%) |
| Corrected gapfiller: 40 random of the 189 that only grew slower without them | 40 | 0 -> 0 | 40 -> 40 | 0.0% (-2% to +1%) | -0.6% (-42% to +21%) |
| Corrected gapfiller: 60 random others | 60 | 0 -> 0 | 60 -> 60 | 0.0% (-1% to +11%) | 0.0% (-18% to +19%) |
| Corrected gapfiller: bacteria of #22 | 67 | 0 -> 0 | 67 -> 67 | 0.0% (-2% to +1%) | 0.0% (-3% to +11%) |
| Corrected gapfiller: archaea of #22 | 30 | 0 -> 0 | 30 -> 30 | 0.0% (-3% to 0.0%) | 0.0% (-16% to 0.0%) |
| Original gapfiller: leaky | 100 | 19 -> 15 | 100 -> 100 | 0.0% (-58% to 0.0%) | 0.0% (-45% to +11%) |
| Original gapfiller: healthy | 60 | 2 -> 1 | 60 -> 60 | 0.0% (-58% to +1%) | 0.0% (-18% to +3%) |

- **With the corrected gapfiller, all 357 and all 294 rebuilds grow, and none makes ATP from nothing.**
- **Existing models should be rebuilt, not edited.** Closing the reactions in saved models without a new gapfill stops growth on glucose in all 2,068 that ran rxn48586 backwards, and on at least one medium in 97 because of the nine.
- **Not tested:** v5.0 and v6.0, and #22 plus this change alone. The tests of the three had #14's cytochrome c counts, and all tests include #11.

## Please check

- **Thiosulfate and tetrathionate as the only sulfur source:** 20 and 25 of the 100 models no longer grow on them. 14 of the 20 that lose thiosulfate have a gene for rxn05733 (cysteine from thiosulfate), so some may really use it.
- **Cytochrome c counts:** rxn48583 and rxn48586 have 4 and 7 where the electron balance needs 8 and 14. #14 corrects that in v7.0; this change does not touch stoichiometry. The two belong together.
- **rxn48579 (sulfite reductase, cytochrome c3 type) takes over part of the flux:** 10 of the 100 and 12 of the 260 models use it on glucose with the three closed, against 0 and 6 without, all new ones without a gene for it. With the cytochrome c the templates give it instead of c3, the step is about 210 kJ/mol uphill. The error there is the donor, not the direction, so it is not changed here.
- **rxn48583:** its curated source in ModelSEEDDatabase is written reversible, so the direction rests on energetics (about 380 kJ/mol).
- **The antiporters** (rxn05554, rxn05562, rxn08879) are reversible proteins. Import-only is physiology and modelling convention, as for rxn05563 in #22.
- **Aspartate oxidase:** the direction rests on physiology, not energetics, most of all for rxn05227 (free FAD) and rxn13761 (methylmenaquinone).

## Merging

- **After #22:** clean if #22 lands as a merge commit. After a squash merge this branch needs a rebase first.
- **With other open pull requests:** template files that are a single line (v5.0, and v7.0 GramNeg and GramPos) conflict whenever both sides edit them; #22 has the same problem. Tried with #11 (two files) and #14 (five files): keep their version of the conflicting files and run `validation/apply_gapfill_loop_directions.py` again. The result holds both changes.

Reasons, sources and weaker points: `validation/gapfill_loop_directions/FOLLOW_UP.md`.

🤖 Generated with [Claude Code](https://claude.com/claude-code)
