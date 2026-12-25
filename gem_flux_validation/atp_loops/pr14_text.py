#!/usr/bin/env python
"""Fill the template PR's README, change logs and body from data/pr14_tests.json (run pr14_evidence.py first)."""
import json, os, csv
C = os.path.expanduser("~/Documents/ModelSEEDTemplates-gapfill-loops"); V = f"{C}/validation/gapfill_loop_directions"
T = json.load(open("data/pr14_tests.json")); S, A, L, H, R = T["saved_models"], T["paired_all_gapfiller_fixes"], T["original_gapfiller_leaky"], T["original_gapfiller_healthy"], T["paired_archaea_all_gapfiller_fixes"]
c = lambda x: f"{x:,}"; p = lambda a, b: f"{100 * a / b:.0f}%"
E = list(csv.DictReader(open(f"{V}/evidence.tsv"), delimiter="\t")); LK = [k for k in E[0] if k.startswith("models_whose")][0]; DB = [k for k in E[0] if "Database" in k][0]
tab = "| Reaction | Enzyme | Forward (now the only direction) | Database | BiGG models | ATP loops |\n|---|---|---|---|---|---|\n" + "\n".join(
    f"| {r['reaction']} | {r['name']} | {r['template_equation']} | `{r[DB]}` | {r['BiGG_models_forward_only_of_all_with_it']} | {c(int(r[LK]))} |" for r in E)
tot = sum(int(r[LK]) for r in E); cov = T["loops_with_one_of_14_backwards"]
notes = f"""- **Database:** the direction in ModelSEEDDatabase v2.2.0.
- **BiGG models:** models in which the reaction's lower bound is 0, out of all that have it. Where the count is above 60, most are *E. coli* and *Shigella* strains.
- **ATP loops:** leaky models, of 1,840, whose ATP loop runs the reaction backwards. One loop per model was examined, the one with the least total flux. The column adds up to {c(tot)}, not {c(cov)}, because some loops use two of the 14."""
def sg(x, k):
    v = f"{100 * x:+.{k}f}%"; return v[1:] if float(v[:-1]) == 0 else v
def row(name, d): return f"| {name} | {d['n']} | {d['leak_before']} -> {d['leak_after']} | {d['grow_before']} -> {d['grow_after']} | {sg(d['growth_rel_change_median'], 1)} ({sg(d['growth_rel_change_range'][0], 0)} to {sg(d['growth_rel_change_range'][1], 0)}) | {d['growth_up_1pct']} / {d['growth_down_1pct']} |"
tests = "\n".join(["| Rebuilt models | n | Make ATP from nothing | Grow on glucose | Growth change, median (range) | Growth up / down by more than 1% |", "|---|---|---|---|---|---|",
    row("Leaky, original gapfiller", L), row("Healthy, original gapfiller", H), row("Bacteria, corrected gapfiller", A), row("Archaea, corrected gapfiller", R)])
nl = len(H["new_leaks"]); assert L["leak_after"] + nl == 21 and L["n"] == 100 and nl == 2
clean = A["leak_before"] == A["leak_after"] == R["leak_before"] == R["leak_after"] == 0 and A["grow_after"] == A["n"] and R["grow_after"] == R["n"]; assert clean, (A, R)
NC = A["n"] + R["n"]
defs = f"""- Arrows show the result without and with the 14 edits. Both sides use the v7.0 templates with #11 applied. v5.0 and v6.0 get the same edit but were not tested.
- **Original gapfiller:** the October 2026 fork version our models were built with (freiburgermsu/ModelSEEDpy@c2e31a0), which has the defect. **Corrected gapfiller:** the same version plus the change of cshenry/ModelSEEDpy#110 and prototypes of the two fixes in cshenry/ModelSEEDpy#116.
- **Leaky** and **healthy** are random samples of the models that did and did not make ATP from nothing. **Bacteria** were drawn from the genomes with a full-length 16S gene (one of the 67 is an archaeon). **Archaea** are a random sample of all archaeal models."""
README = f"""# Fourteen reactions restricted to forward: validation

`../apply_gapfill_loop_directions.py` makes 14 reversible reactions forward-only in the Archaea, GramNeg and GramPos templates of
v5.0, v6.0 and v7.0. The Core templates contain none of them. Bare numbers such as #11 are pull requests in this repository.

## Where the problem showed

We built 9,996 metabolic models from 10,000 BV-BRC genomes with ModelSEEDpy and the v7.0 templates (`main` plus #11), gapfilled on
glucose minimal medium. 1,840 of them made ATP from water and protons alone. The cause was a gapfiller defect: the check that should
reject such solutions did not work. cshenry/ModelSEEDpy#110 fixed it. The gapfiller could fall into these loops because the templates
offer reactions in directions that cells do not use. In {c(cov)} of the 1,840 models, the ATP loop runs one of these 14 backwards.

{tab}

{notes}

`evidence.tsv` holds the same table.

## Why forward only

- **N-glycosidases** (rxn00362, rxn00131, rxn00940, rxn00797). Run backwards, they join a base to a sugar without the activated
  sugar (PRPP) that cells pay for. UniProt's entry for PpnN (P0ADR8), the enzyme of rxn00362, lists CMP and AMP among its substrates and
  says: "Cannot catalyze the reverse reactions."
- **Pyrophosphatases and the acyl-adenylate hydrolase** (rxn02154, rxn00697, rxn01375, rxn00232). Run backwards, they rebuild a
  high-energy bond from AMP without spending ATP.
- **Trehalase** (rxn00007). We found reversal only in vitro, at very high glucose. Cells make trehalose with other enzymes.
- **Aldehyde:PQQ oxidoreductase and quinol nitrite reductases** (rxn00749, rxn13647, rxn13648). Run backwards, PQQH2 would reduce acetate,
  or ammonium would reduce a quinone. Both are far uphill. Nitrifiers use ammonia monooxygenase, a separate reaction.
- **Aspartate oxidase with ubiquinone** (rxn08166). The energy gap is small, so the direction rests on physiology: the enzyme oxidises
  aspartate for NAD synthesis. #11 makes the same case for the menaquinone version, rxn08167.
- **Glucose-6-phosphate:phosphate antiporter** (rxn05563, UhpT). See the first point below.

## Weaker points

- **rxn05563 is a modelling convention, not a one-way enzyme.** UhpT is a reversible exchanger, and glucose-6-phosphate efflux through
  it has been shown in de-energised *E. coli*. The loop also depends on how the template writes the phosphate charge. In energised
  cells the transporter imports, and all 71 BiGG entries allow import only.
- **The database lists rxn13647 and rxn05563 as reversible.** For rxn13647, its eQuilibrator energy (+3.4 ± 4.5 kcal/mol) even favours
  the reverse. That conflicts with the redox potentials of nitrite/ammonium (+0.34 V) and ubiquinone (about +0.05 to +0.1 V).
- **rxn00131 was in no observed loop.** It is included because it is the same hydrolysis as rxn00362, with AMP instead of CMP. The
  templates assign it to a separate AMP nucleosidase.
- **rxn02154** is reversible in 2 of 7 BiGG models (iCN718 and Recon3D).
- **rxn01375 may not be a real bacterial reaction.** Characterised enzymes release ribose 5-phosphate, not ribose 1-phosphate. It is
  still the hydrolysis of a pyrophosphate bond, so forward is the right direction.
- **rxn00232, rxn00749 and rxn01375** have no BiGG entry that we could find.

## Tests

**Rebuilding models from their gene content**, with and without the 14 edits, everything else equal:

{tests}

{defs}
- Growth of the leaky models falls because it had been fed by the free ATP. In the other groups it can move either way, because the
  gapfiller picks different reactions.

**Closing the 14 directions in the 1,840 saved models, without rebuilding.** {c(S['atp_zero_after_closing_14'])} ({p(S['atp_zero_after_closing_14'], S['n'])}) stop making ATP from nothing, and {c(S['and_still_grow'])} of
those still grow. The others need a new gapfill, so existing models should be rebuilt, not edited.

## What this change does not do

- **It does not replace the gapfiller fixes.** With the original gapfiller, 21 rebuilt models leak after the edits: 19 of the 100 leaky
  ones still do, and 2 of the 60 healthy ones start to. With the corrected gapfiller, none of the {NC} models tested leaks, with or without
  the edits.
- **Those 21 models use other loops:**
  - 14 run through reactions that #14 or #15 correct in v7.0: maltodextrin glucosidases, GAPN (rxn23850), methanol peroxidase (rxn00427)
    and the ferredoxin count of rxn05939;
  - 5 run through (R)-lactate:cytochrome c oxidoreductase (rxn00146) backwards, including both new ones. No open PR changes it;
  - 2 run through a close relative of rxn05563 (next point).
- **Close relatives of two reactions stay reversible.** Small LPs on the edited GramNeg template show that each of these eight can close
  the same loop as the reaction it resembles.
  - *Sugar-phosphate antiporters* for fructose-6-phosphate (rxn05554), glucose-1-phosphate (rxn05562) and mannose-6-phosphate
    (rxn08879). Four of the 100 leaky models had a loop through rxn05563. After the edit, two of the four made ATP through rxn05554 or
    rxn05562 instead. Closing rxn05563 without them is therefore only partly effective.
  - *Aspartate oxidases* with menaquinone-8 (rxn08167), menaquinone-7 (rxn13760), methylmenaquinone-7 (rxn13761), fumarate (rxn08168) and
    FAD (rxn05227). None was in a loop here. rxn08167 could not be, because #11 had closed it. #11 changes v7.0 only.
- The nitrite reductases with menaquinone-7 (rxn13735) and methylmenaquinone-7 (rxn13734), IMP nucleosidase (rxn00833) and other
  nucleosidases also stay reversible.
"""
open(f"{V}/README.md", "w").write(README)
BODY = f"""## Problem

These 14 reactions are reversible in the genome-scale templates, but in growing cells they run one way. Run backwards, 13 of them closed loops that let gapfilled models make ATP from water and protons alone.

We found such loops in 1,840 of 9,996 models, built from BV-BRC genomes with the v7.0 templates plus #11 and gapfilled on glucose minimal medium. In {c(cov)} of the 1,840, the loop runs one of these 14 backwards. CMP nucleosidase (rxn00362) alone is in 1,017.

The cause was a gapfiller defect: the check that should reject such solutions did not work. cshenry/ModelSEEDpy#110 (merged) fixed it, and cshenry/ModelSEEDpy#116 (open) fixes two smaller bugs that #110 exposed. This PR removes the wrong directions those solutions used. It does not replace the gapfiller fixes.

## Change

In the Archaea, GramNeg and GramPos templates of v5.0, v6.0 and v7.0, each reaction gets `direction` and `GapfillDirection` `>` (from `=`), `lower_bound` 0 and `maxrevflux` 0.0. Nothing else in the templates changes, and the Core templates contain none of these reactions. `validation/apply_gapfill_loop_directions.py` makes the edit, and `--check` verifies it.

{tab}

{notes}

## Tests

We rebuilt models from their gene content with and without the 14 edits.

{tests}

{defs}

What the tests show:
- **With the corrected gapfiller there are no leaks to remove.** All {NC} models still grow. Growth can move either way, because the gapfiller picks different reactions.
- **With the original gapfiller, the edits clear 81 of 100 leaky models, but 2 of 60 healthy ones start to leak.** Growth of the leaky models falls because it had been fed by the free ATP.
- **Existing models should be rebuilt, not edited.** Closing the 14 directions in the 1,840 saved models stops the free ATP in {c(S['atp_zero_after_closing_14'])}, but only {c(S['and_still_grow'])} of those still grow.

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
"""
open("data/pr14_body.md", "w").write(BODY)
r14 = ", ".join(sorted(r["reaction"] for r in E))
def sub(f, old, new):
    s = open(f"{C}/{f}").read()
    if new in s: return
    assert s.count(old) == 1, f; open(f"{C}/{f}", "w").write(s.replace(old, new))
sub("CHANGELOG.md", "## [6.0.0] - 2025-06-18\n", """## [Unreleased]

### Fixed
- Fourteen reactions restricted from reversible to forward in the Archaea, GramNeg and GramPos templates of v5.0, v6.0 and
  v7.0: nine hydrolases (rxn00007, rxn00131, rxn00232, rxn00362, rxn00697, rxn00797, rxn00940, rxn01375, rxn02154), four
  redox reactions (rxn00749, rxn08166, rxn13647, rxn13648) and the glucose-6-phosphate:phosphate antiporter (rxn05563).
  Run backwards, 13 of them closed ATP-generating loops in gapfilled models; rxn00131 is the same chemistry as rxn00362.
  `validation/apply_gapfill_loop_directions.py`; `validation/gapfill_loop_directions/`.

## [6.0.0] - 2025-06-18
""")
for f, n in (("ChangeLogs/GramNegative_CHANGELOG.md", "GramNeg"), ("ChangeLogs/GramPositive_CHANGELOG.md", "GramPos")):
    sub(f, "####v3.0.0 (April 7th 2021)\n", f"####Unreleased\n- {r14} set from '=' to '>' in {n} v5, v6 and v7: run backwards they let gapfilled models make ATP from nothing\n\n####v3.0.0 (April 7th 2021)\n")
print(BODY)
