#!/usr/bin/env python
"""Text of the follow-up (twelve reactions: nine + rxn00145, rxn48583, rxn48586): FOLLOW_UP.md, README pointers and changelogs on the relatives branch, and data/nine_pr_body.md. Numbers are read from the result files."""
import json, os
D = os.path.expanduser("~/Documents/ModelSEEDTemplates-gapfill-relatives/")
T, C, F = json.load(open("data/nine_tests.json")), json.load(open("data/nine_census.json")), json.load(open("data/cytc_routes.json"))
C3, A3, TT, B3 = json.load(open("data/cyt3_census.json")), json.load(open("data/all3_tests.json")), json.load(open("data/tetra_tests.json")), json.load(open("data/all3_biolog.json"))
rows = open("data/nine_rows.md").read().strip(); p = lambda x, d=1: ("%+.*f%%" % (d, 100 * x)) if abs(x) >= 0.5 * 10 ** -(d + 2) else "0.0%"
def row(lab, k, k2=None):
    t = T[k]; g, m = t["glucose"], t["complete"]; assert not t["failed_builds"] and not t["missing"] and g["grow"][0] == g["grow"][1] == t["n"]
    return f"| {lab} | {t['n']} | {t['leak'][0]} -> {t['leak'][1]} | {g['grow'][0]} -> {g['grow'][1]} | {p(g['median'])} ({p(g['range'][0], 0)} to {p(g['range'][1], 0)}) | {p(m['median'])} ({p(m['range'][0], 0)} to {p(m['range'][1], 0)}) |"
tests = "\n".join(["| Rebuilt models | n | Make ATP from nothing | Grow on glucose | Glucose growth, median change (range) | Complete-medium growth, median change (range) |", "|---|---|---|---|---|---|",
    row("Corrected gapfiller: all 97 models that depended on the nine", "split_dependent_14_vs_23"), row("Corrected gapfiller: 40 random of the 189 that only grew slower without them", "split_slower_14_vs_23"), row("Corrected gapfiller: 60 random others", "split_random_14_vs_23"),
    row("Corrected gapfiller: bacteria of #22", "bacteria_corrected"), row("Corrected gapfiller: archaea of #22", "archaea_corrected"), row("Original gapfiller: leaky", "leaky_original_gapfiller"), row("Original gapfiller: healthy", "healthy_original_gapfiller")])
ncor = sum(T[k]["n"] for k in ("split_dependent_14_vs_23", "split_slower_14_vs_23", "split_random_14_vs_23", "bacteria_corrected", "archaea_corrected")); assert ncor == 294
P3 = C3["per_reaction"]; rev = lambda x: f"{P3[x]['glucose_fwd_rev'][1]:,}"; anyrev = C3["any_of_the_three_backwards"]["glucose"]; U, V = A3["users"], A3["sample"]
def row3(lab, S):
    t, b = S["all_vs_all+3"], S["back"]; g, m = t["glucose"], t["complete"]; assert not t["failed_builds"] and not t["missing"] and g["grow"][0] == g["grow"][1] == t["n"] == m["grow"][1]
    return f"| {lab} | {t['n']} | {b['all']['glucose']['any_of_the_three']} -> {b['all+3']['glucose']['any_of_the_three']} | {t['leak'][0]} -> {t['leak'][1]} | {g['grow'][0]} -> {g['grow'][1]} | {p(g['median'])} ({p(g['range'][0], 0)} to {p(g['range'][1], 0)}) | {p(m['median'])} ({p(m['range'][0], 0)} to {p(m['range'][1], 0)}) |"
tests3 = "\n".join(["| Rebuilt models | n | Run one of the three backwards on glucose | Make ATP from nothing | Grow on glucose | Glucose growth, median change (range) | Complete-medium growth, median change (range) |", "|---|---|---|---|---|---|---|",
    row3("Random models that ran rxn48586 backwards", U), row3("Random sample: 200 of all models, 60 more archaea", V)])
lost = lambda w, x: B3[w + "_lost"]["Sulfate:Sulfate-" + x]; n3 = U["all_vs_all+3"]["n"] + V["all_vs_all+3"]["n"] - B3["overlap"]; assert n3 == 357 and TT["pairs"]["23_vs_25"]["n"] == 100
sw = TT["back"]["T25|glucose"]["rxn48583"], TT["back"]["T23|glucose"]["rxn48583"]; th = B3["thiosulfate_lost"]; assert th["n"] == lost("users", "Thiosulfate")
QC = {k: sum(1 for l in open("data/tetra_census.jsonl") if (d := json.loads(l))["before"][k] > 0 and d["after"][k] <= 0) for k in ("glucose", "complete")}; assert QC["glucose"] == P3["rxn48586"]["glucose_fwd_rev"][1]
drops = {}                          # (model, medium) with a drop of more than 5% when the three are closed: had the model used one of them backwards?
for us, a in (("data/units_split_tetra.txt", "data/arms_split/TA"), ("../data/panel10k_fix/tpl_trial_units.txt", "data/arms_split/TF_all")):
    for u in open(us).read().split():
        x, y = (json.load(open(f"{d}/{u}.json"))["record"] for d in (a, "data/arms_split/TB")); used = any(q["internal"].get(w + "_c0", 0) < -1e-7 for q in x["pfba"].values() for w in P3)
        drops.update({(u, m): used for m in ("glucose", "complete") if y["growth"][m] < .95 * x["growth"][m]})
g146 = [x for x in map(json.loads, open("data/nine_census.jsonl")) if x["pfba"].get("glucose", {}).get("rxn00146", 0) < -1e-7]; assert len(g146) == C["per_reaction"]["rxn00146"]["pfba_glucose_fwd_rev"][1]
gene = {"rxn00146": sum(x["has"]["rxn00146"][2] == "gene" for x in g146), **{k: v["glucose_rev_gene_backed"] for k, v in P3.items()}}; assert gene["rxn48586"] == 0
CY = json.load(open("data/cyt3_cycles.json")); e = lambda k: {x["electrons"][k][0] > 0 for x in CY}
assert e("sulfate_cycle|today|reversible") == {True} and e("sulfate_cycle|today|forward") == {False} and e("rxn48585_pair|today|forward") == {True} and e("all_four|counts14|forward") == {False}
LO = json.load(open("data/cyt3_loops.json")); assert all(x["sulfur"]["closed"] == 0 < min(x["sulfur"]["rxn48583_open"], x["sulfur"]["rxn48586_open"]) and x["rxn14414"]["pr14"] == {"rxn00145_open": 500.0, "rxn00145_forward": 0.0} and x["electron"]["today"] > 0 == x["electron"]["pr14"] for x in LO)
def run(d, us, x, sign=1): return {u for u in us if sign * json.load(open(f"{d}/{u}.json"))["record"]["pfba"]["glucose"]["internal"].get(x + "_c0", 0) > 1e-7}
UU, VV = open("data/units_split_tetra.txt").read().split(), open("../data/panel10k_fix/tpl_trial_units.txt").read().split(); TB = "data/arms_split/TB"
s79 = [len(run(d, us, "rxn48579")) for d, us in (("data/arms_split/TA", UU), (TB, UU), ("data/arms_split/TF_all", VV), (TB, VV))]; assert s79 == [0, 10, 6, 12], s79       # rxn48579 forward (its sink direction) before and after
assert not any(run(TB, UU + VV, x, -1) for x in ("rxn00023", "rxn48585")); A13 = [json.load(open(f"data/arms/A13/{u}.json"))["record"]["sanity_gate"]["empty_atp"] for u in open("data/units_a13.txt").read().split()]; assert len(A13) == 21 and sum(x > 1e-6 for x in A13) == 15
nl, hl = T["leaky_original_gapfiller"]["leak"], T["healthy_original_gapfiller"]["leak"]; assert (nl[0] + hl[0], nl[1] + hl[1]) == (21, 16)
head = "| Reaction | Enzyme | Forward (now the only direction) | Database | BiGG models | ATP loops | Corrected models with it | Run it backwards |\n|---|---|---|---|---|---|---|---|"
notes = f"""- **Database:** the direction in ModelSEEDDatabase v2.2.0; `?` means it gives none.
- **BiGG models:** models in which the reaction's lower bound is 0, out of all that have it, per BiGG identifier (identifiers with the same equation;
  protons may differ). Most are *E. coli* and *Shigella* strains. The entries for D-lactate, for aspartate oxidase with FAD and most of
  those for L-lactate are from eukaryotes.
- **ATP loops:** of the 1,840 leaky models described in #22, those whose ATP loop runs the reaction backwards. All were built with #11, which
  already closes rxn08167.
- **Corrected models with it / run it backwards:** of {C['models']:,} models built from BV-BRC genomes with the corrected gapfiller on the v7.0 templates with
  #11 but without #22. None of them makes ATP from nothing; "backwards" is in the minimal-flux solution on glucose.
  Together, {anyrev:,} of them run rxn00145, rxn48583 or rxn48586 backwards."""
dep = C["nine"]; w = lambda a, m="glucose": F[f"{m}|{a}"]["models_with_such_a_route"]
follow = f"""# Twelve more reactions restricted to forward: validation

Follow-up to the fourteen in [README.md](README.md). `../apply_gapfill_loop_directions.py` now covers all 26, in the same nine files, with the same
four fields. Bare numbers such as #11 are pull requests in this repository.

{head}
{rows}

{notes}

`evidence_follow_up.tsv` holds the same table.

Open pull request #11 makes the same edit to rxn08167, in v7.0 only. This change makes it in v5.0 and v6.0 too.

## Why these twelve

- **Eight are relatives of rxn05563 and rxn08166.** On the v7.0 templates with the fourteen applied, each of them alone closes an ATP loop when it may
  run backwards, and none does when it is forward-only (small linear programs on the Archaea, GramNeg and GramPos templates).
- **The other four take electrons from cytochrome c when they run backwards**, which makes a free electron sink, and these are the ones models really
  use. Each of them can close an ATP loop by itself too (small linear programs, those for the two sulfur reactions with #11's direction of rxn00006).
  rxn00146 and rxn00145 reduce pyruvate to D- and L-lactate; rxn48583 and rxn48586 reduce sulfate to thiosulfate and tetrathionate, which gives
  the model reduced sulfur without the ATP that sulfate activation costs.
- **rxn00146** closed the ATP loop in five of the 21 models that still leaked after #22 with the original gapfiller. Of the {C['models']:,}
  corrected models (without #22), {C['per_reaction']['rxn00146']['pfba_glucose_fwd_rev'][1]} run it backwards on glucose without making free ATP. #22 does not change that: in the 97 models
  that depend on the first nine reactions (all but rxn00145, rxn48583 and rxn48586), 91 run it backwards without #22 and 90 with it.
- **rxn00145** closes the same loop as rxn00146, and one model switched to it once rxn00146 was closed. #14 needs it closed: with the cytochrome c count that
  #14 corrects in rxn14414, rxn00145 backwards, rxn08793, rxn14414 and the ATP synthase (rxn08173) make ATP from nothing.
- **rxn48586** runs backwards in {rev('rxn48586')} of the corrected models on glucose, and none of them has a gene for it. **rxn48583** has to go with it, and it
  closed the ATP loop of one leaky model: with rxn48586 (and rxn00145) closed but rxn48583 left open, on top of #11, #22 and the nine, {sw[0]} of 100 rebuilt
  models ran rxn48583 backwards, against {sw[1]} before.

## Why forward only

- **D-lactate:cytochrome c** (rxn00146). The reverse is about 86 kJ/mol uphill at pH 7 (pyruvate/lactate -0.19 V, cytochrome c +0.254 V). Fermenting
  bacteria make D-lactate with the NAD enzyme (rxn00500), which stays reversible.
- **L-lactate:cytochrome c** (rxn00145). The same energy as for D-lactate, and the same way out: the NAD enzyme (rxn00499) stays reversible.
- **Tetrathionate and thiosulfate oxidation** (rxn48586, rxn48583). With the electrons balanced (14 and 8 cytochrome c), the reverse is about 710 to
  760 and 380 kJ/mol uphill at pH 7. We found no organism or enzyme that reduces sulfate with cytochrome c, and KEGG, Rhea and BiGG have no such
  reaction for tetrathionate. The curated source of rxn48586 in ModelSEEDDatabase is written forward only (`=>`, 14 cytochrome c); `=` came with the import.
- **Sugar-phosphate:phosphate antiporters** (rxn05554, rxn05562, rxn08879). UhpT imports glucose-, fructose- and mannose-6-phosphate in exchange for internal
  phosphate (UniProt P0AGC0). *E. coli* made to express it did not lose sugar phosphates "unless protonophoric uncouplers were added" (PubMed 7557306).
  P0AGC0 does not name glucose-1-phosphate; rxn05562 rests on the one BiGG model that has it and on the same exchange mechanism.
- **L-aspartate oxidase** (rxn08167, rxn13760, rxn13761, rxn08168, rxn05227). The enzyme oxidises aspartate for NAD synthesis and is "unable to use
  succinate as the electron donor" (PubMed 9405056). *B. subtilis*, which has the enzyme and menaquinone-7, cannot grow without aspartate once its
  aspartate transaminase is gone (PubMed 29995990), so any backward flux is too small to live on.

## Weaker points

- **The antiporters are reversible proteins.** Import-only is physiology and modelling convention, as for rxn05563. A *Lactococcus lactis* mutant
  releases beta-glucose 1-phosphate (PubMed 11571154). That is the other anomer, not the compound in rxn05562, and no transporter is proven.
- **For aspartate oxidase the direction rests on physiology, not energetics.** With free FAD (rxn05227) the forward reaction is about 50 kJ/mol uphill
  (eQuilibrator). FAD stays bound to the real enzyme, so this reaction is an artefact either way; removing it would also be reasonable.
  With methylmenaquinone (rxn13761) we found no assay in either direction.
- **rxn00146:** we found no report of the reverse, but three cases come close.
  - *Rhodopseudomonas palustris* has the enzyme: its purified D-lactate dehydrogenase reduces the cell's own cytochrome c2 (PubMed 15056881). Another strain
    forms lactate when it ferments pyruvate in the dark, with little or no growth (PubMed 12621); that abstract names neither enzyme nor isomer.
  - Some *Desulfovibrio* cytochromes may have a much lower potential than the template's cytochrome c; published values disagree.
  - *Shewanella* does reduce pyruvate to D-lactate, with an enzyme reported as quinone-dependent. Its RAST role is not linked to rxn00146.
- **rxn48583 rests on energetics alone:** its curated source is written reversible. For both sulfur reactions the reverse is ruled out for the cytochrome c
  of the templates (+0.254 V), not for a donor of very low potential such as cytochrome c3.
- **Some of the lost growth on thiosulfate may be real** (see the tests).
- **Seven of the twelve never ran backwards** in the corrected models (rxn08167 could not, because #11 had closed it), and four of those are in none
  of them. They are included because they close the same loops.

## Tests

**The first nine** (all but rxn00145, rxn48583 and rxn48586). Models rebuilt from their gene content with the v7.0 templates, #11 and #22, without and with
the nine:

{tests}

- **Corrected gapfiller:** ModelSEEDpy with cshenry/ModelSEEDpy#110 and the two fixes of cshenry/ModelSEEDpy#116; the "#22" rows use our prototypes of those
  two fixes, as in [README.md](README.md). **Original gapfiller:** the October 2026 version without them.
- **Models that depended on the nine:** closing the nine in the {C['models']:,} saved models, without rebuilding, stops growth on at least one medium in {dep['lose_growth_on_any_medium']}. All {dep['lose_growth_on_any_medium']} were rebuilt and
  all grow on glucose. Growth on the complete medium falls, because the free electron sink is gone.
- **Carbon, nitrogen, phosphorus and sulfur sources (329 Biolog media), first three groups:** {sum(T[k]['biolog_calls_lost_gained'][0] for k in ('split_dependent_14_vs_23', 'split_slower_14_vs_23', 'split_random_14_vs_23'))} growth calls are lost and {sum(T[k]['biolog_calls_lost_gained'][1] for k in ('split_dependent_14_vs_23', 'split_slower_14_vs_23', 'split_random_14_vs_23'))} gained, in 197 models.

**rxn00145, rxn48583 and rxn48586.** Models rebuilt with the corrected gapfiller and all open pull requests here (#9, #11 to #22) plus the nine, without and with
the three:

{tests3}

- **All {n3} models grow and none makes ATP from nothing.** Of the {len(drops)} drops in growth of more than 5% (either medium), {sum(drops.values())} are in
  models that had used one of the three backwards.
- **Sulfur sources:** growth on tetrathionate as the only sulfur source is lost in {lost('users', 'Tetrathionate')} of the 100 and {lost('sample', 'Tetrathionate')} of the 260 models, and on thiosulfate in {lost('users', 'Thiosulfate')} and {lost('sample', 'Thiosulfate')}.
  None of the {B3['tetrathionate_lost']['n']} has a gene for a tetrathionate reaction. {th['with_gene_for_rxn05733']} of the {th['n']} have one for rxn05733, which makes cysteine from thiosulfate, so some of them may really grow on it.
- **Part of the flux moves to rxn48579** (sulfite reduction with cytochrome c), which {s79[1]} of the 100 and {s79[3]} of the 260 models use on glucose with the three closed, against
  {s79[0]} and {s79[2]} without. None of the new users has a gene for it. Its real donor is the low-potential cytochrome c3; with the cytochrome c of the templates
  the step is about 210 kJ/mol uphill. The error there is the donor, not the direction, so it is left for a separate change.
- **Not tested:** #22 plus this change alone. These builds had the cytochrome c counts of #14, and all tests here include #11.
- Over all 329 Biolog media, {U['all_vs_all+3']['biolog_calls_lost_gained'][0]} growth calls are lost and {U['all_vs_all+3']['biolog_calls_lost_gained'][1]} gained in the 100 models, {V['all_vs_all+3']['biolog_calls_lost_gained'][0]} and {V['all_vs_all+3']['biolog_calls_lost_gained'][1]} in the 260.

v5.0 and v6.0 get the same edits but were not tested.

## What this change does not do

- **It does not replace the gapfiller fixes.** With the original gapfiller and the nine, {nl[1] + hl[1]} of the 160 models still leak: 15 through reactions that #14 or #15
  corrects, and one through rxn00145. Rebuilt with rxn00145 closed too, that one no longer leaks.
- **It does not correct the cytochrome c counts.** rxn48583 and rxn48586 carry 4 and 7 where the electron balance needs 8 and 14; #14 corrects them, and
  rxn48585 and rxn48579, in v7.0. With the counts of today, at least three cycles reduce cytochrome c with electrons from nowhere. This change closes
  one (rxn48586 and rxn00023 forward, rxn48583 backwards). The others need #14: rxn00023 forward with rxn48585 backwards, and rxn48579 with
  the nitrite and sulfite reductases (rxn13746, rxn13734, rxn03978).
- **It leaves other sinks for electrons from cytochrome c as they are**, rxn48579 above all (see the tests). rxn00023 and rxn48585 run backwards in none of
  the 260 models on glucose; two use rxn00267 and one rxn07494.
"""
os.makedirs(D + "validation/gapfill_loop_directions", exist_ok=True); open(D + "validation/gapfill_loop_directions/FOLLOW_UP.md", "w").write(follow)
def edit(f, pairs):
    s = open(D + f).read()
    for a, b in pairs:
        if b in s: continue
        assert s.count(a) == 1, (f, s.count(a), a[:80]); s = s.replace(a, b)
    open(D + f, "w").write(s)
edit("validation/gapfill_loop_directions/README.md", [
    ("# Fourteen reactions restricted to forward: validation\n", "# Fourteen reactions restricted to forward: validation\n\n**Follow-up:** twelve more reactions, among them the eight relatives named at the end of this file, are now forward-only too. See\n[FOLLOW_UP.md](FOLLOW_UP.md). This file describes the first fourteen and the state before the follow-up.\n"),
    ("`../apply_gapfill_loop_directions.py` makes 14 reversible reactions forward-only", "`../apply_gapfill_loop_directions.py` makes these 14 reversible reactions (and the twelve of the follow-up) forward-only")])
edit("CHANGELOG.md", [("  `validation/apply_gapfill_loop_directions.py`; `validation/gapfill_loop_directions/`.\n", """  `validation/apply_gapfill_loop_directions.py`; `validation/gapfill_loop_directions/`.
- Twelve more reactions restricted from reversible to forward in the same templates: the fructose-6-phosphate, glucose-1-phosphate and
  mannose-6-phosphate:phosphate antiporters (rxn05554, rxn05562, rxn08879), L-aspartate oxidase with other electron acceptors
  (rxn05227, rxn08167, rxn08168, rxn13760, rxn13761), and the oxidation of D-lactate, L-lactate, thiosulfate and tetrathionate with
  cytochrome c (rxn00146, rxn00145, rxn48583, rxn48586). Run backwards, each can close an ATP-generating loop, and gapfilled models
  used the last four as free electron sinks. `validation/gapfill_loop_directions/FOLLOW_UP.md`.
""")])
for f, n in (("ChangeLogs/GramNegative_CHANGELOG.md", "GramNeg"), ("ChangeLogs/GramPositive_CHANGELOG.md", "GramPos")):
    a = f"set from '=' to '>' in {n} v5, v6 and v7: run backwards they let gapfilled models make ATP from nothing\n"
    edit(f, [(a, a + f"- rxn00145, rxn00146, rxn05227, rxn05554, rxn05562, rxn08167, rxn08168, rxn08879, rxn13760, rxn13761, rxn48583, rxn48586 set from '=' to '>' in {n} v5, v6 and v7: run backwards each can close an ATP-generating loop\n")])
body = f"""Follow-up to #22, and built on its branch: **please merge #22 first.** Until then the diff below also shows #22's commit.

## Problem

- **Eight close relatives of #22's reactions stayed reversible.** Run backwards, each can close an ATP-generating loop by itself.
- **Four reactions take electrons from cytochrome c when they run backwards,** 86 to 760 kJ/mol uphill, and gapfilled models use them. Of {C['models']:,} models built with the corrected gapfiller (cshenry/ModelSEEDpy#110 and #116) but without #22, on glucose:

| Reaction | Backwards it makes | Models that run it backwards | With a gene (for the oxidation) |
|---|---|---|---|
| rxn48586 | tetrathionate from sulfate | {rev('rxn48586')} | {gene['rxn48586']} |
| rxn48583 | thiosulfate from sulfate | {rev('rxn48583')} | {gene['rxn48583']} |
| rxn00146 | D-lactate from pyruvate | {C['per_reaction']['rxn00146']['pfba_glucose_fwd_rev'][1]} | {gene['rxn00146']} |
| rxn00145 | L-lactate from pyruvate | {rev('rxn00145')} | {gene['rxn00145']} |

Each of the four can close an ATP-generating loop too. The two sulfur reactions need to go together: with rxn48586 (and rxn00145) closed but rxn48583 left open, {sw[0]} of 100 rebuilt models ran rxn48583 backwards, against {sw[1]} before.

**#14 needs rxn00145 closed:** #14 corrects the cytochrome c count of rxn14414, and with that count rxn00145 backwards, rxn08793, rxn14414 and the ATP synthase make ATP from nothing.

## Change

Twelve reactions become forward-only in the nine non-core templates (v5.0, v6.0, v7.0). Same fields as #22: `direction` and `GapfillDirection` `>` (from `=`), `lower_bound` 0, `maxrevflux` 0.0. Open pull request #11 has the same edit for rxn08167, in v7.0 only.

{head}
{rows}

{notes}

## Tests

**rxn00145, rxn48583 and rxn48586:** v7.0 templates with all open pull requests here (#9, #11 to #22) and the other nine, without and with the three.

{tests3}

**The other nine:** v7.0 templates with #11 and #22, without and with the nine.

{tests}

- **With the corrected gapfiller, all {n3} and all {ncor} rebuilds grow, and none makes ATP from nothing.**
- **Existing models should be rebuilt, not edited.** Closing the reactions in saved models without a new gapfill stops growth on glucose in all {QC['glucose']:,} that ran rxn48586 backwards, and on at least one medium in {dep['lose_growth_on_any_medium']} because of the nine.
- **Not tested:** v5.0 and v6.0, and #22 plus this change alone. The tests of the three had #14's cytochrome c counts, and all tests include #11.

## Please check

- **Thiosulfate and tetrathionate as the only sulfur source:** {lost('users', 'Thiosulfate')} and {lost('users', 'Tetrathionate')} of the 100 models no longer grow on them. {th['with_gene_for_rxn05733']} of the {th['n']} that lose thiosulfate have a gene for rxn05733 (cysteine from thiosulfate), so some may really use it.
- **Cytochrome c counts:** rxn48583 and rxn48586 have 4 and 7 where the electron balance needs 8 and 14. #14 corrects that in v7.0; this change does not touch stoichiometry. The two belong together.
- **rxn48579 (sulfite reductase, cytochrome c3 type) takes over part of the flux:** {s79[1]} of the 100 and {s79[3]} of the 260 models use it on glucose with the three closed, against {s79[0]} and {s79[2]} without, all new ones without a gene for it. With the cytochrome c the templates give it instead of c3, the step is about 210 kJ/mol uphill. The error there is the donor, not the direction, so it is not changed here.
- **rxn48583:** its curated source in ModelSEEDDatabase is written reversible, so the direction rests on energetics (about 380 kJ/mol).
- **The antiporters** (rxn05554, rxn05562, rxn08879) are reversible proteins. Import-only is physiology and modelling convention, as for rxn05563 in #22.
- **Aspartate oxidase:** the direction rests on physiology, not energetics, most of all for rxn05227 (free FAD) and rxn13761 (methylmenaquinone).

## Merging

- **After #22:** clean if #22 lands as a merge commit. After a squash merge this branch needs a rebase first.
- **With other open pull requests:** template files that are a single line (v5.0, and v7.0 GramNeg and GramPos) conflict whenever both sides edit them; #22 has the same problem. Tried with #11 (two files) and #14 (five files): keep their version of the conflicting files and run `validation/apply_gapfill_loop_directions.py` again. The result holds both changes.

Reasons, sources and weaker points: `validation/gapfill_loop_directions/FOLLOW_UP.md`.

🤖 Generated with [Claude Code](https://claude.com/claude-code)
"""
open("data/nine_pr_body.md", "w").write(body); print(follow); print("=" * 30); print(body[-2600:])
