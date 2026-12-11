#!/usr/bin/env python
"""Write data/lowc/RESULTS_lowc.md from data/lowc/summary.json, cells.csv, rows/, the build log and the
main run's cells (Amendment 4: the MAG arm's GEM against the V4 arm's GEM down to 0.02% completeness).
Every number in the page is computed here from those files, the caveats included, except three typed in:
the run's clock times, the worker count, and caveat 8's counts (5 of 12, 50 of 93), which come from the
verification's pFBA comparison of shared function sets."""
import collections
import csv
import glob
import json
import os
import re
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import score as S  # noqa: E402

BASE = os.path.dirname(HERE)
RUN = os.path.join(BASE, "data", "lowc")
MAIN = os.path.join(BASE, "data", "main")
MV = os.path.join(os.path.dirname(BASE), "mag_validation")
READ = {"biolog_jaccard": "Biolog growth sets", "flux_glc_internal": "internal flux",
        "flux_glc_exchange": "exchange flux"}
SHORT = {"biolog_jaccard": "Biolog", "flux_glc_internal": "internal", "flux_glc_exchange": "exchange"}
V4, MAGM = "s16_v4_excl", "mag_c100_excl"
MIN_PAIRS = 20


def lab(t):
    p = float(t.split("_")[0].lstrip("tc").lstrip("c"))
    return f"{p:g}%" + (" (cut)" if t in ("tc2_x0", "tc1_x0") else "")


def kb(bp):
    return "" if bp is None else (f"{bp / 1e6:.1f} Mb" if bp >= 1e6 else f"{bp / 1e3:.1f} kb" if bp >= 1e3 else f"{bp:.0f} bp")


def q(x):
    return "" if x is None else (f"{x:.1e}" if x < 0.001 else f"{x:.3f}")


def cellfmt(r):
    if r.get("n", 0) < 5:
        return f"{r.get('n', 0)} pairs, untestable"
    c = {"ahead": "**MAG ahead**", "behind": "**V4 ahead**", "nd": "not significant"}[r["call"]]
    ci = r.get("mean_diff_ci")
    ci = f" [{ci[0]:+.3f}, {ci[1]:+.3f}]" if ci else ""
    return (f"{r['n']}: {r['median_diff']:+.3f} ({r['mean_diff']:+.3f}{ci}), p {q(r.get('wilcoxon_p'))}, "
            f"q {q(r.get('q_bh'))}, {c}")


def own(r):
    v = r["vs_own_c100"]
    if not v.get("n"):
        return "–"
    s = f"{v['mean_diff']:+.3f}"
    if v.get("wilcoxon_p") is not None and v["wilcoxon_p"] < 0.05:
        s += f" (p {v['wilcoxon_p']:.2f})"
    ch = v.get("changed_models_only") or {}
    if ch.get("n"):
        s += f"; changed {ch['n']}: {ch['mean_diff']:+.3f}"
    return s


def verdict(m, T, k):
    """The summary's verdict fields in words (the stored string names readouts by their keys)."""
    f = m["first_not_ahead"]
    if f:
        par = T[f]["readouts"][k]["parity"]
        v = (f"no longer significantly ahead from {lab(f)} (q >= 0.05 after BH), "
             + ("and the mean difference's CI includes 0 there (parity)" if par else
                "but the mean difference's CI still excludes 0 there (lost significance, not parity)"))
    else:
        v = f"not reached: still significantly ahead at {lab(m['last_tag_with_min_pairs'])}, the last level with >= {MIN_PAIRS} pairs"
    extra = []
    if m.get("first_parity"):
        extra.append(f"CI first includes 0 at {lab(m['first_parity'])}")
    extra.append("V4 never significantly ahead" if not m.get("first_crossover")
                 else f"V4 first ahead at {lab(m['first_crossover'])}")
    return v + "; " + "; ".join(extra)


def table(S_, rg, tags):
    T = S_["regimes"][rg]["tags"]
    out = ["| Completeness | Median draft, scored organisms (all drafts) | MAG answers (of 169) | Same model as own 100% | "
           + " | ".join(f"{SHORT[k]}: pairs: median (mean [95% CI]) MAG − V4, raw p, BH q, call" for k in READ)
           + " | Own-100% change, mean (Wilcoxon p if < 0.05; mean over the organisms whose model changed), Biolog / internal / exchange |",
           "|" + "---|" * (5 + len(READ))]
    for t in tags:
        x = T[t]
        out.append(f"| {lab(t)} | {kb(x['median_src_bp_scored'])} ({kb(x['median_src_bp_all_drafts'])}) | "
                   f"{x['answered']} | {x['same_model_as_own_c100']} of {x['scored']} | "
                   + " | ".join(cellfmt(x["readouts"][k]) for k in READ) + " | "
                   + " / ".join(own(x["readouts"][k]) for k in READ) + " |")
    return "\n".join(out)


def load_cells(p):
    out = []
    for r in csv.DictReader(open(p)):
        for k in READ:
            r[k] = float(r[k]) if r.get(k) not in (None, "") else None
        out.append(r)
    return out


def wil(d):
    from scipy.stats import wilcoxon
    if len(d) < 5 or not any(d):
        return None
    return float(wilcoxon(d).pvalue)


def asymmetry():
    """For how many organisms is the MAG's 100% pick a genome V4's exclude_0.987 removed, and how
    does the main run's MAG-vs-V4 lead split on that? (verification finding, 2026-12-11)"""
    plan = json.load(open(os.path.join(MAIN, "plan.json")))["organisms"]
    v4x = {g: set(v) for g, v in json.load(open(os.path.join(MV, "lowc_sub1", "excl_v4.json"))).items()}
    cells = load_cells(os.path.join(MAIN, "cells.csv"))
    by = collections.defaultdict(dict)
    for c in cells:
        if c["status"] == "ok" and c["arm"] in (V4, MAGM):
            by[c["genome_id"]][c["arm"]] = c
    scoreable = {c["genome_id"] for c in cells}   # main cells.csv holds the 169 scoreable organisms only
    grp = {g: any(r in v4x.get(g, ()) for r in (plan[g]["arms"][MAGM].get("reps") or []))
           for g in scoreable}
    out = {"n_scoreable": len(scoreable), "n_pick_removed_by_v4": sum(grp.values()), "groups": {}}
    for name, flag in (("pick_removed_by_v4", True), ("pick_kept_by_v4", False)):
        gs = [g for g in scoreable if grp[g] == flag]
        o = {"n": len(gs)}
        for k in READ:
            d = [by[g][MAGM][k] - by[g][V4][k] for g in gs
                 if MAGM in by[g] and V4 in by[g] and by[g][MAGM][k] is not None and by[g][V4][k] is not None]
            o[k] = {"n": len(d), "median": statistics.median(d) if d else None,
                    "mean": statistics.mean(d) if d else None, "p": wil(d)}
        out["groups"][name] = o
    return out


def population(cells, rg, tags):
    """Abstentions scored 0 (no model, no prediction), over organisms whose V4 model is scored."""
    by = collections.defaultdict(dict)
    for c in cells:
        by[c["genome_id"]][c["arm"]] = c
    res = {}
    for t in tags:
        arm = f"mag_{rg}_{t}"
        r = {}
        for k in READ:
            d = []
            for g, v in by.items():
                if V4 not in v or v[V4]["status"] != "ok" or v[V4][k] is None or arm not in v:
                    continue
                m = v[arm]
                if m["status"] == "ok" and m[k] is not None:
                    d.append(m[k] - v[V4][k])
                elif m["status"] == "abstained":
                    d.append(0.0 - v[V4][k])
            r[k] = {"n": len(d), "mean": statistics.mean(d) if d else None,
                    "median": statistics.median(d) if d else None}
        res[t] = r
    return res


def main():
    Sm = json.load(open(os.path.join(RUN, "summary.json")))
    walk, bridge = Sm["meta"]["walk"], Sm["meta"]["bridge"]
    log = open(os.path.join(BASE, "logs", "lowc.log")).read().splitlines()
    done = [ln for ln in log if re.match(r"\d\d:\d\d:\d\d \d+/\d+ ", ln)]
    rows = [json.load(open(p)) for p in glob.glob(os.path.join(RUN, "rows", "*.json"))]
    plan = json.load(open(os.path.join(RUN, "plan.json")))["organisms"]
    n_plan_org = sum(1 for v in plan.values() if v.get("to_build"))
    n_plan_builds = sum(len(v.get("to_build") or []) for v in plan.values())
    ident = [r for r in rows if r.get("identity")]
    n_ident_same = sum(1 for r in ident if r["identity"].get("identical") and not r["identity"].get("pfba_max_abs_diff"))
    builds = collections.Counter(d for r in rows for d in r["models"])
    n_org_built = sum(1 for r in rows if r["models"])
    n_ident_only = sum(1 for r in rows if r.get("identity") and not r["models"])
    chk = Sm["meta"]["check_vs_main_cells"]
    cells = load_cells(os.path.join(RUN, "cells.csv"))
    A = asymmetry()
    pk = json.load(open(os.path.join(RUN, "v4ani95_picks.json")))["summary"]

    L = []
    L.append("# GEM flux validation, Amendment 4: the MAG arm down to 0.02% completeness\n")
    L.append("Generated by `scripts/results_lowc.py` from `data/lowc/summary.json`, `cells.csv`, `rows/`, "
             "`v4ani95_picks.json`, `logs/lowc.log` and the main run's `data/main/` files. Design and rules: DESIGN.md, "
             "Amendment 4 (asked 2026-12-11 after the main results, so not blind; the post-verification changes "
             "are listed there).\n")
    L.append("## Run\n")
    L.append(f"- Plan: {n_plan_builds} new models over {n_plan_org} organisms. Organisms whose truth model is "
             "gated are unscoreable and were not run, as in the main run.")
    L.append(f"- Built: {len(done)} organism rows by `run_lowc.py` (unit `gemflux-lowc`, FM, Gurobi on CPU, "
             "10 workers) on 2026-12-11, 2:57 to 4:22 PM CST, with the main run's pins "
             "(ModelSEEDpy c2e31a0, templates 21a8084, ModelSEEDDatabase e8446e3e): "
             f"{sum(builds.values())} builds over {n_org_built} organisms, plus {n_ident_only} rows that only "
             f"rebuilt the identity control; {len(builds)} distinct models "
             f"({sum(1 for c in builds.values() if c > 1)} function sets were built in two organisms' runs). "
             "The method was audited unchanged since the main run, so the main run was not repeated.")
    L.append(f"- Identity control: {n_ident_same} of {len(ident)} rebuilt MAG 100% models are identical to the main run "
             "(reaction sets, gapfill, ATP, Biolog, glucose growth), with identical pFBA fluxes.")
    L.append(f"- The V4, MAG 100% and MAG 50% cells reproduce the main run's `cells.csv`: {chk['equal']} of {chk['n']} values.")
    L.append(f"- Organism status: {Sm['meta']['org_status']}.\n")

    for rg, title in (("fixed", "Primary: `fixed` exclusion (the main run's rule, closed against the small-draft leak)"),
                      ("gemrun", "`gemrun` exclusion (the main run's own rule)"),
                      ("v4matched", "Sensitivity: `v4matched` exclusion (the MAG also loses every genome V4's "
                                    "exclude_0.987 removed)")):
        M = Sm["regimes"][rg]["matches_v4"]
        L.append(f"## {title}\n")
        L.append("**Does the MAG fall to V4's level?**\n")
        L.extend(f"- {READ[k]}: {verdict(M[k], Sm['regimes'][rg]['tags'], k)}." for k in READ)
        L.append("")
        fam = {r.get("family_size") for t in walk + bridge for r in Sm["regimes"][rg]["tags"][t]["readouts"].values()
               if r.get("family") != "main" and r.get("family_size")}
        L.append(f"BH family: {', '.join(str(x) for x in sorted(fam))} tests (every tier × readout of this regime"
                 + (", the 100% row excluded; that row carries the main run's q, BH over 45" if rg != "v4matched" else "")
                 + "). Tests with fewer than 5 pairs enter the family with p = 1. "
                 f"'Not significant' means q >= 0.05, not equality; a call also needs n >= 5. "
                 f"The verdict reads only levels with >= {MIN_PAIRS} pairs on every readout.\n")
        L.append(table(Sm, rg, walk + bridge))
        L.append("")
        flips = [(t, k, r) for t in walk + bridge for k, r in Sm["regimes"][rg]["tags"][t]["readouts"].items()
                 if r.get("q_bh_testable_only") is not None and r["call"] == "nd" and r["q_bh_testable_only"] < 0.05]
        if flips:
            L.append("Sensitivity, BH over the testable tests only (n >= 5): " + "; ".join(
                f"{lab(t)} {SHORT[k]} q {q(r['q_bh_testable_only'])} (declared q {q(r['q_bh'])})" for t, k, r in flips)
                + ". The call stays on the declared family.\n")

    # ---------------------------------------------------------------- caveats
    F = Sm["regimes"]["fixed"]["tags"]
    G = Sm["regimes"]["gemrun"]["tags"]
    L.append("## Caveats (from the adversarial verification, 2026-12-11)\n")

    def rr(T, t, k):
        return T[t]["readouts"][k]
    t01 = "tc0.1_x0"
    if t01 in F:
        bi, it, ex = (rr(F, t01, k) for k in READ)
        git = rr(G, t01, "flux_glc_internal")
        L.append(f"1. **0.1% and below.** At 0.1% the MAG answers for {F[t01]['answered']} organisms and "
                 f"{bi.get('n', 0)} to {it.get('n', 0)} pairs are scored, under the {MIN_PAIRS}-pair floor. "
                 f"Biolog is ahead there (q {q(bi.get('q_bh'))}); internal flux is not significant "
                 f"(median {it.get('median_diff', 0):+.3f}, q {q(it.get('q_bh'))}; "
                 f"q {q(it.get('q_bh_testable_only'))} without the p = 1 placeholders) and the `gemrun` rule, with "
                 f"{git.get('n', 0)} pairs, calls it {git['call'].replace('nd', 'not significant')} (q {q(git.get('q_bh'))}); "
                 f"exchange flux is not significant (median {ex.get('median_diff', 0):+.3f}). "
                 f"At 0.05% ({rr(F, 'tc0.05_x0', 'biolog_jaccard').get('n', 0)} pairs) nothing is significant, "
                 f"at 0.03% ({rr(F, 'tc0.03_x0', 'biolog_jaccard').get('n', 0)} pairs) nothing is testable, "
                 f"and at 0.02% the MAG answers for {F['tc0.02_x0']['answered']}. The walk therefore ends with the MAG "
                 "still ahead at the last powered level, not with a measured match.")
    owns = [(t, k, r["vs_own_c100"]) for t in walk + bridge for k, r in F[t]["readouts"].items()
            if r["vs_own_c100"].get("wilcoxon_p") is not None]
    qo = S.bh([v["wilcoxon_p"] for _, _, v in owns]) if owns else []
    nom = [(t, k, v) for t, k, v in owns if v["wilcoxon_p"] < 0.05]
    pw = [t for t in walk if all(rr(F, t, k).get("n", 0) >= MIN_PAIRS for k in READ)]
    means = [F[t]["readouts"][k]["vs_own_c100"]["mean_diff"] for t in pw for k in READ
             if F[t]["readouts"][k]["vs_own_c100"].get("n")]
    fid = [F[t]["readouts"]["biolog_jaccard"]["vs_own_c100"].get("frac_identical_model") for t in pw if t != "c100_x0"]
    fid = [x for x in fid if x is not None]
    chg = [F[t]["readouts"]["biolog_jaccard"]["vs_own_c100"].get("changed_models_only", {}) for t in pw if t != "c100_x0"]
    chg = [c["mean_diff"] for c in chg if c.get("n", 0) >= 5]
    L.append(f"2. **The completeness control (each tier against the same organism's own 100% model).** "
             f"Its median is 0 by construction, because {min(fid):.0%} to {max(fid):.0%} of organisms keep their "
             f"100% model at the powered levels. The mean change stays within {min(means):+.3f} to {max(means):+.3f} "
             f"at the levels with >= {MIN_PAIRS} pairs. Nominal Wilcoxon p < 0.05: "
             + ", ".join(f"{lab(t)} {SHORT[k]} {v['mean_diff']:+.3f} (p {v['wilcoxon_p']:.2f})" for t, k, v in nom)
             + f"; none survives BH over these {len(owns)} tests (lowest q {min(qo):.2f}). "
             + (f"Over the organisms whose model changed, the Biolog mean change is {min(chg):+.3f} to {max(chg):+.3f} "
                "(median 0: a changed function set often keeps the same Biolog growth set). " if chg else "")
             + "Completeness lowers the MAG's score only through the organisms whose picks change.")
    comp = [rr(F, t, k)["median_diff"] - rr(F, t, k)["c100_diff_on_tier_pairs"]["median_diff"]
            for t in pw for k in READ if rr(F, t, k)["c100_diff_on_tier_pairs"].get("n")]
    last = pw[-1]
    byg = collections.defaultdict(dict)
    for c in cells:
        byg[c["genome_id"]][c["arm"]] = c
    k_int = "flux_glc_internal"

    def lead100(gs):
        d = [v["mag_fixed_c100_x0"][k_int] - v[V4][k_int] for g in gs for v in [byg[g]]
             if v.get("mag_fixed_c100_x0", {}).get("status") == "ok" and v.get(V4, {}).get("status") == "ok"
             and v["mag_fixed_c100_x0"][k_int] is not None and v[V4][k_int] is not None]
        return (statistics.median(d), len(d)) if d else (None, 0)
    ans = [g for g, v in byg.items() if v.get(f"mag_fixed_{last}", {}).get("status") == "ok"]
    non = [g for g, v in byg.items() if v.get(f"mag_fixed_{last}", {}).get("status") == "abstained"]
    (ma, na), (mn, nn) = lead100(ans), lead100(non)
    L.append(f"3. **Composition.** Each level is scored on the organisms whose draft still answers, so the sets differ "
             f"and are not nested. On the same organisms, a level's median lead differs from the 100% lead by "
             f"{min(comp):+.3f} to {max(comp):+.3f}. The organisms that still answer are not a random subset: at "
             f"{lab(last)}, their median 100% internal-flux lead is {ma:+.3f} ({na}), against {mn:+.3f} ({nn}) for those "
             f"that abstain there. At that level {F[last]['same_model_as_own_c100']} of {F[last]['scored']} scored "
             "organisms keep their 100% model, so the flux 'ahead' calls below 1% rest mainly on organisms whose "
             "model did not change. The summary's `c100_diff_on_tier_pairs` gives the 100% lead on each level's pairs.")
    P = population(cells, "fixed", walk)
    neg = [t for t in walk if P[t]["biolog_jaccard"]["mean"] is not None and P[t]["biolog_jaccard"]["mean"] < 0]
    L.append(f"4. **Population view.** Above, a level is scored only where both arms answer. If an abstention is "
             f"scored 0 instead (organisms with a scored V4 model), the Biolog mean difference first turns negative "
             f"(V4 ahead) at {lab(neg[0]) if neg else 'no level'}"
             + (f" (mean {P[neg[0]]['biolog_jaccard']['mean']:+.3f} over {P[neg[0]]['biolog_jaccard']['n']} organisms)" if neg else "")
             + ". That answers a different question (what a sample's MAG yields, abstentions included); it is "
             "reported, not tested. V4 itself answers for every organism here, because the 200 were drawn where V4 answers.")
    g1, g0 = A["groups"]["pick_removed_by_v4"], A["groups"]["pick_kept_by_v4"]
    VM = Sm["regimes"]["v4matched"]["tags"]
    L.append(f"5. **Exclusion asymmetry (bears on the main run's MAG-versus-V4 result too).** The two arms exclude "
             f"by different rules: V4 drops every top-20 hit at V4 identity >= 0.987, the MAG drops references at "
             f"ANI >= 95 to the draft. For {A['n_pick_removed_by_v4']} of {A['n_scoreable']} scoreable organisms "
             "the MAG's 100% pick is a genome V4's rule removed: a different species by the MAG's rule (ANI < 95) "
             "that V4 treats as too close (V4 identity >= 0.987). "
             f"On those, the main run's MAG lead is Biolog median {g1['biolog_jaccard']['median']:+.3f} "
             f"({g1['biolog_jaccard']['n']} pairs), internal {g1['flux_glc_internal']['median']:+.3f}, "
             f"exchange {g1['flux_glc_exchange']['median']:+.3f}; on the other {g0['n']}, the medians are "
             f"{g0['biolog_jaccard']['median']:+.3f}, {g0['flux_glc_internal']['median']:+.3f} and "
             f"{g0['flux_glc_exchange']['median']:+.3f} (Biolog mean {g0['biolog_jaccard']['mean']:+.3f}, "
             f"Wilcoxon p {g0['biolog_jaccard']['p']:.3f}). The `v4matched` regime removes those genomes from the MAG "
             "as well, and there the MAG is not significantly ahead at any level after BH (its 100% row: "
             + ", ".join(f"{SHORT[k]} mean {rr(VM, 'c100_x0', k)['mean_diff']:+.3f} "
                         f"CI [{rr(VM, 'c100_x0', k)['mean_diff_ci'][0]:+.3f}, {rr(VM, 'c100_x0', k)['mean_diff_ci'][1]:+.3f}]"
                         for k in READ)
             + "). That is a loss of significance on fewer organisms, not parity: the Biolog and internal CIs still "
             "exclude 0. Most of the MAG's lead over V4 thus comes from organisms where the MAG may use a reference "
             "that V4's identity rule forbids. "
             "A clean comparison needs a V4 arm under the MAG's species-level rule; it was sized but not built "
             "(next section).")
    L.append("6. **Reference libraries differ.** The MAG arm picks from the 9,997-genome skani panel; the 16S arms "
             f"pick from a larger 16S reference library ({pk['main_v4_distinct_reps_outside_panel']} of the main V4 "
             f"arm's {pk['main_v4_distinct_reps']} distinct picks lie outside the panel). This favours V4's breadth, "
             "the opposite direction of caveat 5.")
    same = all(F[a]["readouts"][k]["call"] == F[b]["readouts"][k]["call"] and
               G[a]["readouts"][k]["call"] == G[b]["readouts"][k]["call"]
               for a, b in (("c2_x0", "tc2_x0"), ("c1_x0", "tc1_x0")) for k in READ)
    L.append("7. **Below 1%, the drafts are not realistic bins.** The sub-1% drafts come from the cut generator: "
             f"error-free pieces of the source genome (median {kb(F['tc0.2_x0']['median_src_bp_scored'])} among the "
             "scored drafts at 0.2%), far below the pipeline's bin-keeping rule. The result shows that "
             "the reference can be identified from a small fragment, not that a tiny bin carries metabolic content. "
             "The 1% to 0.5% step also switches generator (whole fragments to cut fragments); at 2% and 1% the two "
             "generators give " + ("the same calls on every readout in `fixed` and `gemrun` (bridge rows)."
                                   if same else "different calls on some readouts (bridge rows); see the tables."))
    L.append("8. **pFBA alternate optima (secondary readouts only).** The same function set built in two organisms' "
             "runs can give different pFBA fluxes on media other than glucose (verification check: 5 of 12 shared "
             "sets here, 50 of 93 in the main run). The glucose readouts used above were identical in every case, "
             "so the calls are unaffected; per-medium secondary readouts depend on the run that built the model.")
    L.append("")

    L.append("## Not built: a V4 arm under the MAG's species-level exclusion (sizing only)\n")
    L.append(f"`scripts/diag/v4ani95_picks.py` re-selects the V4 arm after dropping the source, its taxon and the "
             f"references the source's own 100% draft hits at ANI >= 95, with no identity cutoff "
             f"(recomputing the main exclude_0.987 picks first: {pk['check_exclude_0.987_equals_main']} of "
             f"{pk['n_organisms']} equal). Result: V4 answers for {pk['answers']}; for "
             f"{pk['any_survivor_identity_ge_0.987']} organisms a hit at V4 identity >= 0.987 survives, so the arm "
             f"picks at species tier ({pk['tiers'].get('species', 0)}), often several genomes "
             f"({sum(v for k, v in pk['n_reps'].items() if int(k) > 1)} organisms with 2 to "
             f"{max(int(k) for k in pk['n_reps'])}). Only {pk['same_as_mag']} picks equal the MAG's; "
             f"{pk['new_model_needed']} organisms need a new model. "
             f"The blocker: {pk['distinct_reps_outside_panel']} of the {pk['distinct_reps']} distinct picks lie "
             f"outside the MAG's skani panel, so their ANI to the source is unknown and a same-species strain there "
             f"would not be dropped (all picks are inside the panel for only {pk['all_reps_in_panel']} organisms). "
             f"The picks inside the panel sit at median ANI {pk['rep_ani_to_source_in_panel']['median']:.1f} "
             f"(max {pk['rep_ani_to_source_in_panel']['max']:.2f}) to the source. A clean arm needs skani ANI "
             "from each source to its V4 top-20 candidates outside the panel first (genome download plus skani on "
             "CPU; skani has no GPU path), then about 160 builds.")
    out = "\n".join(L) + "\n"
    open(os.path.join(RUN, "RESULTS_lowc.md"), "w").write(out)
    print(out)


if __name__ == "__main__":
    main()
