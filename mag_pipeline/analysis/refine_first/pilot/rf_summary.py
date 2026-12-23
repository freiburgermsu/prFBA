#!/usr/bin/env python
"""Summary over all pilot samples, the five earlier and the five fresh ones shown separately.

usage: rf_summary.py [--partial]        (after `refine_first.py collect`; --partial allows missing samples and says which)

Reads OUT/collected/*.tsv (rf_eval.collect) and OUT/<S>/arm/*/candidates.tsv; writes to ../results/:
  pilot_summary.tsv      one row per arm and sample, then per arm and group (earlier five, fresh five, all ten)
  pilot_summary.json     the same rows as {arm: {sample or group: row}} plus checks, refinement effect, timings and the definitions
  pilot_refinement.tsv   per arm (and sample, group): candidates, pass before/after, fail to pass, pass to fail, no reference
  pilot_timings.tsv      per sample and step: calls, wall, CPU hours, largest process, largest process tree
  pilot_stage_walls.tsv  per sample and stage: wall minutes from the logs (two refinement runs at a time)
  pilot_time_model.tsv   per arm: what one sample costs, and 39 samples scaled by their number of DAS Tool bins
  pilot_time_39.tsv      whole chain per option (second-round binning, scoring the raw bins, refinement and choice), from the five fresh samples
  pilot_gained.tsv       every genome an arm keeps that is not a species of a kept production MAG
  pilot_fates.tsv        every kept production MAG that an arm changed, merged or lost (unchanged ones left out)

Group rows: counts and Mbp are sums over samples (a species found in three samples counts three times); species_across counts each
species once within the group, gained_species_across those that no kept production MAG of the group's samples represents; completeness and
contamination medians/means are over the group's genomes.
Arms: R0 production; F0_pre second round, GUNC filter, DAS Tool, unrefined; F0 the same, picks refined afterwards; F1 second round, refine
first; R1 from scratch, refine first; R2 = R1 + second round, refine first. _das / _cg = DAS Tool or the CheckM2 + GUNC pick; F1n and R1n =
the same candidates and choice without refinement."""
import argparse, glob, os, re, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rf_common import *
from rf_eval import ARMS

EARLY = ["R2_C_D2", "R2A_B_H2O", "R2_restored_H2O", "R1_A_D1", "SF2_A_H2O"]
FRESH = ["R1_C_H2O", "R2_B_D1", "R2A_A_D2", "R2_restored_C_black", "SF2_C_H2O"]
GROUPS = {"earlier five": EARLY, "fresh five": FRESH, "all ten": EARLY + FRESH}
RES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
# refinement runs and candidate scoring that belong to each arm (a run reused by a later arm is charged to the first)
STEPS = {"F0": ["refine:F0", "das:F0"], "F1": ["refine:F1", "das:F1", "score_picks:F1"], "R1": ["refine:R1", "das:R1", "score_picks:R1"],
         "R2_das": ["refine:R2d", "das:R2d", "score_picks:R2d"], "R2_cg": ["refine:R2c", "score_picks:R2c"]}


def quality(g):
    """Completeness, contamination and size of a set of genomes; the same for those that are not in production's kept set."""
    n = g[g.cls != "existing"]; q = lambda c, f: round(float(getattr(c, f)()), 2) if len(c) else None
    return dict(hq=int(g.hq.sum()), comp_median=q(g.comp, "median"), comp_mean=q(g.comp, "mean"), cont_median=q(g.cont, "median"), cont_mean=q(g.cont, "mean"), mbp=round(g.bp.sum() / 1e6, 2),
                gained_hq=int(n.hq.sum()), gained_comp_median=q(n.comp, "median"), gained_cont_median=q(n.cont, "median"), gained_mbp=round(n.bp.sum() / 1e6, 2))


COUNTS = ["kept", "species", "species_new", "species_rescued", "species_lost", "genomes_new", "genomes_rescued", "unchanged", "improved", "altered", "altered_worse", "merged",
          "lost", "lost_from_start", "lost_rescued_by_refinement", "lost_but_species_present"]


def arm_rows(A, G, groups):
    rows = []
    for arm in [a for a in ARMS if a in set(A.arm)]:
        a, g = A[A.arm == arm].set_index("sample"), G[G.arm == arm]
        for s in EARLY + FRESH:
            if s in a.index: rows.append(dict(arm=arm, scope=s, samples=1, **{c: int(a.at[s, c]) for c in COUNTS}, species_across=int(a.at[s, "species"]), gained_species_across=int(a.at[s, "species_new"] + a.at[s, "species_rescued"]), **quality(g[g["sample"] == s])))
        for n, ss in groups.items():
            k = a[a.index.isin(ss)]; h = g[g["sample"].isin(ss)]; old = set(G.species_across[(G.arm == "R0") & G["sample"].isin(ss)])
            rows.append(dict(arm=arm, scope=n, samples=len(k), **{c: int(k[c].sum()) for c in COUNTS}, species_across=h.species_across.nunique(), gained_species_across=len(set(h.species_across) - old), **quality(h)))
    return rows


def refinement_rows(R, groups):
    r = R[R["set"] == "all"].drop(columns=["set", "d_cont_median"]); s = [c for c in r.columns if c not in ("sample", "arm", "rounds_max")]; rows = []
    for arm in ("F0", "F1", "R1", "R2d", "R2c"):
        a = r[r.arm == arm]
        rows += [dict(arm=arm, scope=x["sample"], **{c: x[c] for c in s}, rounds_max=x["rounds_max"]) for x in a.to_dict("records")]
        for n, ss in groups.items():
            k = a[a["sample"].isin(ss)]; rows.append(dict(arm=arm, scope=n, **{c: round(float(k[c].sum()), 2) if c.startswith("mbp") else int(k[c].sum()) for c in s}, rounds_max=int(k.rounds_max.max()) if len(k) else 0))
    return rows


def raw_timings(samples):
    t = pd.concat([pd.read_csv(f"{OUT}/{s}/timing.tsv", sep="\t").assign(sample=s) for s in samples], ignore_index=True)
    bad = t[t.rc != 0]; t = t[t.rc == 0].copy(); t["group"] = t.step.where(t.step.str.startswith("score_picks"), t.step + ":" + t.name.str.split("[.:_]", regex=True).str[0])
    t["group"] = t.group.str.replace(r"^(score_picks:R2[dc]|score_picks:[FR]\dn?)_.*", r"\1", regex=True); t["group"] = t.group.where(t.step != "score_candidates", "score_candidates:checkm2")
    return t, bad


def timing_rows(t):
    g = t.groupby(["sample", "group"], sort=False).agg(calls=("wall_s", "size"), wall_min=("wall_s", lambda v: round(v.sum() / 60, 1)), cpu_h=("cpu_s", lambda v: round(v.sum() / 3600, 2)), threads=("threads", "max"), max_process_gb=("max_process_gb", "max"), max_tree_gb=("max_tree_gb", "max"))
    return g.reset_index()


def stage_walls(samples):
    """Wall minutes of each stage from the sample's log. A stopped stage counts from its first start only if it finished in one go; `resumed`
    marks samples whose stage was started more than once (then the finishing part alone is given)."""
    rows = []
    for s in samples:
        txt = open(f"{OUT}/logs/{s}.log").read()
        for m in re.finditer(rf"{s} stage (\w+) finished in (\d+)s", txt): rows.append(dict(sample=s, stage=m[1], wall_min=round(int(m[2]) / 60, 1), resumed=len(re.findall(rf"{s} stage {m[1]}\n", txt)) > 1))
    return rows


def candidate_arm(t, samples):
    """The arm each candidate scoring belongs to: the arm whose stage it opens (F1, R1, R2_das, R2_cg in this order)."""
    out = {}
    for s in samples:
        k = t[t["sample"] == s].sort_values("start"); nxt = k[k.step == "refine"]
        for i, r in k[k.step == "score_candidates"].iterrows():
            later = nxt[nxt.start >= r.start]; out[i] = later.name.iloc[0].split(".")[0] if len(later) else ""
    return out


def time_39(have, sw, t, mags):
    """Hours per option on the five fresh samples, whose binning and scoring were timed too, scaled to 39 by production's DAS Tool bins.
    Binning: MetaBAT2, MaxBin2, CONCOCT of pool Q one after another, 4 threads. Scoring: CheckM2 on the raw bins >= 250 kb and GUNC on those
    >= 50% complete, 8 threads (its GUNC hits are reused by the refinement runs). Stage: refinement + choice as run here, 8 threads (two
    runs of 4). The pilot ran F1 before R1 and R1 before R2 and shares DIAMOND hits between them, so R1's stage would take longer alone; self
    (production's own bins, which filled the cache first) is listed for that. The R2 stage holds two second rounds (after R1_das and R1_cg)."""
    f = pd.read_csv(f"{BASE}/multi/fresh_timing.tsv", sep="\t"); ss = [s for s in FRESH if s in have]; f = f[f["sample"].isin(ss)]; w = pd.DataFrame(sw); rows = []
    if not ss: return rows
    f["scoring"] = f.step.str.contains("bins"); q = {}
    for s in ss:
        k = f[(f["sample"] == s) & f.scoring]; c, g = k[k.step.str.startswith("CheckM2")], k[k.step.str.startswith("GUNC")]                # order in the log: production sets, _Q sets, then GUNC on the rest
        m = lambda st: float(w[(w["sample"] == s) & (w.stage == st)].wall_min.iloc[0]); q[s] = dict(binning=f[(f["sample"] == s) & ~f.scoring].wall_min.sum(), binning_cpu_h=f[(f["sample"] == s) & ~f.scoring].cpu_h.sum(), score_prod=c.wall_min.iloc[0] + g.wall_min.iloc[0], score_Q=c.wall_min.iloc[1] + g.wall_min.iloc[1], **{x: m(x) for x in ("self", "F0", "F1", "R1", "R2")})
    d = pd.DataFrame(q).T; fac = sum(mags.values()) / sum(mags[s] for s in ss)
    opts = {"F0": ["binning", "score_Q", "F0"], "F1": ["binning", "score_prod", "score_Q", "F1"], "R1": ["score_prod", "R1"], "R2 (both second rounds)": ["binning", "score_prod", "score_Q", "R1", "R2"], "self (cache filled by production's bins)": ["self"]}
    for o, k in opts.items():
        v = d[k].sum(axis=1) / 60; rows.append(dict(option=o, parts="+".join(k), fresh_samples=len(ss), hours_per_sample_mean=round(v.mean(), 2), hours_per_sample_min=round(v.min(), 2), hours_per_sample_max=round(v.max(), 2), **{f"mean_min_{x}": round(d[x].mean(), 1) for x in k}, scale_factor=round(fac, 2), lane_hours_39=round(v.sum() * fac, 0), days_39_three_samples_at_once=round(v.sum() * fac / 3 / 24, 1)))
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument("--partial", action="store_true"); a = p.parse_args()
    C = {n: pd.read_csv(f"{OUT}/collected/{n}.tsv", sep="\t") for n in ("arms", "genomes", "fates", "refinement", "self_check")}
    have = [s for s in EARLY + FRESH if s in set(C["arms"]["sample"])]; miss = [s for s in EARLY + FRESH if s not in have]
    if miss and not a.partial: raise SystemExit(f"missing samples: {miss} (--partial to go on)")
    groups = {n: [s for s in ss if s in have] for n, ss in GROUPS.items()}; os.makedirs(RES, exist_ok=True)
    rows = arm_rows(C["arms"], C["genomes"], groups); T = table(f"{RES}/pilot_summary.tsv", rows); rf = refinement_rows(C["refinement"], groups); table(f"{RES}/pilot_refinement.tsv", rf)
    # checks between the tables
    for r in C["arms"].to_dict("records"):
        g = C["genomes"][(C["genomes"].arm == r["arm"]) & (C["genomes"]["sample"] == r["sample"])]; f = C["fates"][(C["fates"].arm == r["arm"]) & (C["fates"]["sample"] == r["sample"])]
        assert len(g) == r["kept"] and ((g.comp >= 50) & (g.cont < 10)).all(), r; assert len(f) == r["unchanged"] + r["improved"] + r["altered"] + r["merged"] + r["lost"], r
    G = C["genomes"]; k = {s: jread(f"{OUT}/{s}/prep.json") for s in have}
    assert all((G[(G.arm == "R0")].groupby("sample").size())[s] == k[s]["kept"] for s in have)
    t, bad = raw_timings(have); ca = candidate_arm(t, have); tr = timing_rows(t); table(f"{RES}/pilot_timings.tsv", tr.to_dict("records"))
    # cost of one sample per arm, and 39 samples scaled by their DAS Tool bins
    mags = {os.path.basename(d)[:-len(".combined_031")]: len(pd.read_csv(f"{d}/final/refine_summary.tsv", sep="\t", usecols=["mag"])) for d in glob.glob(f"{RUNS}/*.combined_031") if os.path.exists(f"{d}/final/refine_summary.tsv")}
    t["arm"] = [ca.get(i, "") if s == "score_candidates" else "" for i, s in zip(t.index, t.step)]; cost = []
    for arm, pre in STEPS.items():
        code = {"R2_das": "R2d", "R2_cg": "R2c"}.get(arm, arm); u = t[t.group.isin(pre) | ((t.step == "score_candidates") & (t.arm == code))]; w = u.groupby("sample")[["wall_s", "cpu_s"]].sum().reindex(have).fillna(0)
        f = sum(mags.values()) / sum(mags[s] for s in have)
        cost.append(dict(arm=arm, samples=len(have), wall_h_mean=round(w.wall_s.mean() / 3600, 2), wall_h_max=round(w.wall_s.max() / 3600, 2), cpu_h_mean=round(w.cpu_s.mean() / 3600, 2), cpu_h_max=round(w.cpu_s.max() / 3600, 2), max_tree_gb=float(u.max_tree_gb.max()),
                         scale_factor=round(f, 2), step_wall_h_39=round(w.wall_s.sum() / 3600 * f, 1), cpu_h_39=round(w.cpu_s.sum() / 3600 * f, 1)))
    table(f"{RES}/pilot_time_model.tsv", cost)
    t39 = time_39(have, stage_walls(have), t, mags); table(f"{RES}/pilot_time_39.tsv", t39)
    table(f"{RES}/pilot_gained.tsv", G[(G.cls != "existing")].drop(columns=["species"]).to_dict("records"), [c for c in G.columns if c != "species"])
    F = C["fates"]; table(f"{RES}/pilot_fates.tsv", F[F.fate != "unchanged"].drop(columns=["species"]).to_dict("records"), [c for c in F.columns if c != "species"]); sw = stage_walls(have); table(f"{RES}/pilot_stage_walls.tsv", sw)
    gc = f"{RES}/pilot_gunc_check.tsv"; gu = None
    if os.path.exists(gc):          # rf_gunc_check.py: gained genomes run again at GUNC's production settings
        z = pd.read_csv(gc, sep="\t"); n = G[G.cls != "existing"].merge(z[["sample", "hash", "pass_block20"]], on=["sample", "hash"], how="left"); bad20 = z[z.pass_block20.map(flag) == False]
        gu = dict(genomes=len(z), not_checked=int(n.drop_duplicates(["sample", "hash"]).pass_block20.isna().sum()), fail_at_block_2=len(bad20), failing=bad20[["sample", "hash", "bin", "comp", "cont", "css", "css_block20"]].to_dict("records"),
                  fail_by_arm={k: int((v.pass_block20.map(flag) == False).sum()) for k, v in n.groupby("arm", sort=False)})
    tree = {}
    for r in rows: tree.setdefault(r["arm"], {})[r["scope"]] = {c: v for c, v in r.items() if c not in ("arm", "scope")}
    doc = [l for l in __doc__.split("\n\n") if l.startswith(("Group rows", "Reads"))][-1].split("\n")
    jwrite(f"{RES}/pilot_summary.json", dict(written=time.strftime("%F %T %Z"), samples=dict(earlier_five=groups["earlier five"], fresh_five=groups["fresh five"], missing=miss), definitions=" ".join(doc), production={s: {c: k[s][c] for c in ("mags", "kept", "kept_from_start", "kept_by_refinement")} for s in have},
                                             self_check=C["self_check"].to_dict("records"), arms=tree, refinement=rf, timings=tr.to_dict("records"), stage_walls=sw, time_model=cost, time_39=t39, gunc_check=gu, das_bins_39=mags, failed_steps=bad[["sample", "step", "name", "start", "rc"]].to_dict("records")))
    with pd.option_context("display.width", 250, "display.max_columns", 60, "display.max_rows", 400):
        for n in GROUPS: print(f"\n== {n}: {groups[n]}"); print(T[T.scope == n].drop(columns=["scope"]).set_index("arm").T.to_string())
        print(pd.DataFrame(cost).to_string(index=False)); print(pd.DataFrame(t39).to_string(index=False)); print(C["self_check"].drop(columns=["bin"], errors="ignore").groupby("sample")[["contigs_equal", "bp_differing"]].sum().to_string()); print("failed steps:", len(bad))


if __name__ == "__main__": main()
