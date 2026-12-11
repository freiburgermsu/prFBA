#!/usr/bin/env python
"""Post-hoc (2026-12-10, asked after the results): at which MAG completeness would the MAG arm's
GEM fall to the V4 arm's level? The MAG arm's GEM is a function of its picks (the reference
genomes merged into the probabilistic genome), so for each of the 200 sampled organisms this
recomputes the picks at every synthetic-MAG completeness tier that exists (main grid 90/70/50/30%,
low-completeness sweep 25..1%; 0% contamination, self-exclusion) with the same code path as
plan.recompute_mag, and compares them with the 100% picks the GEM run used. Identical picks mean
an identical model, hence identical GEM scores. Changed picks get their PGFam gene capture.
Writes data/main/mag_lowc_picks.json. No GEM is built here.
"""
import collections
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import plan as PL  # noqa: E402  (sets sys.path for mag_validation and the d100 scripts)

MV = PL.MV
TIERS = [("main", t) for t in ("c90_x0", "c70_x0", "c50_x0", "c30_x0")] + \
        [("lowc", f"c{c}_x0") for c in (25, 20, 15, 10, 7, 5, 3, 2, 1)]
DIRS = {"main": ("batches", "manifests", "hits"), "lowc": ("lowc_batches", "lowc_manifests", "lowc_hits")}


def picks_for(sample, src, tiers):
    import score_mag as SM
    import select_references as SR
    from mag_skani_hits import ANI_KNOBS
    pgf = SM.load_pgfams()
    bdir, mdir, hdir = DIRS[src]
    want = {f"{g}_{t}": (g, t) for g in sample for t in tiers}
    batch_of = {}
    for b in sorted(os.listdir(f"{MV}/{bdir}")):
        for line in open(f"{MV}/{bdir}/{b}"):
            batch_of[line.strip()] = b
    meta, hits = {}, collections.defaultdict(list)
    for b in sorted({batch_of[g] for g in sample if g in batch_of}):
        for r in json.load(open(f"{MV}/{mdir}/{b}.json"))["rows"]:
            if r["mag"] in want:
                meta[r["mag"]] = r
        with open(f"{MV}/{hdir}/{b}.tsv") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                q = os.path.basename(row["Query_file"])[:-4]
                if q in want:
                    hits[q].append(dict(ref=os.path.basename(row["Ref_file"])[:-4],
                                        ani=float(row["ANI"]),
                                        af_query=float(row["Align_fraction_query"]),
                                        af_ref=float(row["Align_fraction_ref"])))
    out = {}
    for q, (g, t) in want.items():
        if q not in meta:
            out[(g, t)] = None          # no synthetic MAG at this tier for g
            continue
        m = meta[q]
        pool = SM.exclude_hits(hits.get(q, []), g, SM.src_taxon(g))
        rec, _b = SM.build_record(q, pool, m["src_bp"] + m["contam_bp"])
        sel = SR.select_representatives(rec, knobs=ANI_KNOBS,
                                        gene_provider=lambda x: set(pgf.get(x) or ()))
        out[(g, t)] = {"reps": [str(x["genome_id"]) for x in (sel.get("selected") or [])],
                       "completeness_actual": m.get("completeness_actual"),
                       "src_bp": m["src_bp"]}
    return out


def main():
    import pfunc_estimator as P
    plan = json.load(open(f"{PL.REPO}/gem_flux_validation/data/main/plan.json"))
    org = plan["organisms"]
    sample = sorted(org)
    res = {}
    for src in ("main", "lowc"):
        res.update(picks_for(sample, src, [t for s, t in TIERS if s == src]))
    # check: the c50 recompute must equal the GEM run's c50 picks
    c50 = sum(res[(g, "c50_x0")]["reps"] == org[g]["arms"]["mag_c50_excl"]["reps"] for g in sample)
    store = P.PGFamStore()
    need = {x for v in res.values() if v for x in v["reps"]} | set(sample)
    store.ensure(need)
    rows, summary = [], {}
    for _s, t in TIERS:
        c = collections.Counter()
        f1s = []
        for g in sample:
            base = org[g]["arms"]["mag_c100_excl"]["reps"]
            v = res[(g, t)]
            if v is None:
                c["no_mag"] += 1
                continue
            reps = v["reps"]
            if not reps:
                k = "abstain"
            elif reps == base:
                k = "identical"
            elif reps[0] == base[0]:
                k = "same_anchor"
            else:
                k = "new_anchor"
            c[k] += 1
            f1 = None
            if reps:
                T = store.get(g) or frozenset()
                U = frozenset().union(*(store.get(x) or frozenset() for x in reps))
                f1 = 2 * len(T & U) / (len(T) + len(U)) if (T or U) else None
            rows.append({"genome_id": g, "tier": t, "class": k, "n": len(reps), "reps": reps, "f1": f1,
                         "f1_c100": org[g]["arms"]["mag_c100_excl"]["pgfam"]["f1"],
                         "f1_v4": org[g]["arms"]["s16_v4_excl"]["pgfam"]["f1"],
                         "completeness_actual": v["completeness_actual"]})
        summary[t] = dict(c)
    json.dump({"c50_recompute_equals_gem_run": f"{c50}/{len(sample)}", "summary": summary,
               "rows": rows}, open(f"{PL.REPO}/gem_flux_validation/data/main/mag_lowc_picks.json", "w"),
              indent=1)
    print("c50 recompute equals GEM run:", c50, "/", len(sample))
    for t, c in summary.items():
        print(t, c)


if __name__ == "__main__" and sys.argv[1:] != ["bounds"]:
    main()


# ---- second pass: what the picks imply for the GEM scores (reads mag_lowc_picks.json) ----
# python mag_lowc_picks.py bounds
# Per tier, the paired MAG-vs-V4 comparison on the three primary readouts, organisms where both
# arms have a score. An organism's MAG score at the tier is
#   identical picks              -> its 100% MAG score (same function set, same model)
#   changed picks already built  -> the real score of the built arm with exactly those reps
#   changed picks not built      -> 0, the readout's lowest possible value
# The last makes each row a FLOOR (a guarantee that holds whatever those models score), not an
# estimate; abstaining organisms (no picks) are left out, as in the main comparison.
METRICS = ("biolog_jaccard", "flux_glc_internal", "flux_glc_exchange")


def bounds():
    import statistics as st
    from scipy.stats import wilcoxon
    base = f"{PL.REPO}/gem_flux_validation/data/main"
    org = json.load(open(f"{base}/plan.json"))["organisms"]
    d = json.load(open(f"{base}/mag_lowc_picks.json"))
    cells = collections.defaultdict(dict)
    for r in csv.DictReader(open(f"{base}/cells.csv")):
        cells[r["genome_id"]][r["arm"]] = r

    def val(r, m):
        try:
            return float(r[m]) if r and r.get("status") == "ok" else None
        except (TypeError, ValueError):
            return None
    floor = {m: 0.0 for m in METRICS}     # each readout's lowest possible value (all are in [0, 1])
    built = {g: {tuple(a["reps"]): arm for arm, a in o["arms"].items() if a["reps"]}
             for g, o in org.items()}
    rows = collections.defaultdict(dict)
    for r in d["rows"]:
        rows[r["tier"]][r["genome_id"]] = r
    # direct evidence: organisms whose 50% picks differ and both MAG arms were scored
    c50 = {m: collections.Counter() for m in METRICS}
    for g, o in org.items():
        a, b = o["arms"]["mag_c100_excl"]["reps"], o["arms"]["mag_c50_excl"]["reps"]
        if b and a != b:
            for m in METRICS:
                x, y = val(cells[g].get("mag_c100_excl"), m), val(cells[g].get("mag_c50_excl"), m)
                if x is not None and y is not None:
                    c50[m]["higher" if y > x + 1e-9 else "lower" if y < x - 1e-9 else "equal"] += 1
    out = {"floor": floor, "changed_c50_vs_c100": {m: dict(c) for m, c in c50.items()}, "tiers": {}}
    for t in ["c100_x0"] + list(rows):
        out["tiers"][t] = {}
        for m in METRICS:
            mag, v4, n_floor, n_real = [], [], 0, 0
            for g in org:
                bv = val(cells[g].get("s16_v4_excl"), m)
                if bv is None:
                    continue
                if t == "c100_x0":
                    av = val(cells[g].get("mag_c100_excl"), m)
                else:
                    r = rows[t].get(g)
                    if r is None or not r["reps"]:
                        continue
                    arm = built[g].get(tuple(r["reps"]))
                    if arm is not None:
                        av = val(cells[g].get(arm), m)
                        n_real += r["class"] != "identical"
                    else:
                        av, n_floor = floor[m], n_floor + 1
                if av is None:
                    continue
                mag.append(av)
                v4.append(bv)
            dif = [x - y for x, y in zip(mag, v4)]
            out["tiers"][t][m] = {
                "n": len(mag), "n_changed_real": n_real, "n_changed_floor": n_floor,
                "mag_median": st.median(mag), "v4_median": st.median(v4),
                "median_diff": st.median(dif), "mean_diff": st.mean(dif),
                "wilcoxon_p": float(wilcoxon(mag, v4).pvalue) if any(dif) else 1.0}
    json.dump(out, open(f"{base}/mag_lowc_bounds.json", "w"), indent=1)
    print("floor", floor)
    print("changed 50% picks, real score vs own 100% score:", out["changed_c50_vs_c100"])
    for t, mm in out["tiers"].items():
        print(t, " | ".join(f"{m.split('_', 1)[1][:8]} n={x['n']} (floor {x['n_changed_floor']}, real "
                            f"{x['n_changed_real']}) {x['mag_median']:.3f}/{x['v4_median']:.3f} "
                            f"d={x['median_diff']:+.3f} p={x['wilcoxon_p']:.1e}" for m, x in mm.items()))


if __name__ == "__main__" and sys.argv[1:] == ["bounds"]:
    bounds()
