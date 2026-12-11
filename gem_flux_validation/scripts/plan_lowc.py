#!/usr/bin/env python
"""Low-completeness extension of the GEM flux validation (Amendment 4, DESIGN.md; asked by Andrew on
2026-12-11 after the main results): the same 200 organisms, the MAG arm at every synthetic-MAG
completeness that has stored skani hits, down to 0.02%, so the MAG arm's GEM can be followed down
to the completeness at which it no longer beats the V4 arm's GEM.

Nothing is synthesized or searched here: the drafts' panel skani hits already exist.
  grid  main mag_validation grid, synth_mags.py (whole fragments): c90 c70 c50 c30
        (batches/ manifests/ hits/, tag <gid>_c<pct>_x0)
  lowc  low-completeness sweep, synth_mags.py: c25 c20 c15 c10 c7 c5 c3 c2 c1
        (lowc_batches/ lowc_manifests/ lowc_hits/)
  sub1  sub-1% sweep, synth_trunc.py (the overshooting fragment is cut, so realized size tracks the
        target): tc2 tc1 tc0.5 tc0.3 tc0.2 tc0.1 tc0.05 tc0.03 tc0.02
        (lowc_batches/ lowc_sub1/manifests/ lowc_sub1/hits/). tc2 and tc1 repeat 2% and 1% with the
        other take rule (a bridge between the two generators).
The 100% draft is the main run's (c100_x0).

Exclusion regimes (lowc_sub1/REPORT.md):
  gemrun     score_mag.exclude_hits, the main run's regime (source, its taxon, ANI >= 95 to THIS draft)
  fixed      gemrun + the references the source's own 100% draft finds at ANI >= 95
             (lowc_sub1/excl_c100ani95.json): a few-kb draft can read a same-species reference below
             95 and keep it. Equal to gemrun at 100% by construction (checked). PRIMARY.
  v4matched  fixed + the panel genomes the source's V4 exclude_0.987 cell removed (excl_v4.json), so
             the MAG arm loses what the V4 arm lost. SENSITIVITY (its 100% picks differ from the main
             run's, so its own c100 arm is planned too).

Per arm (name mag_<regime>_<tag>): reps (select_representatives, as plan.recompute_mag), tier,
completeness_actual, src_bp, PGFam gene capture, k/n weights (the MAG pipeline ships pfunc=None),
fn_digest and n_functions (the model cache key: the model is a function of the function set).
Checks: gemrun c100 and c50 reps equal the main plan's (200/200 each); fixed c100 equals gemrun c100.
Output: data/lowc/plan.json (organisms with truth + the main V4 arm + every new arm; the build list is
every (organism, digest) not already built in data/main).
"""
import argparse
import collections
import csv
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import plan as PL  # noqa: E402  (sets sys.path for mag_validation and the d100 scripts)
import gf_core as G  # noqa: E402

MV = PL.MV
SUB1 = f"{MV}/lowc_sub1"
SOURCES = {   # name: (batch dir, manifest dir, hits dir, tags)
    "grid": (f"{MV}/batches", f"{MV}/manifests", f"{MV}/hits",
             ["c100_x0", "c90_x0", "c70_x0", "c50_x0", "c30_x0"]),
    "lowc": (f"{MV}/lowc_batches", f"{MV}/lowc_manifests", f"{MV}/lowc_hits",
             [f"c{c}_x0" for c in (25, 20, 15, 10, 7, 5, 3, 2, 1)]),
    "sub1": (f"{MV}/lowc_batches", f"{SUB1}/manifests", f"{SUB1}/hits",
             [f"tc{c}_x0" for c in ("2", "1", "0.5", "0.3", "0.2", "0.1", "0.05", "0.03", "0.02")]),
}
REGIMES = ("gemrun", "fixed", "v4matched")
PRIMARY_REGIME = "fixed"


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def load_source(sample, src):
    bdir, mdir, hdir, tags = SOURCES[src]
    want = {f"{g}_{t}": (g, t) for g in sample for t in tags}
    batch_of = {}
    for b in sorted(os.listdir(bdir)):
        for line in open(f"{bdir}/{b}"):
            batch_of[line.strip()] = b
    meta, hits = {}, collections.defaultdict(list)
    for b in sorted({batch_of[g] for g in sample}):
        for r in json.load(open(f"{mdir}/{b}.json"))["rows"]:
            if r["mag"] in want:
                meta[r["mag"]] = r
        with open(f"{hdir}/{b}.tsv") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                q = os.path.basename(row["Query_file"])[:-4]
                if q in want:
                    hits[q].append(dict(ref=os.path.basename(row["Ref_file"])[:-4],
                                        ani=float(row["ANI"]),
                                        af_query=float(row["Align_fraction_query"]),
                                        af_ref=float(row["Align_fraction_ref"])))
    return want, meta, hits


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--main", default=f"{PL.REPO}/gem_flux_validation/data/main")
    ap.add_argument("--out", default=f"{PL.REPO}/gem_flux_validation/data/lowc")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    import score_mag as SM
    import select_references as SR
    import pfunc_estimator as P
    from mag_skani_hits import ANI_KNOBS
    main_plan = json.load(open(f"{args.main}/plan.json"))
    org = main_plan["organisms"]
    sample = sorted(org)
    extra = {"gemrun": {}, "fixed": {}, "v4matched": {}}
    c100x = {g: set(v) for g, v in json.load(open(f"{SUB1}/excl_c100ani95.json")).items()}
    v4x = {g: set(v) for g, v in json.load(open(f"{SUB1}/excl_v4.json")).items()}
    for g in sample:
        extra["fixed"][g] = c100x.get(g, set())
        extra["v4matched"][g] = c100x.get(g, set()) | v4x.get(g, set())
    pgf = SM.load_pgfams()
    picks = {}          # (g, regime, tag) -> dict
    tag_src = {}
    for src in SOURCES:
        want, meta, hits = load_source(sample, src)
        log(f"{src}: {len(meta)}/{len(want)} drafts in the manifests, {len(hits)} with hits")
        for q, (g, t) in want.items():
            tag_src[t] = src
            m = meta.get(q)
            for rg in REGIMES:
                if m is None:
                    picks[(g, rg, t)] = {"reps": [], "outcome": "no_draft"}
                    continue
                drop = extra[rg].get(g, set())
                pool = [h for h in SM.exclude_hits(hits.get(q, []), g, SM.src_taxon(g))
                        if h["ref"] not in drop]
                rec, _b = SM.build_record(q, pool, m["src_bp"] + m["contam_bp"])
                sel = SR.select_representatives(rec, knobs=ANI_KNOBS,
                                                gene_provider=lambda x: set(pgf.get(x) or ()))
                reps = [str(x["genome_id"]) for x in (sel.get("selected") or [])]
                picks[(g, rg, t)] = {"reps": reps, "tier": sel.get("tier"),
                                     "completeness_target": m.get("completeness_target"),
                                     "completeness_actual": m.get("completeness_actual"),
                                     "src_bp": m["src_bp"], "n_hits": len(hits.get(q, [])),
                                     "n_hits_after_exclusion": len(pool),
                                     "outcome": "ok" if reps else "abstained"}
    checks = {}
    for t, arm in (("c100_x0", "mag_c100_excl"), ("c50_x0", "mag_c50_excl")):
        checks[f"gemrun_{t}_equals_main_{arm}"] = sum(
            picks[(g, "gemrun", t)]["reps"] == org[g]["arms"][arm]["reps"] for g in sample)
    checks["fixed_c100_equals_gemrun_c100"] = sum(
        picks[(g, "fixed", "c100_x0")]["reps"] == picks[(g, "gemrun", "c100_x0")]["reps"] for g in sample)
    log("checks", checks)
    assert checks["gemrun_c100_x0_equals_main_mag_c100_excl"] == len(sample)
    assert checks["gemrun_c50_x0_equals_main_mag_c50_excl"] == len(sample)
    assert checks["fixed_c100_equals_gemrun_c100"] == len(sample)

    need = {x for v in picks.values() for x in v["reps"]} | set(sample)
    store = P.PGFamStore()
    store.ensure(need)
    log(f"{len(need)} genomes: fetching source dicts")
    srcs = {g: G.source_genome(g) for g in sorted(need)}
    fset = {g: G.function_set(srcs[g]) for g in srcs}

    # main-run digests already built per organism
    built = {}
    for g in sample:
        r = json.load(open(f"{args.main}/rows/{g}.json"))
        built[g] = set(r.get("models") or {})
    plan = {"meta": {"amendment": 4, "regimes": REGIMES, "primary_regime": PRIMARY_REGIME,
                     "sources": {k: {"dirs": v[:3], "tags": v[3]} for k, v in SOURCES.items()},
                     "checks": checks, "pins": G.PINS, "prfba_head": G.git_head(PL.REPO),
                     "main_plan_meta": {k: main_plan["meta"][k] for k in ("salt", "n", "pool",
                                                                          "prfba_head")}},
            "organisms": {}}
    n_new = 0
    for g in sample:
        o = org[g]
        T = store.get(g) or frozenset()
        arms = {"truth": o["arms"]["truth"], "s16_v4_excl": o["arms"]["s16_v4_excl"]}
        for (gg, rg, t), v in picks.items():
            if gg != g:
                continue
            a = {"reps": v["reps"], "n": len(v["reps"]), "regime": rg, "tag": t, "source": tag_src[t],
                 **{k: v.get(k) for k in ("tier", "completeness_target", "completeness_actual",
                                          "src_bp", "n_hits", "n_hits_after_exclusion", "outcome")},
                 "weights": "kn"}
            if v["reps"]:
                U = frozenset().union(*(store.get(x) or frozenset() for x in v["reps"]))
                i = len(T & U)
                a["pgfam"] = {"truth": len(T), "pred": len(U), "inter": i,
                              "f1": (2 * i / (len(T) + len(U))) if (T or U) else None,
                              "recall": (i / len(T)) if T else None,
                              "precision": (i / len(U)) if U else None}
                fns = set().union(*(fset[x] for x in v["reps"]))
                a["fn_digest"] = G.fn_digest(fns)
                a["n_functions"] = len(fns)
                a["built_in_main"] = a["fn_digest"] in built[g]
            else:
                a["reason"] = v["outcome"]
            arms[f"mag_{rg}_{t}"] = a
        plan["organisms"][g] = {k: o[k] for k in ("template", "stratum", "lineage")}
        plan["organisms"][g]["arms"] = arms
        new = {a["fn_digest"] for k, a in arms.items() if k.startswith("mag_") and a.get("fn_digest")
               and not a["built_in_main"]}
        plan["organisms"][g]["to_build"] = sorted(new)
        n_new += len(new)
    plan["meta"]["n_new_models"] = n_new
    plan["meta"]["n_organisms_to_run"] = sum(bool(o["to_build"]) for o in plan["organisms"].values())
    json.dump(plan, open(f"{args.out}/plan.json", "w"), indent=1)
    # summary per regime x tag
    tags = [t for s in SOURCES.values() for t in s[3]]
    for rg in REGIMES:
        for t in tags:
            arms = [plan["organisms"][g]["arms"][f"mag_{rg}_{t}"] for g in sample]
            ok = [a for a in arms if a["reps"]]
            same = sum(a["reps"] == plan["organisms"][g]["arms"][f"mag_{rg}_c100_x0"]["reps"]
                       for g, a in zip(sample, arms) if a["reps"])
            nb = sum(not a["built_in_main"] for a in ok)
            print(f"{rg:9s} {t:9s} answer {len(ok):3d}  same-as-own-c100 {same:3d}  "
                  f"not built in main {nb:3d}")
    log(f"plan written: {n_new} new models over {plan['meta']['n_organisms_to_run']} organisms")


if __name__ == "__main__":
    main()
