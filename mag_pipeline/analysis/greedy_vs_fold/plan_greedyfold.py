#!/usr/bin/env python
"""Plan of the greedy-vs-fold GEM test (README.md, design + amendment 1): the 200 organisms of
gem_flux_validation/data/main/plan.json, new arms per organism, the models to build.

Arms (one panel genome each, ranked by sha256("greedyfold-v1|<source>|<candidate>")):
  g_species  ANI to the source in [95.0, 99.8] (the species tier of the standing greedy genomes, step 0)
  g_genus    ANI to the source in [91.5, 95.0) (their genus tier)
             ANI = the source's 100%-complete synthetic MAG (c100_x0) against the panel, skani, from the
             MAG validation's stored hits (plan_lowc.load_source 'grid'; read-only).
             Amendment 2: only hits passing the MAG validation's own reliability gate count, AF_query >=
             mag_skani_hits.ANI_KNOBS["cov_min"] (15%); v1 had no gate and picked spurious hits (AF_query 0.02-0.15%).
  f_order    same order, another family      (panel lineage, selection_10k)
  f_class    same class, another order
  f_phylum   same phylum, another class
  f_family   = the main plan's null_family   (built in data/main)
  f_other    = the main plan's null_template (built in data/main)
f arms are planned only for organisms where a g arm answers (only they enter a comparison).
Candidates must be in the PGFam cache (read-only stream) and have a PATRIC genome dict: the shared
bvbrc_cache/kbase_genome_cache is READ only; a genome it lacks is fetched into PRIVATE_CACHE.
Output: OUT/plan.json (organisms: truth + main f_family/f_other + new arms; to_build = digests not built
in data/main).
"""
import collections
import hashlib
import json
import os
import sys
import time

GF = "/home/freiburger/Documents/prFBA/gem_flux_validation"
sys.path.insert(0, os.path.join(GF, "scripts"))
import plan as PL  # noqa: E402  (sets sys.path for mag_validation and the d100 scripts)
import plan_lowc as PLC  # noqa: E402
import gf_core as G  # noqa: E402

OUT = "/mnt/warm/greedy_vs_fold"
PRIVATE_CACHE = os.path.join(OUT, "genome_cache")
SALT = "greedyfold-v1"
BANDS = {"g_species": (95.0, 99.8), "g_genus": (91.5, 95.0)}
RANK_ARMS = {"f_order": ("order", "family"), "f_class": ("class", "order"), "f_phylum": ("phylum", "class")}
TOP_K = 30
from mag_skani_hits import ANI_KNOBS  # noqa: E402
AF_QUERY_MIN = 100 * ANI_KNOBS["cov_min"]   # skani AF in percent


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def rank(src, cand):
    return hashlib.sha256(f"{SALT}|{src}|{cand}".encode()).hexdigest()


def source_genome(gid):
    """PATRIC genome dict: the shared cache read-only, else fetched into PRIVATE_CACHE."""
    import build_synthetic_genomes as BSG
    shared = os.path.join(G.GENOME_CACHE, f"{gid}.json")
    if os.path.exists(shared):
        return BSG.load_source_genome(shared)
    return BSG.build_genome(str(gid), PRIVATE_CACHE, "fast")


def candidates(g, recs, hits):
    r = recs[g]
    out = {}
    h = [x for x in hits.get(f"{g}_c100_x0", []) if x["ref"] != g and x["af_query"] >= AF_QUERY_MIN]
    for arm, (lo, hi) in BANDS.items():
        c = sorted({x["ref"] for x in h if lo <= x["ani"] < hi or (arm == "g_species" and x["ani"] == hi)},
                   key=lambda x: rank(g, x))
        out[arm] = c
    for arm, (same, other) in RANK_ARMS.items():
        if not r.get(same):
            out[arm] = []
            continue
        out[arm] = sorted((x for x, v in recs.items() if x != g and v.get(same) == r.get(same)
                           and v.get(other) and r.get(other) and v.get(other) != r.get(other)),
                          key=lambda x: rank(g, x))
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(PRIVATE_CACHE, exist_ok=True)
    import pfunc_estimator as P
    main_plan = json.load(open(os.path.join(GF, "data/main/plan.json")))
    org = main_plan["organisms"]
    sample = sorted(org)
    recs, _s, _mag = PL.load_inputs()
    _want, _meta, hits = PLC.load_source(sample, "grid")
    cand = {g: candidates(g, recs, hits) for g in sample}
    store = P.PGFamStore()
    need = set(sample) | {x for c in cand.values() for v in c.values() for x in v[:TOP_K]}
    t = time.time()
    store.ensure(need)                      # read-only stream of the shared PGFam cache (fetch=False)
    log(f"PGFam store {len(store)} of {len(need)} genomes in {time.time() - t:.0f}s")
    built = {}
    for g in sample:
        r = json.load(open(os.path.join(GF, "data/main/rows", f"{g}.json")))
        built[g] = set(r.get("models") or {})
    fset_cache = {}

    def fset(x):
        if x not in fset_cache:
            fset_cache[x] = G.function_set(source_genome(x))
        return fset_cache[x]

    plan = {"meta": {"design": "mag_pipeline/analysis/greedy_vs_fold/README.md", "salt": SALT, "bands": BANDS,
                     "rank_arms": RANK_ARMS, "top_k": TOP_K, "af_query_min": AF_QUERY_MIN,
                     "pins": G.PINS, "prfba_head": G.git_head(PL.REPO),
                     "main_plan_meta": {k: main_plan["meta"][k] for k in ("salt", "n", "pool", "prfba_head")}},
            "organisms": {}}
    counts = collections.Counter()
    fetch_fail = []
    for i, g in enumerate(sample):
        o = org[g]
        T = store.get(g) or frozenset()
        arms = {"truth": o["arms"]["truth"], "f_family": dict(o["arms"]["null_family"], same_as="null_family"),
                "f_other": dict(o["arms"]["null_template"], same_as="null_template")}
        picks = {}
        for arm in ("g_species", "g_genus"):
            picks[arm] = next((x for x in cand[g][arm][:TOP_K] if store.get(x)), None)
        any_g = any(picks.values())
        if any_g:
            for arm in RANK_ARMS:
                picks[arm] = next((x for x in cand[g][arm][:TOP_K] if store.get(x)), None)
        for arm, x in picks.items():
            a = {"n_candidates": len(cand[g][arm])}
            if x is not None:
                try:
                    fns = fset(x)
                except Exception as exc:  # noqa: BLE001  (a failed fetch: the arm abstains, recorded)
                    fetch_fail.append((g, arm, x, f"{type(exc).__name__}: {exc}"))
                    x = None
            if x is None:
                a.update(reps=[], n=0, reason="no candidate in the band/rank with PGFams" if not fetch_fail
                         or fetch_fail[-1][:2] != (g, arm) else "genome fetch failed")
                arms[arm] = a
                counts[f"{arm}: abstained"] += 1
                continue
            U = store.get(x)
            k = len(T & U)
            ani = next((h["ani"] for h in hits.get(f"{g}_c100_x0", []) if h["ref"] == x), None)
            a.update(reps=[x], n=1, ani=ani, lineage={kk: recs.get(x, {}).get(kk) for kk in
                                                      ("phylum", "class", "order", "family", "genus", "species")},
                     pgfam={"truth": len(T), "pred": len(U), "inter": k,
                            "f1": (2 * k / (len(T) + len(U))) if (T or U) else None,
                            "recall": (k / len(T)) if T else None, "precision": (k / len(U)) if U else None},
                     weights="kn", fn_digest=G.fn_digest(fns), n_functions=len(fns))
            a["built_in_main"] = a["fn_digest"] in built[g]
            arms[arm] = a
            counts[f"{arm}: picked"] += 1
        plan["organisms"][g] = {k: o[k] for k in ("template", "stratum", "lineage")}
        plan["organisms"][g]["arms"] = arms
        plan["organisms"][g]["to_build"] = sorted({a["fn_digest"] for k, a in arms.items()
                                                   if k[:2] in ("g_", "f_") and k not in ("f_family", "f_other")
                                                   and a.get("fn_digest") and not a["built_in_main"]})
        if (i + 1) % 20 == 0:
            log(f"{i + 1}/{len(sample)} organisms planned")
    plan["meta"]["counts"] = dict(counts)
    plan["meta"]["fetch_failures"] = fetch_fail
    plan["meta"]["n_new_models"] = sum(len(o["to_build"]) for o in plan["organisms"].values())
    json.dump(plan, open(os.path.join(OUT, "plan.json"), "w"), indent=1)
    log(f"plan written: {plan['meta']['n_new_models']} new models; {dict(counts)}; "
        f"{len(fetch_fail)} fetch failures")


if __name__ == "__main__":
    main()
