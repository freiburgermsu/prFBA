#!/usr/bin/env python
"""Freeze the GEM flux validation's sample and arms (written BEFORE any probabilistic-genome
model is built; see ../DESIGN.md).

Pool: organisms of the 10,000-organism stratified panel (region_validation_d100/data/
selection_10k.json) for which, under self-exclusion, BOTH 16S arms answered
(FullLength16S and V4, exclude_0.987, the shipped exact-tie union with P3 as the builders run
it: region_validation_d100/picrust2_comparison/data/prfba_selection.json) AND the 100%-complete,
0%-contaminated synthetic MAG resolved (mag_validation/out/mag_cells_all.csv, regime exclude,
panel skani sketch). The pool is therefore conditioned on all three answering, which is stated
wherever a number from it is quoted.

Sample: bacteria proportionally stratified by (template, V4 exclude_0.987 selection size 1 | 2 |
>=3), ranked inside each stratum by sha256("gemflux-v1|" + genome_id); every pool archaeon is
added as its own stratum (too few for inference; reported separately).

Arms per organism (reps = the genomes merged into the probabilistic genome):
  truth          [source genome]
  s16_fl_excl    FullLength16S, exclude_0.987   (primary 16S arm)
  s16_v4_excl    V4, exclude_0.987              (primary 16S arm)
  s16_fl_incl    FullLength16S, include         (near-ceiling)
  s16_v4_incl    V4, include                    (near-ceiling)
  mag_c100_excl  synthetic MAG 100% complete, 0% contamination, exclude (ANI 95)
  mag_c50_excl   synthetic MAG 50% complete, 0% contamination, exclude
  null_family    one other panel genome of the source's family, another genus (rank sha256)
  null_template  one other panel genome on the same template, another phylum (rank sha256)
16S reps are recomputed from the 100-hit records with the shipped selector and checked against
prfba_selection.json; MAG picks are recomputed from the stored panel skani hits with
score_mag's functions and checked against the stored anchor and n_selected.

prFBA weights (only the objective reads them; the model is a function of the function set):
k/n over the reps (the merge), replaced for 16S arms with >= 2 reps by the shipped E3 estimate
computed leak-free as the 10k-panel gate does (neighbours from the arm's own hit record; clade
prior anchored on the first rep with the source genome and its species excluded under
exclusion). MAG arms keep k/n, as the MAG pipeline ships (pfunc=None).

Gene capture: PGFam F1 of the exact reps against the source (bvbrc_cache/
genome_gene_families.json), so GEM agreement can be read against gene capture per cell.
"""
import argparse
import collections
import csv
import hashlib
import json
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gf_core as G  # noqa: E402

REPO = G.REPO
RV = f"{REPO}/region_validation_d100"
MV = f"{REPO}/mag_validation"
for p in (MV, f"{REPO}/region_validation_d100/scripts"):   # d100 tree first: _common.PATHS
    if p not in sys.path:
        sys.path.insert(0, p)
SALT = "gemflux-v1"
ARMS = ("truth", "s16_fl_excl", "s16_v4_excl", "s16_fl_incl", "s16_v4_incl",
        "mag_c100_excl", "mag_c50_excl", "null_family", "null_template")
# The committed run (069a531) gave E3 weights to 16S arms with >= 2 selected reps: the then
# pfunc_estimator.MIN_N. MIN_N is 1 since 2026-12-17 (E3 at every selection size); this
# harness keeps 2 as its own default so plan.json and the per-cell "shipped" prFBA values
# reproduce that run (an n = 1 flux test opts in with --e3-min-n 1; E3_N1_FLUX_PREDECLARE.md).
E3_MIN_N_COMMITTED = 2
S16 = {"s16_fl_excl": ("FullLength16S", "exclude_0.987"), "s16_v4_excl": ("V4", "exclude_0.987"),
       "s16_fl_incl": ("FullLength16S", "include"), "s16_v4_incl": ("V4", "include")}
MAGA = {"mag_c100_excl": "c100_x0", "mag_c50_excl": "c50_x0"}


def rank(gid, salt=SALT):
    return hashlib.sha256(f"{salt}|{gid}".encode()).hexdigest()


def nstrat(n):
    return "1" if n <= 1 else ("2" if n == 2 else ">=3")


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def load_inputs():
    sel = json.load(open(f"{RV}/data/selection_10k.json"))["genomes"]
    recs = {g["genome_id"]: g for g in sel}
    s = json.load(open(f"{RV}/picrust2_comparison/data/prfba_selection.json"))
    mag = collections.defaultdict(dict)
    for r in csv.DictReader(open(f"{MV}/out/mag_cells_all.csv")):
        if r["contamination"] == "0" and r["completeness"] in ("1.0", "0.5"):
            mag[r["genome_id"]][(r["completeness"], r["regime"])] = r
    return recs, s, mag


def build_pool(recs, s, mag):
    def ok16(g):
        return all((s.get(f"{g}__{reg}", {}).get("exclude_0.987") or {}).get("reps")
                   for reg in ("FullLength16S", "V4"))

    def okmag(g):
        m = mag.get(g, {}).get(("1.0", "exclude"))
        return bool(m and m["outcome"] == "ok" and m["anchor"])
    return sorted(g for g in recs if ok16(g) and okmag(g))


def draw(pool, recs, s, n_bact):
    import phenotype_arm as pa
    strata = collections.defaultdict(list)
    for g in pool:
        tk = pa.template_for(recs[g])
        n = s[f"{g}__V4"]["exclude_0.987"]["n_selected"]
        strata[("archaea", "all") if tk == "archaea" else (tk, nstrat(n))].append(g)
    bact = {k: v for k, v in strata.items() if k[0] != "archaea"}
    tot = sum(len(v) for v in bact.values())
    # largest-remainder proportional allocation
    raw = {k: n_bact * len(v) / tot for k, v in bact.items()}
    alloc = {k: int(x) for k, x in raw.items()}
    for k in sorted(raw, key=lambda k: -(raw[k] - alloc[k]))[:n_bact - sum(alloc.values())]:
        alloc[k] += 1
    picks = []
    for k in sorted(bact):
        picks += [(g, k) for g in sorted(bact[k], key=rank)[:alloc[k]]]
    for g in sorted(strata.get(("archaea", "all"), []), key=rank):
        picks.append((g, ("archaea", "all")))
    return picks, {"|".join(k): {"pool": len(v), "drawn": alloc.get(k, len(v))}
                   for k, v in sorted(strata.items())}


def null_picks(src, recs, pool_set):
    """null_family: another panel genome of the source's family and another genus;
    null_template: another panel genome on the same template, another phylum. Both ranked by
    sha256(salt|src|candidate); candidates must be in the PGFam cache (checked by caller)."""
    import phenotype_arm as pa
    r = recs[src]
    tk = pa.template_for(r)
    fam = [g for g, x in recs.items() if g != src and x.get("family") == r.get("family")
           and r.get("family") and x.get("genus") != r.get("genus")]
    tpl = [g for g, x in recs.items() if g != src and pa.template_for(x) == tk
           and x.get("phylum") != r.get("phylum")]
    key = lambda g: rank(f"{src}|{g}", SALT + "-null")  # noqa: E731
    return sorted(fam, key=key), sorted(tpl, key=key)


def stream_hits(keys):
    import ijson
    import score_genecap as SG  # noqa: F401  (adds region_validation scripts' deps)
    from _common import PATHS
    assert "/region_validation_d100/" in PATHS.hits_json, PATHS.hits_json
    out = {}
    with open(PATHS.hits_json, "rb") as fh:
        for k, v in ijson.kvitems(fh, "", use_float=True):
            if k in keys:
                out[k] = v
                if len(out) == len(keys):
                    break
    return out


def recompute_16s(sample, hits, s, gene_counts):
    import score_genecap as SG
    import select_references as SR
    gcf = lambda g: gene_counts.get(str(g))  # noqa: E731
    res, checks = {}, {"match": 0, "n": 0, "mismatch": []}
    for g in sample:
        tid = SG._src_taxon_id(g)
        for arm, (reg, mode) in S16.items():
            k = f"{g}__{reg}"
            hr = hits[k]
            if mode == "include":
                rec = hr
            else:
                rec, _n = SG.exclude_self_record(hr, g, tid, 0.987)
            sel = SR.select_representatives(rec, gene_count_fn=gcf)
            reps = SG.selected_rep_gids(sel)
            stored = s[k][mode]
            ok = reps == list(stored.get("reps") or [])
            checks["n"] += 1
            checks["match"] += ok
            if not ok:
                checks["mismatch"].append({"key": k, "mode": mode, "recomputed": reps,
                                           "stored": stored.get("reps")})
            res[(g, arm)] = {"reps": reps, "n": len(reps), "tier": sel.get("tier"),
                             "record": rec, "best_identity": rec.get("best_identity")}
    return res, checks


def recompute_mag(sample, mag):
    import score_mag as SM
    import select_references as SR
    from mag_skani_hits import ANI_KNOBS
    pgf = SM.load_pgfams()
    want = {f"{g}_{t}": (g, t) for g in sample for t in MAGA.values()}
    batch_of = {}
    for b in sorted(os.listdir(f"{MV}/batches")):
        for line in open(f"{MV}/batches/{b}"):
            batch_of[line.strip()] = b
    meta, hits = {}, collections.defaultdict(list)
    for b in sorted({batch_of[g] for g in sample}):
        for r in json.load(open(f"{MV}/manifests/{b}.json"))["rows"]:
            if r["mag"] in want:
                meta[r["mag"]] = r
        with open(f"{MV}/hits/{b}.tsv") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                q = os.path.basename(row["Query_file"])[:-4]
                if q in want:
                    hits[q].append(dict(ref=os.path.basename(row["Ref_file"])[:-4],
                                        ani=float(row["ANI"]),
                                        af_query=float(row["Align_fraction_query"]),
                                        af_ref=float(row["Align_fraction_ref"])))
    res, checks = {}, {"match": 0, "n": 0, "mismatch": []}
    for g in sample:
        for arm, tier in MAGA.items():
            q = f"{g}_{tier}"
            m = meta[q]
            pool = SM.exclude_hits(hits.get(q, []), g, SM.src_taxon(g))
            rec, _b = SM.build_record(q, pool, m["src_bp"] + m["contam_bp"])
            sel = SR.select_representatives(rec, knobs=ANI_KNOBS,
                                            gene_provider=lambda x: set(pgf.get(x) or ()))
            picks = [str(x["genome_id"]) for x in (sel.get("selected") or [])]
            st = mag[g].get(("1.0" if tier == "c100_x0" else "0.5", "exclude"))
            stored_anchor = (st or {}).get("anchor") or ""
            stored_n = int((st or {}).get("n_selected") or 0)
            ok = (picks[0] if picks else "") == stored_anchor and len(picks) == stored_n
            checks["n"] += 1
            checks["match"] += ok
            if not ok:
                checks["mismatch"].append({"mag": q, "picks": picks, "stored_anchor": stored_anchor,
                                           "stored_n": stored_n})
            res[(g, arm)] = {"reps": picks, "n": len(picks), "tier": sel.get("tier"),
                             "outcome": (st or {}).get("outcome"),
                             "completeness_actual": m.get("completeness_actual"),
                             "best_ani": (st or {}).get("best_ani")}
    return res, checks


def first_carrier_pgfams(reps, sources):
    """Per function string: the PGFam alias(es) of its FIRST carrier (reps order, feature
    order) -- the alias the production merge copies onto the merged feature -- else the
    union over every source CDS with that function (resolve_feature_pgfams' product_match)."""
    import pfunc_estimator as P
    own, prod = {}, collections.defaultdict(set)
    for g in reps:
        for f in sources[g].get("features") or ():
            pg = P._pgfam_aliases(f)
            for fn in P._functions(f):
                if fn not in own:
                    own[fn] = set(pg)
                if pg:
                    prod[fn] |= pg
    return {fn: (own[fn] or prod.get(fn) or set()) for fn in own}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-bacteria", type=int, default=195)
    ap.add_argument("--fetch-workers", type=int, default=4)
    ap.add_argument("--e3-min-n", type=int, default=E3_MIN_N_COMMITTED,
                    help="16S arms with at least this many selected reps get E3 weights, the rest "
                         f"k/n (default {E3_MIN_N_COMMITTED}: the committed run; an n = 1 flux test "
                         "opts in with --e3-min-n 1)")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    os.makedirs(os.path.join(args.out, "weights"), exist_ok=True)
    import pfunc_estimator as P
    import score_genecap as SG  # noqa: F401
    recs, s, mag = load_inputs()
    pool = build_pool(recs, s, mag)
    picks, strata = draw(pool, recs, s, args.n_bacteria)
    sample = [g for g, _ in picks]
    log(f"pool {len(pool)}; sample {len(sample)}; strata {json.dumps(strata)}")

    # PGFam store: sources, every hit genome of the sampled 16S records, null candidates
    keys = {f"{g}__{reg}" for g in sample for reg in ("FullLength16S", "V4")}
    t = time.time()
    hits = stream_hits(keys)
    log(f"hits {len(hits)}/{len(keys)} records streamed in {time.time() - t:.0f}s")
    cand = {str(h["genome_id"]) for v in hits.values() for h in v["top20"]}
    nulls = {g: null_picks(g, recs, set(pool)) for g in sample}
    null_cands = {c for fam, tpl in nulls.values() for c in fam[:20] + tpl[:20]}
    store = P.PGFamStore()
    t = time.time()
    store.ensure(set(sample) | cand | null_cands)
    gene_counts = {g: len(store.get(g) or ()) for g in cand}
    gene_counts = {g: n for g, n in gene_counts.items() if n}
    log(f"PGFam store {len(store)} genomes in {time.time() - t:.0f}s")

    arms16, chk16 = recompute_16s(sample, hits, s, gene_counts)
    log(f"16S recompute: {chk16['match']}/{chk16['n']} rep lists equal prfba_selection.json")
    armsmag, chkmag = recompute_mag(sample, mag)
    log(f"MAG recompute: {chkmag['match']}/{chkmag['n']} equal the stored anchor + n_selected")

    plan = {"meta": {"salt": SALT, "pool": len(pool), "n": len(sample), "strata": strata,
                     "checks": {"s16_vs_prfba_selection": {k: v for k, v in chk16.items()},
                                "mag_vs_stored_cells": {k: v for k, v in chkmag.items()}},
                     "arms": ARMS, "pins": G.PINS,
                     "prfba_head": G.git_head(REPO)},
            "organisms": {}}
    need = set()
    for g, stratum in picks:
        import phenotype_arm as pa
        r = recs[g]
        o = {"template": pa.template_for(r), "stratum": "|".join(stratum),
             "lineage": {k: r.get(k) for k in ("domain", "phylum", "class", "order", "family",
                                               "genus", "species")},
             "arms": {"truth": {"reps": [g], "n": 1}}}
        for arm in S16:
            x = arms16[(g, arm)]
            o["arms"][arm] = {k: x[k] for k in ("reps", "n", "tier", "best_identity")}
        for arm in MAGA:
            x = armsmag[(g, arm)]
            o["arms"][arm] = {k: x[k] for k in ("reps", "n", "tier", "outcome",
                                                "completeness_actual", "best_ani")}
        fam, tpl = nulls[g]
        fam = [c for c in fam if store.get(c)]
        tpl = [c for c in tpl if store.get(c)]
        o["arms"]["null_family"] = ({"reps": fam[:1], "n": 1} if fam else
                                    {"reps": [], "n": 0, "reason": "no other genus of the family"})
        o["arms"]["null_template"] = ({"reps": tpl[:1], "n": 1} if tpl else
                                      {"reps": [], "n": 0, "reason": "no candidate"})
        for a in o["arms"].values():
            need |= set(a["reps"])
        plan["organisms"][g] = o

    # source genome dicts (PATRIC only): fetch what the cache lacks, then function sets
    t = time.time()
    with ThreadPoolExecutor(args.fetch_workers) as ex:
        srcs = dict(zip(sorted(need), ex.map(G.source_genome, sorted(need))))
    log(f"{len(need)} source genomes ready in {time.time() - t:.0f}s")
    store.ensure(need)

    # gene capture + weights. E3 inputs (neighbours, clade members) are gathered for every
    # arm first so the 5 GB PGFam cache is streamed ONCE for all of them (ensure() rescans
    # the whole file whenever any wanted genome is absent from it).
    cat = P.load_clade_catalogue()
    n_e3 = collections.Counter()
    e3_jobs = []
    for g, o in plan["organisms"].items():
        T = store.get(g) or frozenset()
        sp_src = cat.ranks_for(g)[0]
        for arm, a in o["arms"].items():
            reps = a["reps"]
            if not reps:
                continue
            U = frozenset().union(*(store.get(x) or frozenset() for x in reps))
            i = len(T & U)
            a["pgfam"] = {"truth": len(T), "pred": len(U), "inter": i,
                          "f1": (2 * i / (len(T) + len(U))) if (T or U) else None,
                          "recall": (i / len(T)) if T else None,
                          "precision": (i / len(U)) if U else None}
            a["weights"] = "kn"
            if arm in S16 and len(reps) >= args.e3_min_n:
                reg, mode = S16[arm]
                rec = arms16[(g, arm)]["record"]
                nb = P.neighbours_from_hits(rec, reps=reps, dedup="species", reps_first=True)
                excl_sp = {sp_src} if (mode != "include" and sp_src) else None
                excl_g = {g} if mode != "include" else None
                crank, mem = P.clade_members(reps[0], cat, exclude_species=excl_sp,
                                             exclude_genomes=excl_g)
                e3_jobs.append((g, arm, a, reps, nb, crank, mem))
    t = time.time()
    store.ensure({x for j in e3_jobs for x, _ in j[4]} | {x for j in e3_jobs for x in j[6]}
                 | {x for j in e3_jobs for x in j[3]})
    log(f"E3 inputs for {len(e3_jobs)} arms in the store ({time.time() - t:.0f}s)")
    for g, arm, a, reps, nb, crank, mem in e3_jobs:
        fpg = first_carrier_pgfams(reps, srcs)
        fpg = {fn: v for fn, v in fpg.items() if v}
        q, diag = P.e3_probabilities(fpg, nb, mem, store)
        q = {fn: v for fn, v in q.items() if v > 0.0}
        if q:
            wpath = os.path.join(args.out, "weights", f"{G.safe_id(g, arm)}.json")
            json.dump(q, open(wpath, "w"))
            a["weights"] = "e3"
            a["weights_file"] = os.path.relpath(wpath, args.out)
            a["e3"] = {"n_q": len(q), "clade_rank": crank, "n_members": len(mem),
                       "n_neighbours": len(nb), "n_fn_with_pgfam": len(fpg),
                       "mean_q": round(sum(q.values()) / len(q), 6)}
            n_e3[arm] += 1
        else:
            a["e3"] = {"applied": False, "reason": "no estimate"}
    for g, o in plan["organisms"].items():
        # model identity: function-set digest per arm (model cache key)
        for arm, a in o["arms"].items():
            if a["reps"]:
                fns = set().union(*(G.function_set(srcs[x]) for x in a["reps"]))
                a["fn_digest"] = G.fn_digest(fns)
                a["n_functions"] = len(fns)
    plan["meta"]["n_e3_arms"] = dict(n_e3)
    plan["meta"]["n_unique_models"] = len({(o["template"], a["fn_digest"])
                                          for o in plan["organisms"].values()
                                          for a in o["arms"].values() if a.get("fn_digest")})
    json.dump(plan, open(os.path.join(args.out, "plan.json"), "w"), indent=1)
    log(f"plan written: {len(plan['organisms'])} organisms, "
        f"{plan['meta']['n_unique_models']} unique models, E3 arms {dict(n_e3)}")


if __name__ == "__main__":
    main()
