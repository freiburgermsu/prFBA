#!/usr/bin/env python
"""Panel-10k stage 2 (PANEL10K_DESIGN.md): arms per organism, function sets, the build list.

Inputs: data/panel10k/selections_16s_deep5000.json (stage 1 + 1b; selections_16s_deep.json before
the 5000-hit step), the stored MAG c100_x0 panel skani
hits (selected here with and without score_mag.exclude_hits, as plan.recompute_mag; checked against
mag_cells_all.csv), selection_10k.json (lineage -> template, phenotype_arm.template_for).
Every genome named (truths and reps) must have its BV-BRC (PATRIC) genome dict; missing ones are
fetched into the shared genome cache by gf_core.source_genome (the main run's rule).
A model is one (template, function set): units.json lists each distinct one with the reps of its
first arm (weights k/n; the model does not depend on them) and the (organism, arm) cells using it.
Truth units are flagged; arm units are built only for organisms whose truth model passes the gates
(decided by the builder after the truth phase).
Output: data/panel10k/plan.json, units.json.
"""
import collections
import csv
import json
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import plan as PL  # noqa: E402
import gf_core as G  # noqa: E402
import p10k_select as PS  # noqa: E402

OUT = os.environ.get("P10K_OUT") or os.path.join(os.path.dirname(HERE), "data", "panel10k")
S16 = {("FullLength16S", "include"): "s16_fl_incl", ("FullLength16S", "excl"): "s16_fl_excl",
       ("FullLength16S", "gmask"): "s16_fl_gmask", ("FullLength16S", "fmask"): "s16_fl_fmask",
       ("V4", "include"): "s16_v4_incl", ("V4", "excl"): "s16_v4_excl",
       ("V4", "gmask"): "s16_v4_gmask", ("V4", "fmask"): "s16_v4_fmask"}
ARMS = ("truth",) + tuple(S16.values()) + ("mag_c100_incl", "mag_c100_excl")


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def function_set_of(x):
    return x, G.function_set(G.source_genome(x))


def mag_selections(genomes, keep_audit=False):
    """MAG c100_x0 selections (include, exclude) per organism; keep_audit adds the selector's
    audit record (select_representatives' result, with decisions) under '_sel' (p10k_vote.py)."""
    import score_mag as SM
    import select_references as SR
    from mag_skani_hits import ANI_KNOBS
    MV = PL.MV
    pgf = SM.load_pgfams()
    want = {f"{g}_c100_x0": g for g in genomes}
    batch_of = {}
    for b in sorted(os.listdir(f"{MV}/batches")):
        for line in open(f"{MV}/batches/{b}"):
            batch_of[line.strip()] = b
    have = [g for g in genomes if g in batch_of]
    meta, hits = {}, collections.defaultdict(list)
    for b in sorted({batch_of[g] for g in have}):
        for r in json.load(open(f"{MV}/manifests/{b}.json"))["rows"]:
            if r["mag"] in want:
                meta[r["mag"]] = r
        with open(f"{MV}/hits/{b}.tsv") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                q = os.path.basename(row["Query_file"])[:-4]
                if q in want:
                    hits[q].append(dict(ref=os.path.basename(row["Ref_file"])[:-4], ani=float(row["ANI"]),
                                        af_query=float(row["Align_fraction_query"]),
                                        af_ref=float(row["Align_fraction_ref"])))
    stored = {}
    for r in csv.DictReader(open(f"{MV}/out/mag_cells_all.csv")):
        if r["completeness"] == "1.0" and r["contamination"] == "0":
            stored[(r["genome_id"], r["regime"])] = r
    res, chk = {}, {"n": 0, "match": 0, "mismatch": [], "incl_source_only": 0, "no_draft": 0}
    for g in genomes:
        q = f"{g}_c100_x0"
        if q not in meta:
            chk["no_draft"] += 1
            for arm in ("mag_c100_incl", "mag_c100_excl"):
                res[(g, arm)] = {"reps": [], "n": 0, "status": "no_draft"}
            continue
        m = meta[q]
        for arm, regime in (("mag_c100_incl", "include"), ("mag_c100_excl", "exclude")):
            hh = hits.get(q, [])
            if regime == "exclude":
                hh = SM.exclude_hits(hh, g, SM.src_taxon(g))
            rec, _b = SM.build_record(q, hh, m["src_bp"] + m["contam_bp"])
            sel = SR.select_representatives(rec, knobs=ANI_KNOBS,
                                            gene_provider=lambda x: set(pgf.get(x) or ()))
            picks = [str(x["genome_id"]) for x in (sel.get("selected") or [])]
            st = stored.get((g, regime)) or {}
            ok = (picks[0] if picks else "") == (st.get("anchor") or "") and \
                len(picks) == int(st.get("n_selected") or 0)
            chk["n"] += 1
            chk["match"] += ok
            if not ok and len(chk["mismatch"]) < 20:
                chk["mismatch"].append([g, regime, picks, st.get("anchor"), st.get("n_selected")])
            if regime == "include":
                chk["incl_source_only"] += picks == [g]
            res[(g, arm)] = {"reps": picks, "n": len(picks), "tier": sel.get("tier"),
                             "status": "ok" if picks else "abstained"}
            if keep_audit:
                res[(g, arm)]["_sel"] = sel
    return res, chk


def main():
    import phenotype_arm as pa
    recs = {g["genome_id"]: g for g in json.load(open(f"{PL.RV}/data/selection_10k.json"))["genomes"]}
    genomes = sorted(recs)
    sel_file = next(f for f in ("selections_16s_deep5000.json", "selections_16s_deep.json")
                    if os.path.exists(os.path.join(OUT, f)))
    log("16S selections:", sel_file)
    sel = json.load(open(os.path.join(OUT, sel_file)))
    S = sel["selections"]
    mag, chk_mag = mag_selections(genomes)
    log("MAG", {k: v for k, v in chk_mag.items() if k != "mismatch"}, chk_mag["mismatch"][:3])
    assert chk_mag["match"] == chk_mag["n"]

    orgs = {}
    for g in genomes:
        r = recs[g]
        o = {"template": pa.template_for(r), "domain": r.get("domain"),
             "lineage": {k: r.get(k) for k in ("domain", "phylum", "class", "order", "family", "genus",
                                               "species")},
             "arms": {"truth": {"reps": [g], "n": 1, "status": "ok"}}}
        for (reg, mode), arm in S16.items():
            row = S.get(f"{g}__{reg}")
            if row is None:
                o["arms"][arm] = {"reps": [], "n": 0, "status": "no_record"}
                continue
            x = row[mode]
            o["arms"][arm] = {k: x.get(k) for k in ("reps", "n", "tier", "best_identity", "status", "depth")
                              if k in x}
        for arm in ("mag_c100_incl", "mag_c100_excl"):
            o["arms"][arm] = mag[(g, arm)]
        orgs[g] = o

    # mask leakage audit (PANEL10K_DESIGN.md): every gmask / fmask rep's genus / family resolved
    # independently through the NCBI route that built the truth lineage must differ from the source's
    import score_mag as SM
    from _common import lineage_for, _norm
    lin_cache = {}

    def lin(x):
        tid = SM.src_taxon(x)
        if tid not in lin_cache:
            lin_cache[tid] = lineage_for(tid) if tid is not None else {}
        return lin_cache[tid]
    leak = {"n_reps": 0, "leaks": [], "rep_rank_missing": 0}
    for g, o in orgs.items():
        for arm, a in o["arms"].items():
            if not arm.endswith(("_gmask", "_fmask")) or not a["reps"]:
                continue
            rk, mine = ("Genus", o["lineage"]["genus"]) if arm.endswith("_gmask") else ("Family", o["lineage"]["family"])
            for x in a["reps"]:
                leak["n_reps"] += 1
                v = (lin(x) or {}).get(rk) or PS.rank_name({"genome_id": x}, rk)
                if not v:
                    leak["rep_rank_missing"] += 1
                elif _norm(v) == _norm(mine):
                    leak["leaks"].append([g, arm, x, v])
                if PS.same_gtdb_taxon(x, g, rk):
                    leak["leaks"].append([g, arm, x, "GTDB"])
    log("mask leakage audit", {k: (len(v) if isinstance(v, list) else v) for k, v in leak.items()},
        leak["leaks"][:5])
    assert not leak["leaks"], "a masked arm selected a genome of the masked taxon"
    need = sorted({x for o in orgs.values() for a in o["arms"].values() for x in a["reps"]})
    cached = {f[:-5] for f in os.listdir(G.GENOME_CACHE) if f.endswith(".json")}
    missing = [x for x in need if x not in cached]
    log(f"{len(need)} genomes named; {len(missing)} not in the genome cache: fetching")
    t = time.time()
    failed = []

    def fetch(x):
        try:
            G.source_genome(x)
            return x, None
        except Exception as exc:  # noqa: BLE001
            return x, f"{type(exc).__name__}: {exc}"
    with ThreadPoolExecutor(8) as ex:
        for i, (x, err) in enumerate(ex.map(fetch, missing), 1):
            if err:
                failed.append((x, err))
            if i % 500 == 0:
                log(f"fetched {i}/{len(missing)} ({time.time() - t:.0f}s, {len(failed)} failed)")
    log(f"fetch done in {time.time() - t:.0f}s, {len(failed)} failed", failed[:5])
    bad = {x for x, _ in failed}

    fdig, nfn = {}, {}
    t = time.time()
    import multiprocessing as mp
    with mp.get_context("spawn").Pool(int(os.environ.get("P10K_WORKERS") or 12)) as pool:
        for i, (x, fs) in enumerate(pool.imap_unordered(function_set_of, [x for x in need if x not in bad], chunksize=50), 1):
            fdig[x] = frozenset(sys.intern(f) for f in fs)
            if i % 10000 == 0:
                log(f"function sets {i}/{len(need)} ({time.time() - t:.0f}s)")
    units = {}
    for g, o in orgs.items():
        tk = o["template"]
        for arm, a in o["arms"].items():
            if not a["reps"]:
                continue
            if any(x in bad for x in a["reps"]):
                a["status"] = "genome_unavailable"
                a["reps_unavailable"] = sorted(x for x in a["reps"] if x in bad)
                continue
            fns = set().union(*(fdig[x] for x in a["reps"]))
            a["fn_digest"] = G.fn_digest(fns)
            a["n_functions"] = len(fns)
            u = units.setdefault(f"{tk}_{a['fn_digest']}", {"template": tk, "digest": a["fn_digest"],
                                                             "reps": a["reps"], "n_functions": len(fns),
                                                             "truth_of": [], "cells": []})
            if arm == "truth":
                u["truth_of"].append(g)
            u["cells"].append([g, arm])
    plan = {"meta": {"design": "PANEL10K_DESIGN.md", "arms": ARMS, "n_organisms": len(orgs),
                     "checks": {"s16": sel["meta"]["checks"], "s16_deep": sel["meta"].get("deep", {}).get(
                         "prefix_check", {}), "s16_deep5000": sel["meta"].get("deep5000", {}).get(
                         "prefix_check", {}), "s16_selections": sel_file, "mag": {k: v for k, v in chk_mag.items() if k != "mismatch"}},
                     "fetch_failed": failed, "mask_leakage_audit": leak, "pins": G.PINS, "prfba_head": G.git_head(PL.REPO),
                     "n_units": len(units),
                     "n_truth_units": sum(1 for u in units.values() if u["truth_of"])},
            "organisms": orgs}
    json.dump(plan, open(os.path.join(OUT, "plan.json"), "w"))
    json.dump(units, open(os.path.join(OUT, "units.json"), "w"))
    c = collections.Counter((arm, a.get("status")) for o in orgs.values() for arm, a in o["arms"].items())
    for k, v in sorted(c.items(), key=str):
        print(f"  {k[0]:16s} {str(k[1]):22s} {v}")
    log(f"plan: {len(orgs)} organisms, {len(units)} distinct models "
        f"({plan['meta']['n_truth_units']} truth units)")


if __name__ == "__main__":
    main()
