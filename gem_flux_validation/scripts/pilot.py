#!/usr/bin/env python
"""Pilot (truth models only): which media readouts have dynamic range on GEMs built from
real genomes by the production draft rule, and does glucose-minimal gapfilling pass the
validity gates on the A-C13 stack?

Readouts are chosen from TRUTH-model variation alone, before any probabilistic-genome model
is built (so no arm's agreement with truth can influence which readout is primary).

Per genome x gapfill medium (complete | glucose = KBase Carbon-D-Glucose):
  draft -> MSATPCorrection (core ATP vector on 54 media, selected media, tests)
        -> genome-scale ATP vector on the 54 media (ATPM objective, before biomass gapfill)
        -> MSGapfill on the medium (+ reversals) -> sanity_gate, yield_check
        -> growth on complete / glucose, Biolog Carbon/Nitrogen/Phosphate/Sulfate vectors
        -> pFBA on the gapfill medium (exchange profile), FVA timing.

Run: PYTHONPATH=<ModelSEEDpy-c2e31a0> python pilot.py --out ../data/pilot --workers 5
"""
import argparse
import hashlib
import json
import os
import sys
import time
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gf_core as G  # noqa: E402

REPO = G.REPO


def rank(gid, salt="gemflux-pilot"):
    return hashlib.sha256(f"{salt}|{gid}".encode()).hexdigest()


def choose(n_per):
    import csv
    import collections
    sel = json.load(open(f"{REPO}/region_validation_d100/data/selection_10k.json"))["genomes"]
    recs = {g["genome_id"]: g for g in sel}
    s = json.load(open(f"{REPO}/region_validation_d100/picrust2_comparison/data/prfba_selection.json"))
    mag = collections.defaultdict(dict)
    for r in csv.DictReader(open(f"{REPO}/mag_validation/out/mag_cells_all.csv")):
        if r["contamination"] == "0" and r["completeness"] == "1.0":
            mag[r["genome_id"]][r["regime"]] = r
    import phenotype_arm as pa

    def ok16(g):
        return all((s.get(f"{g}__{reg}", {}).get("exclude_0.987") or {}).get("reps")
                   for reg in ("FullLength16S", "V4"))

    def okmag(g):
        m = mag.get(g, {}).get("exclude")
        return bool(m and m["outcome"] == "ok" and m["anchor"])
    picks = {}
    for tk, n in n_per.items():
        c = [g for g in recs if pa.template_for(recs[g]) == tk and ok16(g)
             and (okmag(g) or tk == "archaea")]
        picks[tk] = sorted(c, key=rank)[:n]
    return picks, recs


def run_one(job):
    G.worker_init()
    gid, tk, gfname = job["gid"], job["template"], job["gf"]
    out = {"genome_id": gid, "template": tk, "gf_medium": gfname, "t": {}}
    t0 = time.time()
    try:
        src = G.source_genome(gid)
        fns = G.function_set(src)
        out["n_functions"] = len(fns)
        w = {f: 1.0 for f in fns}
        mid = G.safe_id(gid, gfname)
        t = time.time()
        base, _p = G.build_draft(w, tk, mid)
        core, gpr = G.rxn_sets(base)
        out["draft"] = {"n_rxn": len(base.reactions), "n_metabolic": len(core),
                        "n_gene_rxn": len(gpr), "n_genes": len(base.genes)}
        out["t"]["draft"] = round(time.time() - t, 2)
        t = time.time()
        core_vec, selected, tests, n_atp_gf = G.atp_correct(base, tk)
        out["core_atp"] = {k: round(v, 6) for k, v in core_vec.items()}
        out["atp_selected_media"] = selected
        out["n_atp_gapfill"] = n_atp_gf
        out["t"]["atp_correct"] = round(time.time() - t, 2)
        t = time.time()
        out["gs_atp_pre"] = G.genome_scale_atp(base)
        out["t"]["gs_atp"] = round(time.time() - t, 2)
        gf_ms, gf_cpds = G.gapfill_medium(gfname)
        t = time.time()
        mdl, gfb = G.gapfill(base, tk, tests, gf_ms)
        out["gapfill"] = gfb
        out["t"]["gapfill"] = round(time.time() - t, 2)
        pa = G._W["pa"]
        t = time.time()
        out["sanity_gate"] = pa.sanity_gate(mdl)
        yc = pa.yield_check(mdl, gf_cpds)
        out["yield_check"] = {k: G.jsafe(v) for k, v in yc.items()}
        _, comp = pa.complete_media()
        out["growth"] = {"gf_medium": G.growth_on(mdl, gf_cpds),
                         "complete": G.growth_on(mdl, comp),
                         "glucose": G.growth_on(mdl, G._W["glucose"][0])}
        out["t"]["gates"] = round(time.time() - t, 2)
        t = time.time()
        out["biolog"] = G.biolog_vectors(mdl)
        out["t"]["biolog"] = round(time.time() - t, 2)
        t = time.time()
        out["gs_atp_post"] = G.genome_scale_atp(mdl)
        out["t"]["gs_atp_post"] = round(time.time() - t, 2)
        t = time.time()
        g, fl, ex = G.pfba_fluxes(mdl, gf_cpds)
        out["pfba"] = {"growth": g, "n_active": len(fl), "exchange": ex}
        out["t"]["pfba"] = round(time.time() - t, 2)
        if job.get("fva"):
            t = time.time()
            gene_rxns = [r.id for r in mdl.reactions if r.id.startswith("rxn") and r.genes]
            fv = G.fva_ranges(mdl, gf_cpds, gene_rxns)
            out["fva"] = {"n": len(fv or {}),
                          "n_variable": sum(1 for a, b in (fv or {}).values() if b - a > 1e-6)}
            out["t"]["fva_gene_rxns"] = round(time.time() - t, 2)
        out["status"] = "ok"
    except Exception as exc:  # noqa: BLE001
        out["status"] = "error"
        out["error"] = f"{type(exc).__name__}: {exc}"
        out["traceback"] = traceback.format_exc()[-2000:]
    out["t"]["total"] = round(time.time() - t0, 2)
    import resource
    out["maxrss_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=5)
    ap.add_argument("--n-gramneg", type=int, default=6)
    ap.add_argument("--n-grampos", type=int, default=5)
    ap.add_argument("--n-archaea", type=int, default=4)
    args = ap.parse_args()
    G.check_pins()
    os.makedirs(args.out, exist_ok=True)
    picks, recs = choose({"gramneg": args.n_gramneg, "grampos": args.n_grampos,
                          "archaea": args.n_archaea})
    print("picks", json.dumps(picks), flush=True)
    t = time.time()
    for tk, gids in picks.items():          # prefetch in the parent: the cache has one writer
        for g in gids:
            G.source_genome(g)
    print(f"prefetch {time.time() - t:.0f}s", flush=True)
    jobs = []
    for tk, gids in picks.items():
        for i, g in enumerate(gids):
            for gf in ("glucose", "complete"):
                jobs.append({"gid": g, "template": tk, "gf": gf, "fva": i < 2})
    path = os.path.join(args.out, "pilot_rows.jsonl")
    done = set()
    if os.path.exists(path):
        for line in open(path):
            r = json.loads(line)
            if r.get("status") == "ok":
                done.add((r["genome_id"], r["gf_medium"]))
    jobs = [j for j in jobs if (j["gid"], j["gf"]) not in done]
    print(f"{len(jobs)} jobs", flush=True)
    import multiprocessing as mp
    ctx = mp.get_context("spawn")       # Gurobi environments do not survive fork
    # (concurrent.futures' max_tasks_per_child hangs on 3.12 once the first workers retire)
    with ctx.Pool(args.workers, maxtasksperchild=2) as pool, open(path, "a") as fh:
        for r in pool.imap_unordered(run_one, jobs):
            fh.write(json.dumps(r) + "\n")
            fh.flush()
            print(r["genome_id"], r["gf_medium"], r["status"], r["t"].get("total"),
                  (r.get("growth") or {}), r.get("error", ""), flush=True)
    json.dump({"picks": picks, "pins": G.PINS,
               "heads": {k: G.git_head(v) for k, v in
                         (("modelseedpy", G.PINS["modelseedpy"]),
                          ("templates", os.path.dirname(os.path.dirname(G.PINS["templates"].rstrip("/")))),
                          ("msd", G.PINS["msd"]), ("prfba", REPO))}},
              open(os.path.join(args.out, "pilot_meta.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
