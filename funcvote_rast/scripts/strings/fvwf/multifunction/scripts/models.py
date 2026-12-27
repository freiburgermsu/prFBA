"""30 genomes (BORROW 'validate' targets: 15 isolates, 15 metagenome-derived), own BV-BRC strings, whole vs split.
Repaired gapfiller (arm A8: ModelSEEDpy-c2e31a0-gfcand + resolve_patch.apply + apply_tolerance), templates 21a8084.
run_models.build_model unchanged. CPU (Gurobi; no GPU path)."""
import json, os, sys, time
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import common as C
GRAMPOS = {"Bacillota", "Actinomycetota", "Chloroflexota", "Deinococcota", "Thermotogota", "Mycoplasmatota"}
GAPFILL = ("whole", "split", "sa")
DRAFT_ONLY = ("both", "slash")


def init():
    sys.path[:0] = [C.DOCS + "/prFBA/gem_flux_validation/scripts", C.DOCS + "/prFBA/gem_flux_validation/atp_loops"]
    import gf_core as G
    G.PINS["modelseedpy"] = C.DOCS + "/ModelSEEDpy-c2e31a0-gfcand"
    import resolve_patch; resolve_patch.apply(); resolve_patch.apply_tolerance()
    G.worker_init(); globals()["G"] = G


def job(a):
    t, v, tk, fns = a; import run_models as RM; t0 = time.time(); r = dict(target=t, variant=v, template=tk, status="ok")
    try:
        w = {f: 1.0 for f in C.variant(fns, v)}; r["n_terms"] = len(w)
        if v in DRAFT_ONLY:
            b, _ = G.build_draft(w, tk, G.safe_id(t, v)); core, gpr = G.rxn_sets(b); r["draft"] = dict(n_metabolic=len(core), n_gene_rxn=len(gpr), gene_rxns=sorted(gpr))
        else:
            _, _, rec = RM.build_model(w, tk, G.safe_id(t, v), "glucose"); import score as S
            r.update(rec); r["gate"] = S.model_gates(rec)
    except Exception as e:
        import traceback; r["status"] = f"error {type(e).__name__}: {str(e)[:300]}"; r["tb"] = traceback.format_exc()[-2000:]
    r["s"] = round(time.time() - t0, 1); return r


if __name__ == "__main__":
    import multiprocessing as mp
    D = json.load(open(os.path.expanduser("~/prfba_funcvote/borrow/out/sets.json"))); J = []; P = C.O + "/out/models.jsonl"
    done = {(x["target"], x["variant"]) for x in map(json.loads, open(P)) if x["status"] == "ok"} if os.path.exists(P) else set()
    for t, d in D.items():
        if d["split"] != "validate": continue
        l = d["lineage"].split(";"); ph = l[1][3:].split("_")[0]; tk = "archaea" if l[0].endswith("Archaea") else "grampos" if ph in GRAMPOS else "gramneg"
        J += [(t, v, tk, d["own_fn"]) for v in GAPFILL + DRAFT_ONLY if (t, v) not in done]
    print(len(J), "jobs", flush=True)
    with mp.get_context("spawn").Pool(int(sys.argv[1]), initializer=init, maxtasksperchild=6) as pool, open(P, "a") as fh:
        for i, r in enumerate(pool.imap_unordered(job, J), 1): fh.write(json.dumps(r) + "\n"); fh.flush(); print(i, r["target"], r["variant"], r["status"], r["s"], flush=True)
    print("MODELS DONE", flush=True)
