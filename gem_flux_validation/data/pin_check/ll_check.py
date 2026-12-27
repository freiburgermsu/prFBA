"""How far are the panel's glucose pFBA vectors from loopless? (CycleFreeFlux = cobra loopless_solution)."""
import gzip, json, os, random, sys, time
sys.path.insert(0, "/home/freiburger/Documents/prFBA/gem_flux_validation/scripts")
import gf_core as G, run_models as RM, score as S
OUT = "/home/freiburger/Documents/prFBA/gem_flux_validation/data/panel10k"

def one(uid):
    import cobra
    G.worker_init()
    pa = G._W["pa"]
    m = cobra.io.model_from_dict(json.load(gzip.open(f"{OUT}/models/{uid}.json.gz", "rt")))
    rec = json.load(open(f"{OUT}/models/{uid}.json"))["record"]
    if "glucose" not in rec.get("pfba", {}):
        return None
    cpds = RM.media_table()["glucose"]
    pa.ensure_exchanges(m, set(cpds))
    m.solver.problem.reset()
    with m:
        m.objective = "bio1"
        pa.set_media_bounds(m, cpds)
        g = m.slim_optimize()
        sol = cobra.flux_analysis.pfba(m, fraction_of_optimum=1.0)
        pf = {r: float(x) for r, x in sol.fluxes.items()}
        t = time.time()
        ll = cobra.flux_analysis.loopless_solution(m, fluxes=pf)
        dt = time.time() - t
        lf = {r: float(x) for r, x in ll.fluxes.items()}
    a = {r: round(v, 6) for r, v in pf.items() if r[:3] == "rxn" and abs(v) > 1e-7}
    b = {r: round(v, 6) for r, v in lf.items() if r[:3] == "rxn" and abs(v) > 1e-7}
    stored = rec["pfba"]["glucose"]["internal"]
    changed = sum(1 for r in set(pf) | set(lf) if abs(pf.get(r, 0) - lf.get(r, 0)) > 1e-6)
    return {"unit": uid, "growth": g, "ruz_stored_vs_pfba": S.ruzicka(stored, a),
            "ruz_pfba_vs_loopless": S.ruzicka(a, b), "n_changed": changed, "n_active": len(a),
            "t_loopless": round(dt, 2)}

if __name__ == "__main__":
    import multiprocessing as mp
    units = list(json.load(open(f"{OUT}/units_truth.json")))
    random.Random(7).shuffle(units)
    pick = [u for u in units if os.path.exists(f"{OUT}/models/{u}.json.gz")][:int(sys.argv[1])]
    with mp.get_context("spawn").Pool(int(sys.argv[2]), maxtasksperchild=5) as pool:
        res = [r for r in pool.map(one, pick) if r]
    json.dump(res, open(sys.argv[3], "w"), indent=1)
    import statistics as st
    for k in ("ruz_stored_vs_pfba", "ruz_pfba_vs_loopless", "n_changed", "t_loopless"):
        v = [r[k] for r in res]
        print(k, "n", len(v), "min", round(min(v), 4), "median", round(st.median(v), 4), "max", round(max(v), 4))
    print("vectors changed by loopless:", sum(r["n_changed"] > 0 for r in res), "of", len(res))
