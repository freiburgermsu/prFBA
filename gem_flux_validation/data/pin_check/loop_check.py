import cobra, gzip, json, random, time, io, contextlib, logging
logging.disable(logging.CRITICAL)
from mscommunity.commhelper import build_from_species_models
from mscommunity.commcycles import remove_flux_loops
D = "/home/freiburger/Documents/prFBA/gem_flux_validation/data/panel10k/"
units = json.load(open(D + "units_truth.json"))
ok = []
random.seed(11)
pool = [u for u in units if not u.startswith("archaea")]
random.shuffle(pool)
for u in pool:
    r = json.load(open(f"{D}models/{u}.json")); r = r.get("record") or r
    if r["sanity_gate"]["pass"] and r["growth"]["glucose"] > .1: ok.append(u)
    if len(ok) == 24: break
MED = [l.strip() for l in open("/home/freiburger/Documents/ModelSEEDDatabase-e8446e3e/Media/KBaseMedia.cpd") if l.strip()]
glc = {"cpd00027": 10, "cpd00007": 20}

import numpy as np
from cobra.flux_analysis.loopless import loopless_solution
def community(ids):
    ms = []
    for u in ids:
        m = cobra.io.model_from_dict(json.load(gzip.open(f"{D}models/{u}.json.gz"))); m.id = u; ms.append(m)
    c = build_from_species_models(ms, abundances={u: 1/len(ids) for u in ids}, final_solver="gurobi", check_energy_cycles=False)
    inorg = "cpd00001 cpd00067 cpd00009 cpd00013 cpd00048 cpd00205 cpd00254 cpd00030 cpd10515 cpd10516 cpd00034 cpd00058 cpd00063 cpd00099 cpd00149 cpd00971 cpd00244 cpd11574".split()
    for r in c.reactions:
        if r.id.startswith("EX_"):
            cpd = r.id[3:-3]; r.lower_bound = -glc[cpd] if cpd in glc else (-100 if cpd in inorg else 0)
    return c
def total(f): return round(float(f.abs().sum()))
for k in range(4):
    with contextlib.redirect_stdout(io.StringIO()):
        c = community(ok[4*k:4*k+(2 if k<3 else 4)])
        sol = c.optimize()
        # a real loop of this network: close every boundary, drive one reversible reaction
        loops = []
        with c:
            for r in c.boundary: r.bounds = (0, 0)
            for r in c.reactions:
                if not r.boundary and r.lower_bound > 0: r.lower_bound = 0
            cand = [r for r in c.reactions if not r.boundary and r.id.startswith("rxn")]
            random.seed(k); random.shuffle(cand)
            for r in cand:
                c.objective = r; v = c.slim_optimize()
                if v and v > 1:
                    f = cobra.flux_analysis.pfba(c, fraction_of_optimum=0.05).fluxes
                    loops.append(f[f.abs() > 1e-9])
                if len(loops) == 3: break
        inj = []
        for l in loops:
            f = sol.fluxes.copy(); f[l.index] += l
            # conformal only: keep loops whose reactions do not oppose the solution
            opp = (np.sign(sol.fluxes[l.index]) * np.sign(l) < 0).any()
            inside = all(c.reactions.get_by_id(i).lower_bound - 1e-6 <= f[i] <= c.reactions.get_by_id(i).upper_bound + 1e-6 for i in l.index)
            s2 = cobra.Solution(sol.objective_value, "optimal", f)
            o = remove_flux_loops(c, s2)
            inj.append((len(l), bool(opp), inside, total(f), total(o.fluxes), None if o.loops_removed is None else len(o.loops_removed), round(float((o.fluxes - sol.fluxes).abs().max()), 6)))
        ll = loopless_solution(c, sol.fluxes)
        # interior point, no crossover
        g = c.solver.problem; g.Params.Method = 2; g.Params.Crossover = 0; g.reset()
        ipm = c.optimize(); g.Params.Method = -1; g.Params.Crossover = -1
        o2 = remove_flux_loops(c, ipm); ll2 = loopless_solution(c, ipm.fluxes)
    print(json.dumps(dict(k=k, simplex=total(sol.fluxes), cobra_loopless=(ll.status, total(ll.fluxes)), injected=inj, ipm_status=ipm.status, ipm_growth=round(ipm.objective_value,4), ipm_raw=total(ipm.fluxes), ipm_clean=total(o2.fluxes), ipm_loops=None if o2.loops_removed is None else len(o2.loops_removed), ipm_cobra=(ll2.status, total(ll2.fluxes) if ll2.status=="optimal" else None))), flush=True)
