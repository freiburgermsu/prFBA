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
def run(ids, solver):
    ms = []
    for u in ids:
        m = cobra.io.model_from_dict(json.load(gzip.open(f"{D}models/{u}.json.gz"))); m.id = u; ms.append(m)
    with contextlib.redirect_stdout(io.StringIO()):
        c = build_from_species_models(ms, abundances={u: 1/len(ids) for u in ids}, final_solver=solver)
        for r in c.reactions:
            if r.id.startswith("EX_"):
                cpd = r.id[3:-3]
                r.lower_bound = -glc[cpd] if cpd in glc else (-100 if cpd in ("cpd00001","cpd00067","cpd00009","cpd00013","cpd00048","cpd00205","cpd00254","cpd00030","cpd10515","cpd10516","cpd00034","cpd00058","cpd00063","cpd00099","cpd00149","cpd00971","cpd00244","cpd11574") else 0)
        sol = c.optimize(); t = time.time(); out = remove_flux_loops(c, sol); tr = time.time() - t
    def xfer(f):  # member transport across e0: reactions touching e0 and a member compartment
        return sum(abs(f[r.id]) for r in c.reactions if not r.boundary and "e0" in r.compartments and len(r.compartments) > 1)
    lr = out.loops_removed
    ex = [r.id for r in c.boundary]
    bio = [r.id for r in c.reactions if r.id.startswith("bio")]
    return dict(solver=c.solver.interface.__name__.split(".")[-1], n=len(ids), growth=round(sol.objective_value, 4), status=sol.status, loops=None if lr is None else len(lr),
        flux_raw=round(float(sol.fluxes.abs().sum())), flux_clean=round(float(out.fluxes.abs().sum())), transport_raw=round(xfer(sol.fluxes)), transport_clean=round(xfer(out.fluxes)),
        d_exch=float((sol.fluxes[ex]-out.fluxes[ex]).abs().max()), d_bio=float((sol.fluxes[bio]-out.fluxes[bio]).abs().max()), s=round(tr, 2))
for k in range(6):
    for solver in ("gurobi", "glpk"):
        print(json.dumps(run(ok[4*k:4*k+(2 if k<3 else 4)], solver)), flush=True)
