import cobra, gzip, json, random, time, io, contextlib, logging, sys
logging.disable(logging.CRITICAL)
from mscommunity.commhelper import build_from_species_models
from mscommunity.commcycles import energy_from_nothing, remove_flux_loops
D = "/home/freiburger/Documents/prFBA/gem_flux_validation/data/panel10k/"
units = json.load(open(D + "units_truth.json"))
random.seed(3)
uids = random.sample([u for u in units if not u.startswith("archaea")], 10)
ms = []
for u in uids:
    m = cobra.io.model_from_dict(json.load(gzip.open(f"{D}models/{u}.json.gz")))
    m.id = u; ms.append(m)
for n in (2, 5, 10):
    with contextlib.redirect_stdout(io.StringIO()):
        t = time.time(); c = build_from_species_models(ms[:n], abundances={m.id: 1/n for m in ms[:n]}); tb = time.time() - t
        t = time.time(); r0 = energy_from_nothing(c, electrons=False, biomass=None); tl = time.time() - t
        t = time.time(); cc = c.copy(); tc = time.time() - t
        t = time.time(); sol = c.optimize(); ts = time.time() - t
        t = time.time(); out = remove_flux_loops(c, sol); tr = time.time() - t
        t = time.time(); p = cobra.flux_analysis.pfba(c); tp = time.time() - t
    lr = out.loops_removed
    print(json.dumps(dict(n=n, rxns=len(c.reactions), solver=c.solver.interface.__name__, build_s=round(tb,1), energy_test_s=round(tl,1),
          copy_s=round(tc,1), atp=r0["atp_from_nothing"], fba_s=round(ts,2), growth=sol.objective_value, loop_removal_s=round(tr,2), n_loop_rxns=None if lr is None else len(lr),
          total_flux_raw=round(float(sol.fluxes.abs().sum())), total_flux_clean=round(float(out.fluxes.abs().sum())), total_flux_pfba=round(float(p.fluxes.abs().sum())), pfba_s=round(tp,2),
          max_change=None if not lr else round(max(abs(a-b) for a,b in lr.values()),1))), flush=True)
