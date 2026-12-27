import cobra, gzip, json, random, time, io, contextlib, logging
from modelseedpy.core.msprobability import MSProbability
D = "/home/freiburger/Documents/prFBA/gem_flux_validation/data/panel10k/"
pick = json.load(open(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "pick.json")))
logging.disable(logging.CRITICAL)
MED = {l.strip(): 100 for l in open("/home/freiburger/Documents/ModelSEEDDatabase-e8446e3e/Media/KBaseMedia.cpd") if l.strip()}
for u in pick:
    d = json.load(gzip.open(f"{D}models/{u}.json.gz")); rec = json.load(open(f"{D}models/{u}.json"))["record"]
    with contextlib.redirect_stdout(io.StringIO()):
        a, b = cobra.io.model_from_dict(d), cobra.io.model_from_dict(d)
        t = time.time(); s0 = MSProbability.prFBA(a, dict(MED), missing_probability=0.0, biomass_id="bio1", energy_check=None); t0 = time.time() - t
        t = time.time(); s1 = MSProbability.prFBA(b, dict(MED), missing_probability=0.0, biomass_id="bio1"); t1 = time.time() - t
    print(json.dumps(dict(u=u, gate_atp=rec["sanity_gate"]["empty_atp"], check_atp=round(s1.energy_check["atp_from_nothing"], 3), check_pass=s1.energy_check["pass"], same=bool((s0.fluxes == s1.fluxes).all()), off_s=round(t0, 2), on_s=round(t1, 2))), flush=True)
