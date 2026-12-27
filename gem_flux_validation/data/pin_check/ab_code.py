"""Bundled gram templates: as on fork main (orig), five-reaction fix (five), five + the
direction changes of branch pr/gram-template-atp-directions (both). Same genomes, same code."""
import copy, json, os, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
S = os.path.dirname(os.path.abspath(__file__))
BUNDLE = "/home/freiburger/Documents/ModelSEEDpy-loopsafe"
CLONE = os.environ["AB_CODE"]
sys.path.insert(0, CLONE)
sys.path.insert(0, "/home/freiburger/Documents/prFBA/gem_flux_validation/scripts")
import gf_core as G
G.PINS["modelseedpy"] = CLONE
import run_models as RM
FIVE = ["rxn00006_c", "rxn10966_c", "rxn00381_c", "rxn00084_c", "rxn08167_c"]
OLD5 = {"rxn00598_c": "<", "rxn05553_c": ">", "rxn08427_c": ">", "rxn08983_c": ">", "rxn08982_c": ">"}
TPL = {}

def templates():
    if TPL:
        return
    from modelseedpy.core.mstemplate import MSTemplateBuilder
    pa = G._W["pa"]
    def make(d):
        t = MSTemplateBuilder.from_dict(d).build()
        roles = {}
        for r in d["roles"]:
            e = frozenset(pa.EC_RE.findall(r["name"]))
            if e:
                roles[r["id"]] = (r["name"], e)
        return t, roles
    core = json.load(open(f"{BUNDLE}/modelseedpy/data/templates/template_core.json"))
    V7 = "/home/freiburger/Documents/ModelSEEDTemplates-c12run/templates/v7.0/"
    CORES = {"coreB": make(core), "coreV6": make(json.load(open(V7 + "Core-V6.json")))}
    for key, f in (("gramneg", "Neg"), ("grampos", "Pos")):
        v7 = make(json.load(open(f"{V7}Gram{f}ModelTemplateV7.json")))
        bundled = make(json.load(open(f"{S}/{f.lower()}.orig.json")))
        for cn, c in CORES.items():
            TPL[f"v7+{cn}", key] = v7; TPL[f"bundled+{cn}", key] = bundled
            TPL[f"v7+{cn}", "core"] = TPL[f"bundled+{cn}", "core"] = c
    return
    for key, f in (("gramneg", "neg"), ("grampos", "pos")):
        orig = json.load(open(f"{S}/{f}.orig.json"))
        fixed = json.load(open(f"{BUNDLE}/modelseedpy/data/templates/template_gram_{f}.json"))
        both = copy.deepcopy(fixed)
        for r in both["reactions"]:
            if r["id"] in OLD5:
                r["direction"] = r["GapfillDirection"] = OLD5[r["id"]]
        for arm, d in (("orig", orig), ("five", fixed), ("both", both)):
            TPL[arm, key] = make(d)

def job(a):
    uid, u, arm = a
    t0 = time.time()
    try:
        G.worker_init()
        templates()
        pa = G._W["pa"]
        pa._tcache["core"] = TPL[arm, "core"]
        pa._tcache[u["template"]] = TPL[arm, u["template"]]
        w = G.kn_weights(u["reps"], {g: G.function_set(G.source_genome(g)) for g in u["reps"]})
        mdl, _p, rec = RM.build_model(w, u["template"], G.safe_id(uid, arm), "glucose")
        b = {r: list(mdl.reactions.get_by_id(r + "0").bounds) for r in FIVE + list(OLD5)
             if r + "0" in mdl.reactions}
        return dict(uid=uid, arm=arm, status="ok", gate=rec["sanity_gate"], growth=rec["growth"],
                    n_gapfill=rec["gapfill"]["n_new_rxn"], reversed=rec["gapfill"]["reversed_applied"],
                    err=rec["gapfill"]["error"], bounds=b, s=round(time.time() - t0, 1))
    except Exception as e:
        import traceback
        return dict(uid=uid, arm=arm, status="error", err=repr(e), tb=traceback.format_exc()[-1500:])

if __name__ == "__main__":
    units = json.load(open("/home/freiburger/Documents/prFBA/gem_flux_validation/data/panel10k/units_truth.json"))
    pick = [p for p in json.load(open(f"{S}/pick.json")) if not json.load(open(f"/home/freiburger/Documents/prFBA/gem_flux_validation/data/panel10k/models/{p}.json"))["record"]["sanity_gate"]["pass"]]
    if len(sys.argv) > 1:
        pick = pick[:int(sys.argv[1])]
    jobs = [(u, units[u], arm) for u in pick for arm in ("v7+coreV6", "v7+coreB", "bundled+coreV6")]
    rows = {r[0] for r in []}
    out = []
    with ProcessPoolExecutor(24) as ex:
        for f in as_completed([ex.submit(job, j) for j in jobs]):
            r = f.result()
            out.append(r)
            print(json.dumps({k: r.get(k) for k in ("uid", "arm", "status", "gate", "growth", "n_gapfill", "err", "s")}), flush=True)
            json.dump(out, open(S + "/" + os.environ["AB_OUT"], "w"))
    print("DONE", len(out))
