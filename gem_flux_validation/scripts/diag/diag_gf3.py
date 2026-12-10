"""Loop attribution + upstream-integration check for glucose gapfill.
mine     = template rxns + every DM_ sink of the solution + reversals (proposed fix)
upstream = MSGapfill.integrate_gapfill_solution(res) (ModelSEEDpy's own integration)"""
import sys, json, time
sys.path.insert(0, __import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), ".."))
import gf_core as G
gid, tk = sys.argv[1], sys.argv[2]
G.worker_init()
pa = G._W["pa"]
import cobra
from modelseedpy import MSGapfill
from modelseedpy.core.msbuilder import MSBuilder
from modelseedpy.core.msmodel import get_reaction_constraints_from_direction
from modelseedpy.core.msmodelutl import MSModelUtil
out = {"gid": gid, "tk": tk}
w = {f: 1.0 for f in G.function_set(G.source_genome(gid))}
base, _ = G.build_draft(w, tk, G.safe_id(gid, "diag"))
core_vec, selected, tests, n_atp_gf = G.atp_correct(base, tk)
gf_ms, gf_cpds = G.gapfill_medium("glucose")
_, comp = pa.complete_media()
tmpl = pa.load_template(tk)[0]
gf = MSGapfill(base, default_gapfill_templates=[tmpl], test_conditions=tests, default_target="bio1")
res = gf.run_gapfilling(gf_ms)
new, rev = res.get("new") or {}, res.get("reversed") or {}
out["n_new"], out["n_rev"] = len(new), len(rev)
sol = {r[:-1]: get_reaction_constraints_from_direction(d) for r, d in new.items() if r[:-1] in tmpl.reactions}
dms = {r: d for r, d in new.items() if r.startswith("DM_")}
other = {r: d for r, d in new.items() if r[:-1] not in tmpl.reactions and not r.startswith(("DM_", "EX_"))}
out["dm"], out["other_nontemplate"] = dms, other
mine = base.copy()
MSBuilder.integrate_gapfill_solution(tmpl, mine, sol)
for r, d in dms.items():
    if r not in mine.reactions:
        mine.add_reactions([gf.gfmodel.reactions.get_by_id(r).copy()])
    mine.reactions.get_by_id(r).bounds = get_reaction_constraints_from_direction(d)
for rid, d in rev.items():
    if rid in mine.reactions:
        r = mine.reactions.get_by_id(rid)
        if d in (">", "="): r.upper_bound = max(r.upper_bound, 1000.0)
        if d in ("<", "="): r.lower_bound = min(r.lower_bound, -1000.0)
gfset = {k + "0" for k in sol} | set(dms) | set(rev)

def tests_on(m):
    mu = MSModelUtil.get(m)
    o = {}
    for t in tests:
        with m:
            c = dict(t); c.pop("change", None)
            ok = mu.test_single_condition(c, apply_condition=True, model=m)
            o[t["media"].id] = [bool(ok), G.jsafe(mu.score)]
    return o

def summarize(m, label):
    d = {"glc": G.growth_on(m, gf_cpds), "complete": G.growth_on(m, comp),
         "gate": G.jsafe(pa.sanity_gate(m)), "gs_empty": G.genome_scale_atp(m).get("empty"),
         "n_rxn": len(m.reactions)}
    d["tests"] = tests_on(m)
    if d["gate"]["empty_atp"] > 1e-6:
        with m:
            pa.ensure_exchanges(m, {"cpd00001", "cpd00067"})
            pa.set_media_bounds(m, {"cpd00001": (-100.0, 100.0), "cpd00067": (-100.0, 100.0)})
            m.objective = "ATPM_c0"
            s = cobra.flux_analysis.pfba(m)
            d["loop"] = {r: [round(float(v), 3), r in gfset,
                             m.reactions.get_by_id(r).build_reaction_string(True)[:110]]
                         for r, v in s.fluxes.items() if abs(v) > 1e-6}
    out[label] = d

summarize(mine, "mine")
up = base.copy()
gf2 = MSGapfill(up, default_gapfill_templates=[tmpl], test_conditions=tests, default_target="bio1")
gf2.gfmodel = gf.gfmodel
try:
    gf2.integrate_gapfill_solution(res)
    summarize(up, "upstream")
    out["up_minus_mine"] = sorted(set(r.id for r in up.reactions) - set(r.id for r in mine.reactions))
    out["mine_minus_up"] = sorted(set(r.id for r in mine.reactions) - set(r.id for r in up.reactions))
    bd = []
    for r in mine.reactions:
        if r.id in up.reactions:
            u = up.reactions.get_by_id(r.id)
            if (r.lower_bound < 0) != (u.lower_bound < 0) or (r.upper_bound > 0) != (u.upper_bound > 0):
                bd.append([r.id, r.bounds, u.bounds])
    out["direction_diffs"] = bd
except Exception as exc:
    import traceback
    out["upstream_error"] = traceback.format_exc()[-1500:]
print("RESULT " + json.dumps(out, default=str))
