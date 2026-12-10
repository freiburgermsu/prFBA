"""Diagnose glucose gapfill failure for one genome: where is growth lost?"""
import sys, json, time, logging
sys.path.insert(0, __import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), ".."))
import gf_core as G
gid, tk = sys.argv[1], sys.argv[2]
G.worker_init()
pa = G._W["pa"]
src = G.source_genome(gid)
fns = G.function_set(src)
w = {f: 1.0 for f in fns}
base, _ = G.build_draft(w, tk, G.safe_id(gid, "diag"))
draft = base.copy()
core_vec, selected, tests, n_atp_gf = G.atp_correct(base, tk)
print("selected ATP media", selected, "n_atp_gf", n_atp_gf, "n tests", len(tests))
print("tests", [(t["media"].id, t["threshold"], t.get("objective")) for t in tests])
gf_ms, gf_cpds = G.gapfill_medium("glucose")
from modelseedpy import MSGapfill
tmpl = pa.load_template(tk)[0]
for label, tst in (("with_tests", tests), ("no_tests", [])):
    gf = MSGapfill(base, default_gapfill_templates=[tmpl], test_conditions=tst, default_target="bio1")
    t = time.time()
    res = gf.run_gapfilling(gf_ms)
    print(f"--- {label}: {time.time()-t:.1f}s res None? {res is None}")
    if not res:
        continue
    new, rev = res.get("new") or {}, res.get("reversed") or {}
    notin = [r for r in new if r[:-1] not in tmpl.reactions]
    print("n new", len(new), "n rev", len(rev), "new not in template", notin[:20])
    # growth in gfmodel with only solution active?
    from modelseedpy.core.msbuilder import MSBuilder
    from modelseedpy.core.msmodel import get_reaction_constraints_from_direction
    sol = {r[:-1]: get_reaction_constraints_from_direction(d) for r, d in new.items() if r[:-1] in tmpl.reactions}
    mdl = base.copy()
    MSBuilder.integrate_gapfill_solution(tmpl, mdl, sol)
    g0 = G.growth_on(mdl, gf_cpds)
    for rid, d in rev.items():
        if rid in mdl.reactions:
            r = mdl.reactions.get_by_id(rid)
            if d in (">", "="): r.upper_bound = max(r.upper_bound, 1000.0)
            if d in ("<", "="): r.lower_bound = min(r.lower_bound, -1000.0)
    g1 = G.growth_on(mdl, gf_cpds)
    # fully open new rxns
    m2 = mdl.copy()
    for r in sol:
        rr = m2.reactions.get_by_id(r + "0")
        rr.lower_bound, rr.upper_bound = -1000, 1000
    g2 = G.growth_on(m2, gf_cpds)
    print(f"growth new-only {g0:.4g}  +reversed {g1:.4g}  new-open-both-dirs {g2:.4g}")
    print("gfmodel objective last", getattr(gf.gfmodel, 'objective', None) and str(gf.gfmodel.objective.expression)[:80])
    with gf.gfmodel:
        gf.gfmodel.objective = "bio1"
        print("gfmodel bio1 max (full db)", gf.gfmodel.slim_optimize())
