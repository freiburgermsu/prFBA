"""Glucose gapfill diagnosis: integrate solution incl. the gapfiller's auto-sink DM_ reactions,
then check growth, the sanity gate, and locate ATP-from-nothing loops."""
import sys, json, time
sys.path.insert(0, __import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), ".."))
import gf_core as G
gid, tk = sys.argv[1], sys.argv[2]
G.worker_init()
pa = G._W["pa"]
out = {"gid": gid, "tk": tk}
src = G.source_genome(gid)
w = {f: 1.0 for f in G.function_set(src)}
base, _ = G.build_draft(w, tk, G.safe_id(gid, "diag"))
core_vec, selected, tests, n_atp_gf = G.atp_correct(base, tk)
out["selected"] = selected
gf_ms, gf_cpds = G.gapfill_medium("glucose")
_, comp = pa.complete_media()
from modelseedpy import MSGapfill
from modelseedpy.core.msbuilder import MSBuilder
from modelseedpy.core.msmodel import get_reaction_constraints_from_direction
tmpl = pa.load_template(tk)[0]
gf = MSGapfill(base, default_gapfill_templates=[tmpl], test_conditions=tests, default_target="bio1")
res = gf.run_gapfilling(gf_ms)
out["res_none"] = res is None
if res:
    new, rev = res.get("new") or {}, res.get("reversed") or {}
    out["n_new"], out["n_rev"] = len(new), len(rev)
    out["nontemplate"] = {r: d for r, d in new.items() if r[:-1] not in tmpl.reactions}
    sol = {r[:-1]: get_reaction_constraints_from_direction(d) for r, d in new.items() if r[:-1] in tmpl.reactions}
    def build(with_dm, with_rev):
        m = base.copy()
        MSBuilder.integrate_gapfill_solution(tmpl, m, sol)
        if with_dm:
            for r, d in new.items():
                if r.startswith("DM_") and r not in m.reactions:
                    rx = gf.gfmodel.reactions.get_by_id(r).copy()
                    m.add_reactions([rx])
                    lb, ub = get_reaction_constraints_from_direction(d)
                    m.reactions.get_by_id(r).bounds = (lb, ub)
        if with_rev:
            for rid, d in rev.items():
                if rid in m.reactions:
                    r = m.reactions.get_by_id(rid)
                    if d in (">", "="): r.upper_bound = max(r.upper_bound, 1000.0)
                    if d in ("<", "="): r.lower_bound = min(r.lower_bound, -1000.0)
        return m
    for wd in (False, True):
        for wr in (False, True):
            m = build(wd, wr)
            key = f"dm{int(wd)}_rev{int(wr)}"
            gate = pa.sanity_gate(m)
            out[key] = {"glc": G.growth_on(m, gf_cpds), "complete": G.growth_on(m, comp),
                        "gate": G.jsafe(gate)}
    m = build(True, True)
    atp = G.genome_scale_atp(m)
    out["gs_atp_empty"] = atp.get("empty")
    # loop locator: ATPM on empty, pFBA, list active non-exchange reactions
    if atp.get("empty", 0) > 1e-6:
        import cobra
        emp = [t for t in tests if t["media"].id == "empty"][0]["media"]
        with m:
            pa.ensure_exchanges(m, set())
            for ex in m.exchanges:
                ex.lower_bound = 0
            for cid in ("cpd00001_e0", "cpd00067_e0"):
                ex = "EX_" + cid
                if ex in m.reactions:
                    m.reactions.get_by_id(ex).lower_bound = -1000
            m.objective = "ATPM_c0"
            s = cobra.flux_analysis.pfba(m)
            act = {r: round(float(v), 3) for r, v in s.fluxes.items() if abs(v) > 1e-6}
            out["loop_atpm"] = s.fluxes.get("ATPM_c0")
            gfset = set(r[:-1] + "0" for r in sol) | set(rev)
            out["loop_rxns"] = {r: [v, r in gfset, r in rev,
                                    m.reactions.get_by_id(r).build_reaction_string(True)[:140]]
                                for r, v in act.items()}
print("RESULT " + json.dumps(out, default=str))
