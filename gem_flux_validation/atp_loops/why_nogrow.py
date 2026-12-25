#!/usr/bin/env python
"""Saved leaky models whose loop the template edits close but which then do not grow: what restores growth?
Supplies ATP (ADP + Pi + H -> ATP + H2O, free), NAD, or phosphate, one at a time and NAD + phosphate. -> data/why_nogrow.jsonl"""
import json, sys
import retro as T, loop_census as L
def one(uid):
    import gf_core as G, phenotype_arm as pa, cobra
    try:
        glc = G.load_named_medium(G.GLUCOSE_MEDIUM)[0]; g = lambda m: pa.growth_vector(m, {"m": glc})["m"]; m = L.load(uid); T.apply(m, list(T.TP.EDITS), True)
        mt = lambda c: m.metabolites.get_by_id(c + "_c0"); out = {"unit": uid, "edited": g(m)}
        S = {"atp": [{"cpd00008": -1, "cpd00009": -1, "cpd00067": -1, "cpd00002": 1, "cpd00001": 1}], "nad": [{"cpd00003": 1}], "phosphate": [{"cpd00009": 1}], "nad+phosphate": [{"cpd00003": 1}, {"cpd00009": 1}], "nad+phosphate+atp": [{"cpd00003": 1}, {"cpd00009": 1}, {"cpd00008": -1, "cpd00009": -1, "cpd00067": -1, "cpd00002": 1, "cpd00001": 1}]}
        for k, L_ in S.items():
            with m:
                for i, s in enumerate(L_):
                    r = cobra.Reaction(f"SUPPLY{i}", upper_bound=1000); m.add_reactions([r]); r.add_metabolites({mt(c): v for c, v in s.items()})
                out[k] = g(m); 
                if k == "atp": out["atp_gate"] = pa.sanity_gate(m)["empty_atp"]
        for rid in ("rxn02154", "rxn05563", "rxn00362"):          # single edits
            m2 = L.load(uid); n = T.apply(m2, [rid], False); out[rid] = g(m2) if n else None
        return out
    except Exception as e:
        import traceback; return {"unit": uid, "error": repr(e), "tb": traceback.format_exc()[-800:]}
if __name__ == "__main__":
    import multiprocessing as mp
    us = [r["unit"] for r in map(json.loads, open("data/retro.jsonl")) if r["all"]["atp"] <= 1e-6 and r["all"]["growth"] <= 1e-5]; us = us[:int(sys.argv[1])] if len(sys.argv) > 1 else us
    with mp.get_context("spawn").Pool(10, maxtasksperchild=40) as p, open("data/why_nogrow.jsonl", "w") as fh:
        for r in p.imap_unordered(one, us): fh.write(json.dumps(r) + "\n"); fh.flush()
