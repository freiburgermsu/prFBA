#!/usr/bin/env python
"""Repair one saved EmilyKin model of deployment_d100/downstream_e3 (part 3, build set bvbrc): ASV 96e917ee...

The saved gapfilled model makes ATP from water and protons with ATP synthase (rxn08173), a chloride/proton
antiporter (rxn08233) and a free chloride uniporter (rxn08234). rxn08234 was added by the gapfiller to an
already growing model. The repair closes rxn08234; nothing is re-gapfilled.

  --control   score the UNEDITED saved model and compare with the committed record (nothing written)
  --repair    close rxn08234, check the energy gate, score, keep the original beside it, write the repaired
              model in place, the new record and the pooled comparison
Scoring is flux.py's own code (imported, not copied): _energy_gate, _max_growth, run_prfba, _metrics, _pair.
The committed record results_bvbrc/part3/emilykin/<asv>.json is never overwritten."""
import json
import os
import shutil
import sys
import time

DS = "/home/freiburger/Documents/prFBA/deployment_d100/downstream_e3"
os.environ["DS_E3_BUILDS"] = "bvbrc"
sys.path.insert(0, DS)
mode = sys.argv.pop(1)
import common as C  # noqa: E402
import flux as F  # noqa: E402

DEP, ASV, RID = "emilykin", "96e917ee2577bd5eacf1e16e21bd3b5b", "rxn08234_c0"
XML = f"{F.MODELS}/{DEP}/gapfilled/{ASV}.kn.xml"
ORIG = f"{F.MODELS}/{DEP}/gapfilled/{ASV}.kn.leaky_original.xml"
REC = f"{F.RES}/{DEP}/{ASV}.json"
OUT = f"{C.RESULTS}/part3_repaired"


def score(gfm):
    """the part of flux.run_one after gapfilling"""
    import prfba_objective as PO
    rec = {"energy_gate": F._energy_gate(gfm), "max_growth_complete_c100": F._max_growth(gfm)}
    fp = {a: PO.feature_probabilities_from_genome(f"{C.BUILDS[DEP][a]}/genome_objects/{ASV}.json") for a in ("kn", "e3")}
    ann, probs = {}, {}
    for a in ("kn", "e3"):
        ann[a] = gfm.copy()
        probs[a] = PO.set_reaction_probabilities(ann[a], fp[a])
    rx = [r.id for r in gfm.reactions if r.id.startswith("rxn")]
    changed = {i for i in rx if abs(probs["kn"][i] - probs["e3"][i]) > F.EPS}
    rec["n_p_changed"] = len(changed)
    sols, rec["prfba"], rec["pairs"] = {}, {}, {}
    for cfg in ("tuned", "released"):
        for a in ("kn", "e3"):
            M = ann[a].copy()
            if cfg == "released":
                M.objective = "bio1"
            s = sols[(cfg, a)] = PO.run_prfba(M, environment=F._W["env"], tuned=(cfg == "tuned"))
            rec["prfba"][f"{cfg}/{a}"] = F._metrics(ann[a], s, probs[a], changed, cfg)
        rec["pairs"][cfg] = F._pair(gfm, sols[(cfg, "kn")], sols[(cfg, "e3")], probs, cfg)
    rec["fluxes"] = {f"{c}/{a}": {r: round(float(v), 9) for r, v in s.fluxes.items() if abs(v) > F.EPS}
                     for (c, a), s in sols.items()}
    return rec, ann


def table(old, new):
    print(f"{'max growth':34s} {old['max_growth_complete_c100']:12.4f} {new['max_growth_complete_c100']:12.4f}")
    for k in old["prfba"]:
        for m in ("growth", "objective", "flux_rxn_total", "flux_gene_backed", "exchange_term", "n_active_rxn"):
            print(f"{k + ' ' + m:34s} {old['prfba'][k][m]:12.4f} {new['prfba'][k][m]:12.4f}")
    for c in old["pairs"]:
        for m in ("rerouted_share", "l1_rxn", "objective_change_from_repricing_only"):
            print(f"{c + ' ' + m:34s} {old['pairs'][c][m]:12.6f} {new['pairs'][c][m]:12.6f}")


def pooled(new):
    """flux.summarise on the committed records, then with this one replaced; differences in the pooled blocks"""
    sample = json.load(open(f"{F.RES}/_work/sample.json"))
    before = F.summarise(sample)
    saved = json.load(open(f"{C.RESULTS}/flux.json"))
    same = all(json.dumps(before[k], sort_keys=True) == json.dumps(saved[k], sort_keys=True) for k in before)
    tmp = f"{os.environ['SCR']}/part3_pooled"
    shutil.rmtree(tmp, ignore_errors=True)
    for dep in C.BUILDS:
        os.makedirs(f"{tmp}/{dep}")
        for f in os.listdir(f"{F.RES}/{dep}"):
            if f.endswith(".json"):
                os.symlink(f"{F.RES}/{dep}/{f}", f"{tmp}/{dep}/{f}")
    os.remove(f"{tmp}/{DEP}/{ASV}.json")
    C.dump(new, f"{tmp}/{DEP}/{ASV}.json")
    F.RES = tmp
    after = F.summarise(sample)
    rows = []

    def walk(a, b, path):
        if isinstance(a, dict):
            for k in a:
                walk(a[k], b[k], path + [str(k)])
        elif a != b:
            rows.append(["/".join(path), a, b])
    for g in ("n>=2", "by_stratum"):
        walk(before[g], after[g], [g])
    return same, rows


def main():
    C.ensure_pins()
    F._init_once()
    from cobra.io import read_sbml_model, write_sbml_model
    old = json.load(open(REC))
    src = ORIG if os.path.exists(ORIG) else XML
    gfm = read_sbml_model(src)
    r = gfm.reactions.get_by_id(RID)
    print("source", src, "\n", r.reaction, r.bounds)
    if mode == "--control":
        rec, _ = score(gfm)
        print("gate", rec["energy_gate"])
        table(old, rec)
        return
    assert mode == "--repair" and r.bounds == (-1000.0, 0.0), r.bounds
    r.bounds = (0.0, 0.0)
    rec, ann = score(gfm)
    print("gate", rec["energy_gate"])
    assert rec["energy_gate"]["pass"]
    table(old, rec)
    new = json.loads(json.dumps(old))
    new.update({k: rec[k] for k in ("energy_gate", "max_growth_complete_c100", "prfba", "pairs", "fluxes")})
    for k in ("timing", "maxrss_gb", "determinism_tuned_kn", "p_changed_reactions"):
        new.pop(k, None)
    new["repair"] = {"date": time.strftime("%Y-%m-%d"), "closed": RID, "reaction": r.reaction, "bounds_before": [-1000.0, 0.0],
                     "bounds_after": [0.0, 0.0], "script": "gem_flux_validation/atp_loops/repair_96e9.py",
                     "why": "with rxn08173 and rxn08233 it made ATP from water and protons alone",
                     "not_recomputed": ["determinism_tuned_kn", "p_changed_reactions"]}
    same, rows = pooled(new)
    print("summarise() reproduces the committed flux.json:", same, "| pooled values that change:", len(rows))
    for x in rows:
        if "median" in x[0]:
            print("  ", *x)
    os.makedirs(OUT, exist_ok=True)
    if not os.path.exists(ORIG):
        shutil.copy2(XML, ORIG)
    write_sbml_model(ann["kn"], XML)
    C.dump(new, f"{OUT}/{ASV}.json")
    C.dump({"summarise_reproduces_committed_flux_json": same, "columns": ["value", "committed", "with the repaired model"],
            "changed": rows}, f"{OUT}/pooled_changes.json")
    m = read_sbml_model(XML)                     # what is on disk now
    print("re-read:", m.reactions.get_by_id(RID).bounds, F._energy_gate(m), "growth", F._max_growth(m))


if __name__ == "__main__":
    main()
