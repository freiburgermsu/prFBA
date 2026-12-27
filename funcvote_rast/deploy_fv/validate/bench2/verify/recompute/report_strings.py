"""Check that REPORT_d{D}.md contains my recomputed headline numbers formatted as the report formats them."""
import json, sys
B2 = "/home/freiburger/prfba_funcvote/deploy_fv/validate/bench2"
out = {}
for D in (100, 200):
    R = json.load(open(f"{B2}/verify/recompute/results_d{D}.json"))
    txt = open(f"{B2}/out/REPORT_d{D}.md").read()
    def s(e, k):
        m, (lo, hi) = e["mean"], e["ci95"]
        return f"{m:+.{k}f} ({lo:+.{k}f} to {hi:+.{k}f})"
    want = []
    for a in ("pgfam", "role"):
        want.append(("R1 " + a, s(R["population_ecf"]["all"][a]["delta"], 6)))
        for d in ("Bacteria", "Archaea"):
            want.append((f"R2 {a} {d}", s(R["population_ecf"][d][a]["delta"], 6)))
        want.append((f"matched {a}", s(R["matched_ecf"]["both_answered_only"][a]["delta"], 5)))
    for d in ("Bacteria", "Archaea"):
        x = R["R3"][d]
        want.append((f"R3 {d} wrong", f"| {d} | {x['wrong_domain_answered_cells_without']} → {x['wrong_domain_answered_cells_with']} | "
                                     f"{x['corrections_pairs']} vs {x['harms_pairs']} | {x['corrections_cells']} vs {x['harms_cells']} |"))
    c = R["counts"]["newly_abstained"]
    want.append(("newly abstained", f"Newly abstained: {c['md5s']} queries (stage-1 flag {R['counts']['stage1_newly_abstained_md5s']}), {c['cells']} cells "
                                    f"{{'Bacteria': {c['cells_by_domain']['Bacteria']}, 'Archaea': {c['cells_by_domain']['Archaea']}}}"))
    out[D] = {k: (v, v.replace("-0.000000", "+0.000000") in txt or v in txt) for k, v in want}
print(json.dumps(out, indent=1, ensure_ascii=False))
json.dump(out, open(f"{B2}/verify/recompute/report_strings.json", "w"), indent=1, ensure_ascii=False)
