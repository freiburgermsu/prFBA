#!/usr/bin/env python
"""Direct-call tests of score_dfv's fail-closed controls gate (smoke data can never give 'outperforms').

  python -B test_gates.py SCORES_d100.json
Takes a smoke scores file whose controls are clean, makes R1-R3 hold synthetically (populations and domain
tables only), and checks: clean -> outperforms with default_changes True; every dirty control -> the same outcome
code and R_all, default_changes False, the text says why; depth 200 -> default_changes None, reproduction is
information only; smoke -> never a default change. Writes nothing."""
import sys
sys.dont_write_bytecode = True
import copy  # noqa: E402
import json  # noqa: E402
import os  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import score_dfv as SD  # noqa: E402

S0 = json.load(open(sys.argv[1]))
assert S0["verdict"]["controls_gate"]["clean"], ("the base scores must have clean controls", S0["verdict"]["controls_gate"])


def passing(S):
    S = copy.deepcopy(S)
    for a in SD.RULE_ARMS:
        S["populations"]["all"]["ecf"][a]["delta"] = {"mean": 0.01, "ci95": [0.004, 0.016], "n": 100}
        for d in SD.DOMAINS:
            S["populations"][d]["ecf"][a]["delta"] = {"mean": 0.0, "ci95": [-0.001, 0.002], "n": 50}
    for d in SD.DOMAINS:
        dc = S["domain_correctness"][d]
        dc["cells"] = max(dc["cells"], 1)
        dc["wrong_domain_answered_cells"].update({"without": 10, "with": 2})
        dc["rank1"]["query_pairs"].update({"corrections": 5, "harms": 1})
        dc["rank1"]["cells"].update({"corrections": 6, "harms": 1})
        dc["rank1"]["query_pairs_answered_in_either"].update({"corrections": 4, "harms": 1})
    return S


def k(S):
    return S["controls"]


f0 = sorted(S0["controls"]["stage1"])[0]
PAIR = {
    "integrity failure": lambda S: k(S)["integrity"].update(n_failures=1),
    "unchanged cell count differs": lambda S: k(S)["unchanged_cells_identical"].update(cells_any_count_differs=1),
    "unchanged cell delta nonzero": lambda S: k(S)["unchanged_cells_identical"].update(delta_nonzero_cells={"ecf_pgfam": 2}),
    "with: answered cells != counted": lambda S: k(S)["stage2"]["with"]["checks"].update(answered_cells_equal=False),
    "without: folds not built": lambda S: k(S)["stage2"]["without"]["checks"].update(folds_built_equal=False),
    "genome union differs": lambda S: k(S)["stage2"]["with"]["checks"].update(genomes_loaded_union=k(S)["stage2"]["with"]["checks"]["genomes_loaded_union"] + 1),
    "store sha differs": lambda S: k(S)["stage2"]["with"].update(store="0" * 64),
    "boot self-check": lambda S: k(S)["boot_selfcheck"].update(equal=False),
    "pilot membership": lambda S: k(S).update(in_pilot_fvbench_equals_consensus=k(S)["in_pilot_fvbench_equals_consensus"] - 1),
}
REPRO = {
    "stage1 reps != stored": lambda S: k(S)["stage1"][f0].update(control_reps_equal_stored=k(S)["stage1"][f0]["control_reps_equal_stored"] - 1),
    "stage1 abstention != stored": lambda S: k(S)["stage1"][f0].update(control_abstain_equal_stored=k(S)["stage1"][f0]["control_abstain_equal_stored"] - 1),
    "stage1 nb != fv_bench": lambda S: k(S)["stage1"][f0].update(control_nb_equal_fvbench=k(S)["stage1"][f0]["control_nb_equal_fvbench"] - 1),
    "stage1 missing stored": lambda S: k(S)["stage1"][f0].update(missing_stored=1),
    "stage2 abst_before != stored": lambda S: k(S)["stage2"]["without"]["checks"].update(abst_before_ne_stored=1),
    "stage2 reps_before != stored": lambda S: k(S)["stage2"]["with"]["checks"].update(reps_before_ne_stored=1),
    "stage2 nb_before != fv_bench": lambda S: k(S)["stage2"]["without"]["checks"].update(nb_before_ne_fvbench=1),
    "stage2 nbdiff non-empty": lambda S: k(S)["stage2"]["without"]["checks"].update(nb_unchanged_ne_fvbench=1),
    "without != stored fv_bench cells": lambda S: k(S)["without_vs_stored_fv_bench"].update(cells_any_count_differs=1),
    "without cells not in stored": lambda S: k(S)["without_vs_stored_fv_bench"].update(cells_not_in_stored=1),
}
bad = 0


def check(name, ok):
    global bad
    bad += not ok
    print(f"  {'ok  ' if ok else 'FAIL'} {name}")


base = passing(S0)
v = SD.verdict(base, 100, False)
print("clean, depth 100:", v["outcome"], v["R_all"], "default_changes", v["default_changes"])
check("clean -> outperforms, default_changes True", v["outcome"] == "outperforms" and v["default_changes"] is True and v["controls_gate"]["clean"])
R_ref = v["R_all"]
for group, cases in (("pair integrity", PAIR), ("reproduction", REPRO)):
    for name, f in cases.items():
        S = copy.deepcopy(base)
        f(S)
        v = SD.verdict(S, 100, False)
        check(f"d100 {group}: {name} -> outperforms kept, default_changes False, text says so",
              v["outcome"] == "outperforms" and v["R_all"] == R_ref and v["default_changes"] is False
              and f"CONTROLS NOT CLEAN, {group}" in v["outcome_text"])
        v2 = SD.verdict(S, 200, False)
        if group == "reproduction":
            check(f"d200 reproduction: {name} -> default_changes None, gate clean, information only",
                  v2["default_changes"] is None and v2["controls_gate"]["clean"] and "Information: at depth 200" in v2["outcome_text"])
        else:
            check(f"d200 pair integrity: {name} -> gate not clean", v2["default_changes"] is None and not v2["controls_gate"]["clean"])
v = SD.verdict(copy.deepcopy(base), 100, True)
check("smoke -> SMOKE_outperforms, default_changes False", v["outcome"] == "SMOKE_outperforms" and v["default_changes"] is False)
print("FAILURES:", bad)
sys.exit(1 if bad else 0)
