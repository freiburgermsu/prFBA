#!/usr/bin/env python
"""Post-hoc, descriptive paired comparisons of the tree-kernel arms (clarification 14) against the benchmark's arms.

Chosen on 2026-12-12 after the clarification-14 results had been read (CONSENSUS_RUN_RULE.md, "Correction and a post-hoc
note"); not part of the rule. Reads work/trees/cells.csv.gz and work/ec/ec_scored_cells.csv.gz; writes
work/trees/posthoc_paired.json (5-dp values; paper_numbers.py recomputes the cited ones at full precision under
fp.trees.posthoc). Cluster bootstrap over group_id, as ec_score.Boot (2,000 draws, seed 1729), per population.
"""
import json, os, sys
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ec_score as ES  # noqa: E402

E = pd.read_csv(os.path.join(HERE, "work/ec/ec_scored_cells.csv.gz"))
T = pd.read_csv(os.path.join(HERE, "work/trees/cells.csv.gz"))
M = T.merge(E[["amplicon", "f1_picrust2", "f1_CV_forced", "f1_CV_ec", "f1_CV", "f1_prfba_legacy_forced",
               "f1_base_nn1", "abstained"]], on="amplicon")
out = {}


def con(name, D, a, b):
    bt = ES.Boot(D.group_id.values)
    m, (lo, hi) = bt.mean((D[a] - D[b]).values)
    out[name] = {"n": len(D), "a": round(float(D[a].mean()), 5), "b": round(float(D[b].mean()), 5),
                 "est": round(m, 5), "ci95": [round(lo, 5), round(hi, 5)]}
    print(name, out[name])


lo = M[M.tier == "<0.865"]
ans = M[M.abstained == 0]
con("below_T_minus_picrust2", lo, "fT_0.08", "f1_picrust2")
con("below_T_minus_CVforced", lo, "fT_0.08", "f1_CV_forced")
con("below_I_minus_CVforced", lo, "fI_0.015", "f1_CV_forced")
con("all_T_minus_picrust2", M, "fT_0.08", "f1_picrust2")
con("all_T_minus_CVforced", M, "fT_0.08", "f1_CV_forced")
con("all_I_minus_CVforced", M, "fI_0.015", "f1_CV_forced")
con("answered_T_minus_CVforced", ans, "fT_0.08", "f1_CV_forced")
con("answered_I_minus_CV", ans, "fI_0.015", "f1_CV")
con("answered_I02_minus_CV", ans, "fI_0.02", "f1_CV")
con("answered_CVec_minus_CV", ans, "f1_CV_ec", "f1_CV")
con("answered_I02_minus_CVec", ans, "fI_0.02", "f1_CV_ec")
con("all_I_minus_picrust2", M, "fI_0.015", "f1_picrust2")
con("above_T_minus_picrust2", ans, "fT_0.08", "f1_picrust2")
for t in ["0.865-0.945", ">=0.945"]:
    con(f"tier{t}_T_minus_picrust2", M[M.tier == t], "fT_0.08", "f1_picrust2")
out["note"] = ("post hoc, descriptive; written 2026-12-12 after the clarification-14 results were read; T is an "
               "EC-number vote (pilot-style neighbourhoods: first 100 hits, cov>=0.90, |SW-edlib|<=0.02, no floor, one "
               "hit per genome, truth-domain tips), not eq:vote")
json.dump(out, open(os.path.join(HERE, "work/trees/posthoc_paired.json"), "w"), indent=1)
