"""skeptic2: collect the per-claim verdicts into RESULTS_skeptic2.json (numbers copied from the d1/b1/b2/e1/e2/s3/s4 outputs in this folder)."""
import json, os
OUT = os.path.expanduser("~/prfba_funcvote/deploy_fv/validate/bench2/verify/skeptic2")
L = lambda f: json.load(open(os.path.join(OUT, f)))
d1, b1, b2, e2, s3, s4 = L("d1_deploy.json"), L("b1_bench.json"), L("b2_bands.json"), L("e2_pairs.json"), L("s3_analyze.json"), L("s4_circular.json")
e1 = L("e1_ec.json")
R = {"written": "2026-12-25 ~10:35 AM CST", "label": "skeptic2",
     "inputs_read_only": ["out/cells_joined_d100.parquet", "sel/d100/f0-4.json.gz", "data/prfba/f01,f02,f04_d100/hits/asv_top20_alignment_hits.json",
                          "data/panel_eligible.json", "panel_md5_seq.json", "fold_plan.json", "_cache_panel_ec.json", "validate/out/domain_map.json",
                          "deploy_fv/final/<dep>/selected_before_after.tsv", "final/<dep>/synthetic_genomes_fv_bvbrc_d100/asv_reference_selection_d100.json",
                          "compare/out/role_none_<dep>.json.gz", "deploy_fv/domain_map.json", "<project>/bvbrc_alignment_hits_d100/asv_top20_alignment_hits.json"],
     "not_used_as_input": "verify/mechanism/* (read only to see what was done)",
     "benchmark": {"archaea": b1["archaea"], "class_i": b1["class_i"], "class_ii_answered_8": "see b1_bench.json class_ii (11 incl. 3 abstained-both)",
                   "class_iii": b1["class_iii"], "wrong_domain_archaea": b1["wrong_domain_archaea"], "r3_archaea": {k: v for k, v in b1["r3_archaea"].items() if k != "harm_rows"},
                   "wrong_both": {k: v for k, v in b1["wrong_both"].items() if k not in ("src_list", "cells_by_src")}, "bands": b2},
     "own16S_exhaustive": {k: s3[k] for k in ("all_archaea", "wrong_both", "archaeal_nearer_after_holdout", "bacterial_controls")},
     "circularity": {k: v for k, v in s4.items() if k != "flagged_nearest_bacteria"},
     "ec_content": e1["summary"], "ec_pairs": e2,
     "deploy": {dep: {k: v for k, v in d1[dep].items() if k not in ("midas_archaea_held_bacterial_rows",)} for dep in d1}}
json.dump(R, open(os.path.join(OUT, "RESULTS_skeptic2.json"), "w"), indent=1, default=str)
print("ok", os.path.getsize(os.path.join(OUT, "RESULTS_skeptic2.json")))
