#!/usr/bin/env python
"""Does the changed code give a finished pilot sample's stored result again?  usage: rf39_compare.py S...  (after rf39_stage.py S --check)
Compares R/check/out/<S> with ~/magp_refine_first/pilot/<S>: the self check, every F1 candidate before and after refinement (contigs, scores, keep), the DAS
Tool picks, the kept genomes of R0 and F1_das (contigs, scores) and their class and fate in the evaluation. Writes R/check/<S>.json."""
import json, os, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rf39_lib as L

rd = lambda p: pd.read_csv(p, sep="\t")
for S in sys.argv[1:]:
    A, B, o = f"{L.PILOT}/{S}", f"{L.R}/check/out/{S}", dict(sample=S)
    a, b = (json.load(open(f"{p}/eval/self_check.json")) for p in (A, B)); o["self_pilot"], o["self_here"] = ({k: z[k] for k in ("mags", "contigs_equal", "keep_equal", "status_equal")} for z in (a, b))
    a, b = (rd(f"{p}/arm/F1/candidates.tsv").set_index(["set", "bin"]) for p in (A, B)); i = a.index.intersection(b.index); x, y = a.loc[i], b.loc[i]
    o["candidates"] = dict(pilot=len(a), here=len(b), only_pilot=[" ".join(k) for k in a.index.difference(b.index)], only_here=[" ".join(k) for k in b.index.difference(a.index)], same_input_contigs=int((x.hash0 == y.hash0).sum()), same_refined_contigs=int((x.hash == y.hash).sum()),
                           same_keep_before=int((x.keep0 == y.keep0).sum()), same_keep_after=int((x.keep == y.keep).sum()), same_status=int((x.status == y.status).sum()), same_gunc=int((x.gunc.astype(str) == y.gunc.astype(str)).sum()), max_d_comp=float((x.comp - y.comp).abs().max()), max_d_cont=float((x.cont - y.cont).abs().max()), max_d_css=float((x.css - y.css).abs().max()))
    for m in ("R0", "F1_das"):
        a, b = (json.load(open(f"{p}/arm/{m}/kept.json")) for p in (A, B)); n = set(a) & set(b)
        o[m] = dict(pilot=len(a), here=len(b), same_names=set(a) == set(b), same_contigs=sum(a[k]["contigs"] == b[k]["contigs"] for k in n), max_d_comp=max(abs(a[k]["comp"] - b[k]["comp"]) for k in n), max_d_cont=max(abs(a[k]["cont"] - b[k]["cont"]) for k in n))
    a, b = (rd(f"{p}/arm/F1_das/picks.tsv").set_index("bin") for p in (A, B)); o["picks"] = dict(pilot=len(a), here=len(b), equal=bool(set(a.index) == set(b.index) and (a.hash == b.hash.reindex(a.index)).all() and (a.keep == b.keep.reindex(a.index)).all()))
    a, b = (rd(f"{p}/eval/arms.tsv").set_index("arm").loc["F1_das"] for p in (A, B)); k = ["kept", "genomes_new", "genomes_rescued", "unchanged", "improved", "altered", "merged", "lost", "hq", "species"]; o["eval"] = dict(pilot={c: int(a[c]) for c in k}, here={c: int(b[c]) for c in k})
    a, b = (rd(f"{p}/eval/genomes.tsv").query("arm == 'F1_das'").set_index("bin").cls for p in (A, B)); o["same_class"] = bool(a.sort_index().equals(b.sort_index()))
    o["result_equal"] = o["F1_das"]["same_names"] and o["F1_das"]["same_contigs"] == o["F1_das"]["pilot"] and o["picks"]["equal"] and o["same_class"]
    json.dump(o, open(f"{L.R}/check/{S}.json", "w"), indent=1); print(json.dumps(o, indent=1))
