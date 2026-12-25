#!/usr/bin/env python
"""Evidence table of the twelve follow-up reactions (nine + rxn00145, rxn48583, rxn48586), read from the result files.
-> <relatives branch>/validation/gapfill_loop_directions/evidence_follow_up.tsv and data/nine_rows.md"""
import json, os
D = os.path.expanduser("~/Documents/ModelSEEDTemplates-gapfill-relatives/")
N = ["rxn00146", "rxn00145", "rxn48583", "rxn48586", "rxn05554", "rxn05562", "rxn08879", "rxn08167", "rxn13760", "rxn13761", "rxn08168", "rxn05227"]
NAME = {"rxn00146": "D-lactate dehydrogenase (cytochrome c)", "rxn00145": "L-lactate dehydrogenase (cytochrome c)", "rxn48583": "thiosulfate oxidation (cytochrome c)", "rxn48586": "tetrathionate oxidation (cytochrome c)", "rxn05554": "fructose-6-phosphate:phosphate antiport", "rxn05562": "glucose-1-phosphate:phosphate antiport", "rxn08879": "mannose-6-phosphate:phosphate antiport",
        "rxn08167": "L-aspartate oxidase (menaquinone-8)", "rxn13760": "L-aspartate oxidase (menaquinone-7)", "rxn13761": "L-aspartate oxidase (methylmenaquinone-7)", "rxn08168": "L-aspartate oxidase (fumarate)", "rxn05227": "L-aspartate oxidase (FAD)"}
SAME = {"rxn00146": ["D_LACDm", "D_LACDcm", "D_LACDHm", "HMR_3859"], "rxn00145": ["L_LACDcm", "L_LACD", "L_LACDm", "L_LACD2cm", "LLDH_ferr_m", "LLDH_ferr_x"], "rxn05554": ["F6Pt6_2", "F6Pt6_2pp"], "rxn05562": ["G1Pt6_2"], "rxn08879": ["MAN6Pt6_2", "MAN6Pt6_2pp"], "rxn08167": ["ASPO4", "ASPO4_1"], "rxn08168": ["ASPO5", "ASPO5_1"], "rxn05227": ["ASPOcm", "ASPOcm_1"]}  # same reaction, checked by equation
DB = {**json.load(open("data/db_v220_nine.json")), **json.load(open("data/db_v220_cyt3.json"))}
BB, C, T = {**json.load(open("data/bigg_bounds_nine.json")), **json.load(open("data/bigg_bounds_cyt3.json"))}, json.load(open("data/nine_census.json")), json.load(open("data/twin_loops_nine.json"))
C3 = json.load(open("data/cyt3_census.json")); assert C3["models"] == C["models"]; C["per_reaction"].update({k: {**v, "pfba_glucose_fwd_rev": v["glucose_fwd_rev"]} for k, v in C3["per_reaction"].items()})
L = [json.loads(l) for l in open("data/loop_census.jsonl")]
tt = json.load(open(D + "templates/v7.0/GramNegModelTemplateV7.json")); CN = {x["id"]: x["name"] for x in tt["compounds"]}; TR = {r["id"][:-2]: r for r in tt["reactions"]}
CN.update({"cpd00009": "phosphate", "cpd11451": "Menaquinol 7", "cpd15352": CN.get("cpd15352", "")})
def eq(r):
    s = {-1: [], 1: []}
    for x in r["templateReactionReagents"]:
        c, comp = x["templatecompcompound_ref"].split("/")[-1].rsplit("_", 1); k = x["coefficient"]
        s[1 if k > 0 else -1].append(("" if abs(k) == 1 else "%g " % abs(k)) + CN[c] + ("[e]" if comp == "e" else ""))
    return " + ".join(s[-1]) + " -> " + " + ".join(s[1])
def bigg(n):
    o = []
    for b in SAME.get(n, []):
        v = list(BB[b]["bounds"].values()); assert v and all(isinstance(x, list) and x for x in v), b
        o.append("%s %d/%d" % (b, sum(all(l >= 0 for l, _ in x) for x in v), len(v)))
    return ", ".join(o) or "none found"
rows = []
for n in N:
    p = C["per_reaction"][n]; atp = {x["template"]: (x["atp_closed"], x["atp_reopened"]) for x in T if x["reaction"] == n}; assert n in ("rxn48583", "rxn48586") or len(atp) == 3 and all(abs(a) < 1e-6 < b for a, b in atp.values()), n
    old = sum(any(x[0] == n + "_c0" and x[1] == "<" for x in l["loop"]) for l in L)
    rows.append([n, NAME[n], eq(TR[n]), DB[n]["reversibility"], bigg(n), old, p["models_with_it"], p["gene_backed"], p["pfba_glucose_fwd_rev"][1]])
H = ["reaction", "name", "template_equation", "ModelSEEDDatabase_v2.2.0_direction", "BiGG_models_forward_only_of_all_with_it", "ATP_loops_backwards_of_1840_leaky_models", "corrected_models_with_it_of_%d" % C["models"], "of_those_gene_backed", "corrected_models_running_it_backwards_on_glucose"]
os.makedirs(D + "validation/gapfill_loop_directions", exist_ok=True)
open(D + "validation/gapfill_loop_directions/evidence_follow_up.tsv", "w").write("\n".join("\t".join(map(str, r)) for r in [H] + rows) + "\n")
md = "\n".join("| " + " | ".join([r[0], r[1], r[2], "`%s`" % r[3], r[4], f"{r[5]:,}", f"{r[6]:,}", f"{r[8]:,}"]) + " |" for r in rows)
open("data/nine_rows.md", "w").write(md + "\n"); print(md)
