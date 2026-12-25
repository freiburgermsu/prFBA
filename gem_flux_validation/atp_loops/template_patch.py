#!/usr/bin/env python
"""The loop-evidence template patch T: directions (and one stoichiometry) of the template reactions
that the 1,840 panel-10k ATP loops run against their biochemistry.

EDITS: rxn -> (direction to allow, reason class). Only reactions seen in a minimal loop of
data/loop_census.jsonl, or the same enzyme on a neighbouring substrate, are listed.
`python template_patch.py OUT_DIR` writes patched copies of the v7.0 templates (base: 21a8084).
"""
import json
import os
import shutil
import sys

BASE = os.path.expanduser("~/Documents/ModelSEEDTemplates-c12run/templates/v7.0")
EDITS = {
    # hydrolases: only hydrolysis (the reverse makes a glycosidic / phosphoanhydride bond from water-split parts)
    "rxn00362": (">", "hydrolase", "CMP nucleosidase (3.2.2.10): reverse makes CMP from cytosine + ribose-5-P without PRPP"),
    "rxn00131": (">", "hydrolase", "AMP nucleosidase (3.2.2.4): same chemistry on AMP; database '>'"),
    "rxn00940": (">", "hydrolase", "NMN nucleosidase (3.2.2.14); database '>'"),
    "rxn00797": (">", "hydrolase", "uridine nucleosidase (3.2.2.3); database '>'"),
    "rxn02154": (">", "hydrolase", "deamido-NAD pyrophosphatase (3.6.1.22); database '>'"),
    "rxn00697": (">", "hydrolase", "ADP-glucose pyrophosphatase (3.6.1.21); database '>'"),
    "rxn01375": (">", "hydrolase", "ADP-sugar pyrophosphatase (3.6.1.21); database '>'"),
    "rxn00232": (">", "hydrolase", "acetyl-adenylate hydrolase (3.6.1.20); database '>'"),
    "rxn00007": (">", "hydrolase", "trehalase (3.2.1.28); database '>'"),
    "rxn05746": (">", "hydrolase", "maltodextrin glucosidase, maltotriose (as ModelSEEDTemplates#15)"),
    "rxn08933": (">", "hydrolase", "maltodextrin glucosidase, maltotetraose (#15); database '>'"),
    "rxn08934": (">", "hydrolase", "maltodextrin glucosidase, maltopentaose (#15); database '>'"),
    "rxn08935": (">", "hydrolase", "maltodextrin glucosidase, maltohexaose (#15); database '>'"),
    "rxn08936": (">", "hydrolase", "maltodextrin glucosidase, maltoheptaose (#15)"),
    # redox steps run uphill
    "rxn23850": (">", "redox", "non-phosphorylating GAPDH, GAPN (#15); database '>', -9.8 kcal/mol"),
    "rxn00749": (">", "redox", "acetaldehyde:PQQ oxidoreductase; database '>', -22.5 kcal/mol"),
    "rxn08166": (">", "redox", "L-aspartate oxidase, ubiquinone; database '>', -20.4 kcal/mol (menaquinone twin fixed in 21a8084)"),
    "rxn13647": (">", "redox", "nitrite reductase, ubiquinol: reverse oxidises ammonia with ubiquinone"),
    "rxn13648": (">", "redox", "nitrite reductase, menaquinol; database '>'"),
    "rxn00427": (">", "redox", "methanol peroxidase: reverse makes H2O2 from water; database '>' (#14)"),
    "rxn00014": (">", "redox", "cytochrome c peroxidase: reverse makes H2O2 from water (#15)"),
    "rxn45223": ("<", "redox", "divinyl protochlorophyllide reductase: only with ATP hydrolysis (#14)"),
    "rxn39679": ("<", "redox", "protochlorophyllide reductase: only with ATP hydrolysis (#14)"),
    # transport
    "rxn05563": (">", "transport", "glucose-6-P : 2 phosphate antiport (UhpT): sugar phosphate import only"),
}
# the twin of rxn14048 written with one ferredoxin instead of two (#14 corrects it, and rxn05937)
FERREDOXIN = ("rxn05939", "rxn05937")
FILES = ("GramNegModelTemplateV7.json", "GramPosModelTemplateV7.json", "ArchaeaTemplateV6.json")


def patch(tmpl):
    names = {c["id"]: c.get("name", "") for c in tmpl["compounds"]}
    log = []
    for r in tmpl["reactions"]:
        rid = r["id"].split("_")[0]
        if rid in EDITS:
            d = EDITS[rid][0]
            log.append((r["id"], r["direction"] + "/" + r["GapfillDirection"], d))
            r["direction"] = r["GapfillDirection"] = d
            if d == ">":
                r["lower_bound"], r["maxrevflux"] = 0, 0.0
                r["upper_bound"] = r.get("upper_bound") or 1000
            else:
                r["upper_bound"], r["maxforflux"] = 0, 0.0
                r["lower_bound"] = r.get("lower_bound") or -1000
        if rid in FERREDOXIN:
            for x in r["templateReactionReagents"]:
                cid = x["templatecompcompound_ref"].split("/")[-1].split("_")[0]
                if "ferredoxin" in names.get(cid, "").lower() and abs(x["coefficient"]) == 1:
                    x["coefficient"] *= 2
                    log.append((r["id"], names[cid], x["coefficient"]))
    return log


if __name__ == "__main__":
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    for f in os.listdir(BASE):
        if f not in FILES:
            src = os.path.join(BASE, f)
            if os.path.isfile(src):
                shutil.copy(src, out)
    for f in FILES:
        t = json.load(open(os.path.join(BASE, f)))
        lg = patch(t)
        json.dump(t, open(os.path.join(out, f), "w"))
        print(f, len(lg), "edits; missing:", sorted((set(EDITS) | set(FERREDOXIN)) - {a[0].split("_")[0] for a in lg}))
        if f == FILES[0]:
            for a in lg:
                print("   ", *a)
