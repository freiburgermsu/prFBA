#!/usr/bin/env python
"""ModelSEEDTemplates#20, BV-BRC names: draft models of the three genomes the pull request cites, from BV-BRC's own (PATRIC) annotation and from the RefSeq
features BV-BRC also serves (only to compare the two names; not used for any model of ours), on the v7.0 GramNeg template of main, of the pull request with
the RefSeq name only (93a0751) and with both names.  Usage: napase_drafts.py <dir with main.json old.json new.json>  -> data/napase_drafts.json"""
import json, sys, urllib.request
from modelseedpy import MSBuilder, MSTemplateBuilder
from modelseedpy.core.msgenome import MSGenome, MSFeature
G = {"3034171.47": "Polyangia.9", "2026735.822": "Bdellovibrio.13", "2651163.91": "Ignavibacteriales.13"}; P = ["rxn00001_c0", "rxn42569_c0", "rxn54366_c0"]
def feats(g, ann):
    q = f"https://www.bv-brc.org/api/genome_feature/?and(eq(genome_id,{g}),eq(feature_type,CDS),eq(annotation,{ann}))&select(feature_id,product)&limit(25000)&http_accept=application/json"
    return [x for x in json.load(urllib.request.urlopen(urllib.request.Request(q, headers={"User-Agent": "python-urllib", "Accept": "application/json"}), timeout=180)) if x.get("product")]
T = {k: MSTemplateBuilder.from_dict(json.load(open(f"{sys.argv[1]}/{k}.json"))).build() for k in ("main", "old", "new")}; O = []
for g, n in G.items():
    for ann in ("PATRIC", "RefSeq"):
        F = feats(g, ann); ge = MSGenome(); L = []
        for i, x in enumerate(F):
            f = MSFeature(f"{g}.{i}", "M"); [f.add_ontology_term("RAST", p) for p in x["product"].split(" / ")]; L.append(f)
        ge.add_features(L); names = sorted({x["product"] for x in F if "pyrophosph" in x["product"].lower() and ("pump" in x["product"].lower() or "sodium-trans" in x["product"].lower() or "inorganic" in x["product"].lower())})
        r = {"genome": g, "member": n, "annotation": ann, "features": len(F), "names": names}
        if F:
            for k, t in T.items():
                m = MSBuilder(ge, t).build(n, annotate_with_rast=False) if hasattr(MSBuilder(ge, t), "build") else MSBuilder.build_metabolic_model(n, ge, None, template=t, annotate_with_rast=False); r[k] = [p for p in P if p in m.reactions]; r[k + "_reactions"] = len(m.reactions)
        O.append(r); print(r, flush=True)
json.dump(O, open("data/napase_drafts.json", "w"), indent=1)
