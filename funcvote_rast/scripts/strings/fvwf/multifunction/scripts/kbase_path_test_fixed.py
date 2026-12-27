"""How KBase reads a PrGR genome object, offline: the uploader's own to_kbase_genome() on real built objects, then
 (a) cobrakbase KBaseGenome (features' RAST terms) and (b) the current model app's get_msgenome_from_ontology
 (KB-ModelSEEDReconstruction -> KBBaseModules/KBUtilLib): annotation_ontology_api events -> AnnotationOntology.get_msgenome ->
 add ftr.functions. No network, nothing saved to KBase. Drafts by MSBuilder on the gramneg template."""
import json, os, sys, copy, random, statistics as st
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); import common as C
D = C.DOCS; sys.path[:0] = [D + "/prFBA/gem_flux_validation/scripts", D + "/prFBA", D + "/KBBaseModules", D + "/cb_annotation_ontology_api/lib"]
import gf_core as G
G.PINS["modelseedpy"] = D + "/ModelSEEDpy"; G.worker_init()
from modelseedpy.core.msbuilder import MSBuilder; from modelseedpy.core.msgenome import MSGenome, MSFeature
from modelseedpy.core.annotationontology import AnnotationOntology
from cobrakbase.core.kbasegenome.genome import KBaseGenome
from cb_annotation_ontology_api.annotation_ontology_api import AnnotationOntologyModule
import upload_kbase_genomes as U
B = D + "/codiffusion_bioreactor/synthetic_genomes_bvbrc_d100"; man = json.load(open(B + "/synthetic_genome_manifest.json"))
asvs = sorted(a for a, v in man.items() if not a.startswith("_") and v.get("status") == "built"); random.Random(1729).shuffle(asvs); asvs = asvs[:int(sys.argv[1])]
sel = json.load(open(B + "/asv_reference_selection_d100.json")); T = G._W["pa"].load_template("gramneg")[0]; ann = man["_meta"].get("annotation")
DATA = D + "/cb_annotation_ontology_api"


def draft(g):
    m = MSBuilder(g, T, name="x").build_base_model("x", "0", allow_all_non_grp_reactions=True, annotate_with_rast=False); return {r.id for r in m.reactions if r.id.startswith("rxn") and r.genes}


rows = []
for a in asvs:
    g = json.load(open(f"{B}/genome_objects/{a}.json")); fns = {f for x in g["features"] for f in x["functions"]}
    [x.__setitem__("functions", [p for f in x["functions"] for p in C.parts(f)]) for x in g["features"]]
    k = U.to_kbase_genome(g, asv=a, sel=(sel.get(a) or {}), man=man[a], commit="test", annotation=ann); r = dict(asv=a, n_fn=len(fns), n_multi=sum(len(C.parts(f)) > 1 for f in fns))
    r["whole"], r["split"] = (len(draft(G.msgenome("x", {f: 1. for f in C.variant(fns, v)})[0])) for v in ("whole", "split"))
    kk = copy.deepcopy(k); [kk.setdefault(q, None) for q in ("domain", "scientific_name", "genetic_code", "dna_size", "num_contigs", "source", "source_id", "gc_content")]
    ck = KBaseGenome.from_kbase_data(kk, None, None) if hasattr(KBaseGenome, "from_kbase_data") else None
    r["cobrakbase_direct"] = len(draft(ck))
    api = AnnotationOntologyModule("anno", {"data": "/data", "scratch": "/tmp", "max_retry": 1, "workspace-url": "none"}, module_dir=DATA, working_dir=C.O + "/out")
    ev = api.get_annotation_ontology_events({"object": copy.deepcopy(k), "type": "KBaseGenomes.Genome-11.1"}); ao = AnnotationOntology.from_kbase_data(ev, None, DATA + "/data/")
    r["ontologies_seen"] = sorted({t.ontology.id for t in ao.terms.values()}); r["reannotate_triggered"] = len(ao.get_gene_term_hash(ontologies=["SSO"])) == 0
    r["n_ftr_with_SSO"] = sum(bool(v) for v in ao.get_gene_term_hash(ontologies=["SSO"]).values())
    mg = ao.get_msgenome() if hasattr(ao, "get_msgenome") else MSGenome.from_annotation_ontology(ao)
    for ftr in ck.features:
        for func in ftr.functions:
            (mg.features.get_by_id(ftr.id) if ftr.id in mg.features else mg.create_new_feature(ftr.id, "")).add_ontology_term("RAST", func)
    r["ms2_app_path"] = len(draft(mg)); x = next(f for f in mg.features if any(" / " in t for t in f.ontology_terms.get("RAST", []))); r["example_terms"] = x.ontology_terms
    rows.append(r); print({a_: b for a_, b in r.items() if a_ != "example_terms"}, flush=True)
json.dump(rows, open(C.O + "/out/kbase_path_test_fixed.json", "w"), indent=1); print(rows[0]["example_terms"])
print("medians", {k: st.median(r[k] for r in rows) for k in ("n_fn", "n_multi", "whole", "split", "cobrakbase_direct", "ms2_app_path")})
