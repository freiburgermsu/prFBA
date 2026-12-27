"""Does the builder split? One ModelSEEDpy checkout per process (argv 1). Drafts only (no gapfill), plus the three ways a
genome reaches MSBuilder: gf_core.msgenome, RastClient (server reply mocked: no network), cobrakbase KBaseGenome."""
import json, os, sys, inspect
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); import common as C
MS = sys.argv[1]; sys.path[:0] = [C.DOCS + "/prFBA/gem_flux_validation/scripts"]
import gf_core as G
G.PINS["modelseedpy"] = f"{C.DOCS}/{MS}"; G.worker_init()
import modelseedpy; from modelseedpy.core import msbuilder, rast_client
from modelseedpy.core.msgenome import MSGenome, MSFeature
from modelseedpy.core.msbuilder import MSBuilder
T = G._W["pa"].load_template("gramneg")[0]; out = {"modelseedpy": os.path.dirname(modelseedpy.__file__), "split_in__aSearch": "split" in inspect.getsource(msbuilder._aSearch), "cases": {}}
CASES = {"/": "FMN adenylyltransferase (EC 2.7.7.2) / Riboflavin kinase (EC 2.7.1.26)",
         "@": "Glutamate N-acetyltransferase (EC 2.3.1.35) @ N-acetylglutamate synthase (EC 2.3.1.1)",
         ";": None, "/ (whole role)": "Methylenetetrahydrofolate dehydrogenase (NADP+) (EC 1.5.1.5) / Methenyltetrahydrofolate cyclohydrolase (EC 3.5.4.9)"}
CASES[";"] = os.environ.get("SEMI") or "3-hydroxyacyl-CoA dehydrogenase (EC 1.1.1.35); 3-hydroxybutyryl-CoA epimerase (EC 5.1.2.3)"


def gpr(terms):
    g = MSGenome(); f = MSFeature("g1", ""); [f.add_ontology_term("RAST", t) for t in terms]; g.add_features([f])
    m = MSBuilder(g, T, name="x").build_base_model("x", "0", allow_all_non_grp_reactions=True, annotate_with_rast=False)
    return sorted(r.id for r in m.reactions if r.genes)


class Mock:
    def call(self, m, p): return [{"features": [dict(id=f["id"], function=Mock.fn) for f in p[0]["features"]], "analysis_events": []}]


from cobrakbase.core.kbasegenome.genome_cds_feature import KBaseGenomeFeature
for k, s in CASES.items():
    Mock.fn = s; g = MSGenome(); g.add_features([MSFeature("g1", "MK")]); rc = rast_client.RastClient(); rc.rpc_client = Mock(); rc.annotate_genome(g)
    m = MSBuilder(g, T, name="x").build_base_model("x", "0", allow_all_non_grp_reactions=True, annotate_with_rast=False)
    kf = KBaseGenomeFeature.from_kbase_data(dict(id="g1", protein_translation="", dna_sequence="", location=[], functions=[s]))
    out["cases"][k] = dict(string=s, gf_core_whole=gpr([s]), split=gpr(C.parts(s)), rastclient_terms=g.features[0].ontology_terms["RAST"], rastclient=sorted(r.id for r in m.reactions if r.genes),
                           cobrakbase_terms=sorted(kf.ontology_terms["RAST"]), cobrakbase=gpr(sorted(kf.ontology_terms["RAST"])))
json.dump(out, open(f"{C.O}/out/builder_test_{MS}.json", "w"), indent=1)
print(MS, "split inside _aSearch:", out["split_in__aSearch"])
for k, v in out["cases"].items(): print(" ", k, {a: (v[a] if len(v[a]) < 8 else len(v[a])) for a in ("gf_core_whole", "split", "rastclient", "cobrakbase")}, v["cobrakbase_terms"])
