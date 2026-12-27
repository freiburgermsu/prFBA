"""Which genera have a similarity database on the SEED server?  No search is made: the one feature sent already has a function, so the
null-only similarity stage lists its databases (analysis_events.parameters) and stops. Genera go in close_genomes, which the stage also reads."""
import json, sys, time
from modelseedpy.core.rpcclient import RPCClient
URL="https://tutorial.theseed.org/services/genome_annotation"
def probe(names, first="unknown genome"):
    g={"id":"probe","scientific_name":first,"domain":"Bacteria","genetic_code":11,"features":[{"id":"p1","type":"CDS","function":"probe","protein_translation":"MKKLLAAAAVAAA"}],
       "close_genomes":[{"genome":"0.0","genome_name":n+" x","closeness_measure":0,"analysis_method":"x"} for n in names]}
    c=RPCClient(URL); c.timeout=600; t=time.time()
    r=c.call("GenomeAnnotation.run_pipeline",[g,{"stages":[{"name":"annotate_proteins_similarity","similarity_parameters":{"annotate_null_only":1}}]}]); r=r[0] if isinstance(r,list) else r
    ev=[e for e in r.get("analysis_events") or [] if e["tool_name"]=="annotate_proteins_similarity"]
    return {x[0]:x[1] for x in ev[-1]["parameters"]}, round(time.time()-t,1), r
if __name__=="__main__":
    d,s,r=probe(sys.argv[2:],sys.argv[1]); print(s,json.dumps(d,indent=0)); print(json.dumps(r)[:600])
