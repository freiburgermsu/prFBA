"""Shared: one fast-route (A3n stages) call on given proteins and name. Public BV-BRC genomes only; generic requests client, no identifying data."""
import gzip, json, os, time
from modelseedpy.core.rpcclient import RPCClient
O=os.path.expanduser("~/prfba_funcvote/fvwf/fast_vs_full"); V=os.path.expanduser("~/prfba_funcvote/venue_pilot")
URL="https://tutorial.theseed.org/services/genome_annotation"; N={"annotate_null_only":1}
STAGES=[{"name":"annotate_proteins_kmer_v2","kmer_v2_parameters":{}},{"name":"annotate_proteins_kmer_v1","kmer_v1_parameters":N},{"name":"annotate_proteins_phage","phage_parameters":N},
        {"name":"annotate_proteins_similarity","similarity_parameters":N},{"name":"annotate_null_to_hypothetical"}]
NM=json.load(open(V+"/local_rasttk/names.json"))
IDS=[l.split("\t")[0] for l in open(V+"/inputs/sample.tsv").read().splitlines()[1:]]
def gz(p): return json.load(gzip.open(p))
def save(p,o):
    os.makedirs(os.path.dirname(p),exist_ok=True)
    with gzip.open(p+".tmp","wt") as fh: json.dump(o,fh)
    os.replace(p+".tmp",p)
def annotate(gid,prots,name,domain,gc=11,close=None,stages=STAGES,timeout=3600):
    """prots: [(id, aa)] -> record with functions, the stage that gave each one, and the databases the similarity stage opened."""
    g={"id":gid,"scientific_name":name,"domain":domain,"genetic_code":gc,"features":[{"id":i,"type":"CDS","protein_translation":s} for i,s in prots]}
    if close: g["close_genomes"]=[{"genome":"0.0","genome_name":c,"closeness_measure":0,"analysis_method":"given"} for c in close]
    err=[]
    for k in range(4):
        try:
            c=RPCClient(URL); c.timeout=timeout; t=time.time(); r=c.call("GenomeAnnotation.run_pipeline",[g,{"stages":stages}]); break
        except Exception as e:
            err.append(f"{type(e).__name__}: {str(e)[:300]}"); print(gid,name,"attempt",k,err[-1],flush=True); time.sleep(20*(k+1)**2)
    else: raise RuntimeError(err[-1])
    sec=round(time.time()-t,1); r=r[0] if isinstance(r,list) else r
    ev=r.get("analysis_events") or []; evn={e.get("id"):e["tool_name"]+("|phage" if "phage" in json.dumps(e.get("parameters") or []) else "") for e in ev}
    F=[]
    for f in r.get("features",[]):
        an=[a for a in f.get("annotations") or [] if len(a)>1]; fn=f.get("function"); src=None; hit=None
        for a in an:
            if len(a)>3 and str(a[0]).startswith(("Set function","Function","Add feature")) or len(a)>3: src=evn.get(a[3],a[1]); 
            if "was found in genome" in str(a[0]): hit=a[0]
        F.append({"id":f["id"],"function":fn,"src":src,"hit":hit,**({"family_assignments":f["family_assignments"]} if f.get("family_assignments") else {})})
    db=[e["parameters"] for e in ev if e["tool_name"]=="annotate_proteins_similarity" and "phage" not in json.dumps(e["parameters"])]
    return {"genome_id":gid,"name_sent":name,"domain":domain,"close_sent":close,"called_at":time.strftime("%Y-%m-%d %H:%M:%S %Z"),"seconds":sec,"retries":err,"n_sent":len(prots),
            "similarity_dbs":[x[0]+"="+os.path.basename(x[1]) for x in (db[0] if db else [])],"stages":stages,"features":F,
            "event_times":[[e["tool_name"],e.get("execute_time") or e.get("execution_time")] for e in ev]}
