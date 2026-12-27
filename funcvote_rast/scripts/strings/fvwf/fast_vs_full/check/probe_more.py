"""Are there similarity databases the 1,078 count missed? Probe genus words from NCBI names in GTDB r232 metadata (bac+ar) that were not probed."""
import gzip,csv,json,os,re,collections,time,glob
from modelseedpy.core.rpcclient import RPCClient
csv.field_size_limit(10**9); O=os.path.expanduser("~/prfba_funcvote/fvwf/fast_vs_full"); G=json.load(open(O+"/data/genus_dbs.json")); done={w.lower() for w in G["probed"]}
print("probed",len(G["probed"]),"has_db",len(G["has_db"]),"distinct files",len(set(G["has_db"].values())),"distinct lower",len({k.lower() for k in G["has_db"]}))
W=collections.Counter(); AR=set()
for p in glob.glob("/home/freiburger/Documents/prFBA/region_validation/picrust2_comparison/data/mag_arm/gtdb/*metadata*r232*.tsv.gz")+glob.glob("/home/freiburger/Documents/gtdbtk_data/**/ar53_metadata*",recursive=True):
    print(p); o=gzip.open if p.endswith("gz") else open
    with o(p,"rt") as fh:
        r=csv.reader(fh,delimiter="\t"); h=next(r); a=h.index("ncbi_organism_name"); b=h.index("ncbi_taxonomy")
        for x in r:
            ws={x[a].split(" ")[0]}|{re.sub(r"^\w__","",t).split(" ")[0] for t in x[b].split(";")}
            for w in ws:
                w=w.strip("[]'\""); 
                if w and w.lower() not in done and re.fullmatch(r"[A-Za-z][\w\-]+",w): W[w]+=1
                if w and "Archaea" in x[b]: AR.add(w)
# BV-BRC genome names in the local lineage/map files
low={}
for w,n in W.items(): low.setdefault(w.lower(),w)
L=sorted(low.values()); print("new words",len(L))
c=RPCClient("https://tutorial.theseed.org/services/genome_annotation"); c.timeout=600; F={}
for i in range(0,len(L),5000):
    g={"id":"probe","scientific_name":"zzz none","domain":"Bacteria","genetic_code":11,"features":[{"id":"p1","type":"CDS","function":"probe","protein_translation":"MKKLLAAAAVAAA"}],"close_genomes":[{"genome":"0.0","genome_name":w+" x","closeness_measure":0,"analysis_method":"x"} for w in L[i:i+5000]]}
    r=c.call("GenomeAnnotation.run_pipeline",[g,{"stages":[{"name":"annotate_proteins_similarity","similarity_parameters":{"annotate_null_only":1}}]}]); r=r[0] if isinstance(r,list) else r
    ev=[e for e in r["analysis_events"] if e["tool_name"]=="annotate_proteins_similarity"][-1]; F.update({x[0]:os.path.basename(x[1]) for x in ev["parameters"]}); print(i,len(F),flush=True); time.sleep(2)
new=set(F.values())-{os.path.basename(v) for v in G["has_db"].values()}
json.dump({"probed_n":len(L),"found":F,"new_files":sorted(new)},open(O+"/check/probe_more.json","w"),indent=1); print("found",len(F),"new db files",len(new),sorted(new)[:200]); print("archaeal",[w for w in F if w in AR]); print("counts",[(w,W[w]) for w in F][:60])
print("archaeal among known", [w for w in G["has_db"] if w in AR][:50])
