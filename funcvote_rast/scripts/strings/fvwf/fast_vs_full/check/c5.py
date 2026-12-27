import gzip,json,os,collections,re,statistics as st
V=os.path.expanduser("~/prfba_funcvote/venue_pilot"); O=os.path.expanduser("~/prfba_funcvote/fvwf/fast_vs_full")
IDS=[l.split("\t")[0] for l in open(V+"/inputs/sample.tsv").read().splitlines()[1:]]
gz=lambda p: json.load(gzip.open(p)); H=lambda s: not (s or "").strip() or (s or "").strip().lower().endswith("hypothetical protein"); S=lambda s:(s or "").strip()
src=json.load(open(O+"/out/similarity_source_genomes.json"))
print("Micrarchaeota",src.get("1974417.3")); print("Roizman",src.get("1974862.3")); print("Acidoferrum",sorted(src["3069120.67"].items(),key=lambda x:-x[1])[:8]); print("Aurora",sorted(src["2714958.4"].items(),key=lambda x:-x[1])[:6]); print("unc Methylomirabilota",src.get("991135.10")); print("unc Actino",src.get("3039803.1113"))
fr=[]
for g,c in src.items(): fr.append((g,sum(c.values())))
SELF={"397291.7":"Lachnospiraceae bacterium A4","1423815.3":"Lactobacillus versmoldensis KCTC 3814","888833.12":"Streptococcus australis ATCC 700641"}
print("self-genome hits",{g:src[g].get(x) for g,x in SELF.items()},"of",sum(x[1] for x in fr))
# recovered blanks (A3 blank and A3n named) by source genome, from fastE2E/names? use A3n annotations unavailable -> use names/real + fastE2E hit text by md5
rec=collections.Counter(); 
for g in IDS:
    R={r["patric_id"]:r for r in gz(f"{V}/inputs/{g}.proteins.json.gz")["rows"]}
    A={f["id"]:f.get("function") for f in gz(f"{V}/out/A3/{g}.json.gz")["features"]}; N={f["id"]:f.get("function") for f in gz(f"{V}/out/A3n/{g}.json.gz")["features"]}
    for i,r in R.items():
        if i in N and not H(r.get("product")) and H(A[i]) and not H(N[i]): rec["all"]+=1; rec[g]+=1
print("recovered",rec.most_common(12))
# names lost by dropping the name when BV-BRC hyp is included: total names per arm
t=collections.Counter()
for g in IDS:
    A={f["id"]:f.get("function") for f in gz(f"{V}/out/A3/{g}.json.gz")["features"]}; N={f["id"]:f.get("function") for f in gz(f"{V}/out/A3n/{g}.json.gz")["features"]}
    t["A3 named"]+=sum(not H(v) for v in A.values()); t["A3n named"]+=sum(not H(v) for v in N.values())
print(t)
B=gz(V+"/local_rasttk/3136229.3.B1_full.json.gz"); print(B.keys() if isinstance(B,dict) else type(B))
G=B.get("genome",B); print({k:(type(v).__name__,len(v) if hasattr(v,"__len__") else v) for k,v in G.items()})
ev=G.get("analysis_events"); t0=None
for e in ev: print(e["tool_name"],e.get("execute_time"),json.dumps(e.get("parameters"))[:120])
print({k:B[k] for k in B if isinstance(B[k],(int,float,str)) and len(str(B[k]))<100})
