import gzip,json,os,collections,statistics as st,sys
V=os.path.expanduser("~/prfba_funcvote/venue_pilot"); O=os.path.expanduser("~/prfba_funcvote/fvwf/fast_vs_full")
IDS=[l.split("\t")[0] for l in open(V+"/inputs/sample.tsv").read().splitlines()[1:]]
gz=lambda p: json.load(gzip.open(p))
H=lambda s: not (s or "").strip() or (s or "").strip().lower().endswith("hypothetical protein")
T=collections.Counter(); per=[]
print("ids",len(IDS))
for g in IDS:
    R=gz(f"{V}/inputs/{g}.proteins.json.gz")["rows"]; bv=[r for r in R]
    a3j=gz(f"{V}/out/A3/{g}.json.gz"); a3nj=gz(f"{V}/out/A3n/{g}.json.gz"); b=gz(f"{V}/out/B1/{g}.json.gz"); e=gz(f"{O}/out/fastE2E/{g}.json.gz"); C=gz(f"{O}/data/calls/{g}.json.gz")
    A3={f["id"]:f.get("function") for f in a3j["features"]}; N={f["id"]:f.get("function") for f in a3nj["features"]}
    def dbs(j): return [x[0] for ev in j["analysis_events"] if ev["tool_name"]=="annotate_proteins_similarity" for x in (ev.get("parameters") or []) if isinstance(x,list) and "phage" not in json.dumps(x)]
    cds=[f for f in b["features"] if f["type"] in("CDS","peg")]
    c=collections.Counter()
    c["sent"]=len(N)
    for r in R:
        p=(r.get("product") or "").strip()
        if H(p): c["bvhyp"]+=1; continue
        c["bvnamed"]+=1
        i=r["patric_id"]
        if i not in N: c["bvnamed_notsent"]+=1; continue
        c["named"]+=1; c["A3b"]+=H(A3.get(i)); c["Nb"]+=H(N[i]); c["Nsame"]+=(N[i] or "").strip()==p
        if H(A3.get(i)) and (N[i] or "").strip()==p: c["gain"]+=1
    # rRNA
    rr=[f for f in b["features"] if f["type"]=="rna" and ("16S" in (f.get("function") or "") or "SSU" in (f.get("function") or ""))]
    L=[sum(int(x[3]) for x in f["location"]) for f in rr]
    types=collections.Counter(f["type"] for f in b["features"])
    # own name counts, distinct md5 and by feature
    bd={f["protein_md5"]:f.get("function") for f in cds}
    ed={}; cm={x["id"]:x["md5"] for x in C["genes"]}
    for f in e["features"]: ed[cm[f["id"]]]=f.get("function")
    c["e_genes_all"]=len(e["features"]); c["e_named_all"]=sum(not H(f.get("function")) for f in e["features"]); c["e_named_dist"]=sum(not H(v) for v in ed.values()); c["e_dist"]=len(ed)
    c["b_genes_all"]=len(cds); c["b_named_all"]=sum(not H(f.get("function")) for f in cds); c["b_named_dist"]=sum(not H(v) for v in bd.values()); c["b_dist"]=len(bd)
    sh=set(ed)&set(bd); c["sh"]=len(sh); c["sh_eq"]=sum((ed[m] or "").strip()==(bd[m] or "").strip() for m in sh); nn=[m for m in sh if not(H(ed[m]) and H(bd[m]))]; c["sh_nam"]=len(nn); c["sh_nam_eq"]=sum((ed[m] or "").strip()==(bd[m] or "").strip() for m in nn)
    c["t_b1"]=b["seconds"]; c["t_e"]=e["seconds"]; c["t_p"]=C["seconds"]; c["t_n"]=a3nj["seconds"]; c["t_a3"]=a3j.get("seconds") or 0
    T+=c
    per.append((g,e["name_sent"][:30],dbs(a3j),dbs(a3nj),e["similarity_dbs"],C["n_contigs"],b.get("genetic_code"),C["table"],len(rr),max(L or [0]),dict(types),c["named"],c["A3b"],c["Nb"],b["called_at"],a3nj.get("called_at"),e["called_at"],e["retries"]))
print(json.dumps(T,indent=0))
print("A3 db opened:",sum(bool(p[2]) for p in per),"A3n:",sum(bool(p[3]) for p in per))
for p in per: print(*p)
