import gzip,json,os,collections,statistics as st,sys,re,csv
V=os.path.expanduser("~/prfba_funcvote/venue_pilot"); O=os.path.expanduser("~/prfba_funcvote/fvwf/fast_vs_full")
IDS=[l.split("\t")[0] for l in open(V+"/inputs/sample.tsv").read().splitlines()[1:]]
gz=lambda p: json.load(gzip.open(p))
H=lambda s: not (s or "").strip() or (s or "").strip().lower().endswith("hypothetical protein")
S=lambda s:(s or "").strip()
def stopkey_b1(l):
    if len(l)!=1: return None
    c,s,d,n=l[0]; s=int(s); n=int(n); return (c,d,s+n-1 if d=="+" else s-n+1)
T=collections.Counter(); src=collections.Counter(); sp=collections.Counter(); left=[]
rep=collections.Counter(); arch=[]
L={r["genome_id"]:r for r in json.load(open(O+"/data/lineage.json"))}
NM=json.load(open(V+"/local_rasttk/names.json"))
over=collections.Counter()
for g in IDS:
    R=gz(f"{V}/inputs/{g}.proteins.json.gz")["rows"]
    N=gz(f"{V}/out/A3n/{g}.json.gz"); Nf={f["id"]:f for f in N["features"]}
    A={f["id"]:f.get("function") for f in gz(f"{V}/out/A3/{g}.json.gz")["features"]}
    b=[f for f in gz(f"{V}/out/B1/{g}.json.gz")["features"] if f["type"] in("CDS","peg")]
    bm=collections.defaultdict(list); [bm[f["protein_md5"]].append(f) for f in b]; bs={stopkey_b1(f["location"]):f for f in b if stopkey_b1(f["location"])}
    E=gz(f"{O}/out/fastE2E/{g}.json.gz"); C={x["id"]:x for x in gz(f"{O}/data/calls/{g}.json.gz")["genes"]}
    em={}; es={}
    for f in E["features"]:
        x=C[f["id"]]; em[x["md5"]]=f.get("function"); es[(x["contig"],x["strand"],x["end"] if x["strand"]=="+" else x["start"])]=f.get("function")
    for r in R:
        p=S(r.get("product")); i=r["patric_id"]; k=(r["accession"],r["strand"],r["end"] if r["strand"]=="+" else r["start"]); m=r.get("aa_sequence_md5")
        if H(p): continue
        over["n"]+=1
        # overall recall: same name at same md5 or same stop
        e=em.get(m) if m in em else es.get(k,"NOCALL"); over["E same"]+= e!="NOCALL" and S(e)==p; over["E blank"]+= e!="NOCALL" and H(e); over["E nocall"]+=e=="NOCALL"
        q=bm[m][0].get("function") if m in bm else (bs[k].get("function") if k in bs else "NOCALL"); over["B same"]+= q!="NOCALL" and S(q)==p; over["B blank"]+=q!="NOCALL" and H(q); over["B nocall"]+=q=="NOCALL"
        if i not in Nf: continue
        n=Nf[i].get("function")
        if H(n):
            how="md5" if m in bm else "same stop" if k in bs else "nocall"
            fn=bm[m][0].get("function") if m in bm else bs[k].get("function") if k in bs else None
            T["blank",how,"B1 named same" if fn and S(fn)==p else "B1 named other" if fn and not H(fn) else "B1 blank" if how!="nocall" else "-"]+=1
            left.append((g,i,p,r.get("aa_length"),how,fn,L[g].get("genus")))
        elif S(n)!=p:
            how="md5" if m in bm else "same stop" if k in bs else "nocall"
            fn=bm[m][0].get("function") if m in bm else bs[k].get("function") if k in bs else None
            T["diff",how,"=BV" if fn and S(fn)==p else "=A3n" if fn and S(fn)==S(n) else "blank" if H(fn) else "third"]+=1
    # similarity sources
    if g in ("1974417.3","1974862.3","1874706.3"): arch.append((g,NM[g],L[g].get("superkingdom"),sum(H(A[i]) and not H(f.get("function")) for i,f in Nf.items()),sum(not H(f.get("function")) for f in Nf.values())))
    p=f"{O}/out/names/real/{g}.json.gz"
    if os.path.exists(p):
        q=gz(p)
        for f in q["features"]: rep["n"]+=1; rep["diff"]+=S(f.get("function"))!=S(Nf[f["id"]].get("function"))
        rep["files"]+=1; print("rep",g,q["called_at"],N["called_at"])
print(sum(v for k,v in T.items() if k[0]=="blank")); [print(k,v) for k,v in sorted(T.items())]
print(dict(over), {k:round(v/over["n"],4) for k,v in over.items()})
print(rep); print(arch)
print(st.median([int(x[3] or 0) for x in left])); 
c=collections.Counter(x[0] for x in left); print(c)
for x in left[::4]: print(x)
