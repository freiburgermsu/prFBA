import json,os,collections,statistics as st
O=os.path.expanduser("~/prfba_funcvote/fvwf/fast_vs_full"); V=os.path.expanduser("~/prfba_funcvote/venue_pilot")
IDS=[l.split("\t")[0] for l in open(V+"/inputs/sample.tsv").read().splitlines()[1:]]
A=json.load(open(O+"/out/model_units.json")); D=json.load(open(O+"/out/drafts.json"))
M={}
for p in os.listdir(O+"/out/models"):
    if p.endswith(".json") and not p.endswith(".model.json"):
        r=json.load(open(O+"/out/models/"+p)); M[r["unit"]]=r
print(len(M),"built",collections.Counter(r["status"] for r in M.values()),"distinct draft keys among arms",len({D[u]["key"] for u in A.values()}),"among built",len({D[u]["key"] for u in M}),len(A))
r=next(iter(M.values()))["record"]; print({k:(list(v)[:8] if isinstance(v,(dict,list)) else v) for k,v in r.items()}); print(r["gapfill"].keys(),r["gs_atp"],r["sanity_gate"])
grp=collections.defaultdict(list); [grp[D[u]["key"]].append(u) for u in M]
for k,us in grp.items():
    if len(us)>1:
        s=[(sorted(M[u]["record"]["final"]["rxns"]),json.dumps(M[u]["record"]["biolog"],sort_keys=True),round(M[u]["record"]["growth"]["glucose"],8)) for u in us]
        print("dup draft",len(us),"same rxns",all(x[0]==s[0][0] for x in s),"same biolog values",all(x[1]==s[0][1] for x in s),[x[2] for x in s])
BY={D[u]["key"]:M[u] for u in M}
get=lambda g,a,m: BY[D[A[f"{g}|{a}|{m}"]]["key"]]["record"]
def bio(R): return {(p,m):v>1e-5 for p,x in R["biolog"].items() for m,v in x.items()}
atp=[(k,v["record"]["gs_atp"]) for k,v in BY.items() if max([x for x in v["record"]["gs_atp"].values() if isinstance(x,(int,float))] or [0])>1e-6]; print("atp fails (any key)",len(atp),atp[:4])
print("gapfill errors",sum(bool(v["record"]["gapfill"].get("error")) for v in BY.values()),"sanity fail",sum(not v["record"]["sanity_gate"]["pass"] for v in BY.values()))
for m in("whole","split"):
    pos={a:sum(sum(bio(get(g,a,m)).values()) for g in IDS) for a in("BV","B1","A3n","fastE2E","A3")}; print(m,"growth positives",pos,"n",sum(len(bio(get(g,"B1",m))) for g in IDS),"genomes with <=15 pos",sum(sum(bio(get(g,"B1",m)).values())<=15 for g in IDS))
    for ref in("B1","BV"):
      for a in("B1","A3n","fastE2E","A3"):
        if a==ref: continue
        c=collections.Counter(); fd=[]; fl=[]; gl=[]
        for g in IDS:
            P,Q=get(g,ref,m),get(g,a,m); p,q=set(P["draft"]["gene_rxns"]),set(Q["draft"]["gene_rxns"]); c["ref"]+=len(p); c["lost"]+=len(p-q); c["gain"]+=len(q-p); c["ident"]+=p==q; c["gloss"]+=bool(p-q)
            x,y=set(P["final"]["rxns"]),set(Q["final"]["rxns"]); 
            gp,gq=x-p,y-q
            fd.append(len(x^y)); c["final_differs"]+=x!=y; c["gf_n_changed"]+=P["gapfill"]["n_new_rxn"]!=Q["gapfill"]["n_new_rxn"]; c["final_sym"]+=len(x^y)
            b1,b2=bio(P),bio(Q); f=sum(b1[k]!=b2[k] for k in b1); c["flips"]+=f; c["gflip"]+=f>0; 
            if f: fl.append((g,f,sum(b1.values()),sum(b2.values())))
            u,v=P["growth"]["glucose"],Q["growth"]["glucose"]; 
            if abs(u-v)>0.01*u: gl.append((g,round(u,4),round(v,4)))
            uc,vc=P["growth"]["complete"],Q["growth"]["complete"]; c["complete>1%"]+=abs(uc-vc)>0.01*uc
            c["any consequence"]+= f>0 or x!=y or abs(u-v)>0.01*u
        print(m,a,"vs",ref,dict(c),"max final diff",max(fd),"flips",fl,"glc>1%",gl)
