"""Why do 8% of BV-BRC proteins have no identical protein in the pyrodigal set?  Match genes by contig, strand and stop position; also: which stage names what BV-BRC calls hypothetical."""
from lib import *
def key_loc(l):       # B1: [[contig, 5' start, strand, length]] (single exon)
    if len(l)!=1: return None
    c,s,d,n=l[0]; s=int(s); return (c,d,s+n-1 if d=="+" else s-n+1)
T=collections.Counter(); per=[]; ex=collections.Counter(); rx_nomatch=collections.Counter(); near=0
for g in IDS:
    G=gz(f"{O}/data/calls/{g}.json.gz")["genes"]; E={f["id"]:f.get("function") for f in gz(f"{O}/out/fastE2E/{g}.json.gz")["features"]}
    e={(x["contig"],x["strand"],x["end"] if x["strand"]=="+" else x["start"]):x for x in G}; em={x["md5"] for x in G}; b={key_loc(f["location"]):f for f in b1(g)}; bm={f["protein_md5"] for f in b1(g)}; c=collections.Counter(); bi=[]
    for r in bvrows(g):
        k=(r["accession"],r["strand"],r["end"] if r["strand"]=="+" else r["start"]); n=not hyp(r.get("product")); m=r.get("aa_sequence_md5"); w="named" if n else "hyp"
        s="identical protein" if m in em else "same stop, other start" if k in e else "not called"; c[w,s]+=1; c[w,"total"]+=1; c[w,"B1 "+("identical protein" if m in bm else "same stop, other start" if k in b else "not called")]+=1
        if s=="same stop, other start" and n: f=E[e[k]["id"]]; c["named","same stop: same name"]+= (f or "").strip()==r["product"].strip(); c["named","same stop: blank"]+=hyp(f)
        if s=="not called" and n: ex[r["product"][:60]]+=1; c["named not called","lt 60 aa"]+=(r.get("aa_length") or 0)<60; c["named not called","lt 100 aa"]+=(r.get("aa_length") or 0)<100; c["named not called","metabolic"]+=bool(rxns(r["product"])); c["named not called","also not in B1"]+=not(m in bm or k in b)
    p=sum(x["partial"] for x in G); c["e2e","partial"]+=p; c["e2e","total"]+=len(G); c["e2e","partial in B1 as identical"]+=sum(x["partial"] and x["md5"] in bm for x in G)
    ks={k for k in b if k}; c["e2e","stop in B1"]+=sum(k in ks for k in e); c["B1","total"]+=len(ks); c["B1","stop in e2e"]+=sum(k in e for k in ks); T+=c
json.dump({" | ".join(k):v for k,v in T.items()},open(O+"/out/calls_diff.json","w"),indent=1); [print(k,v) for k,v in sorted(T.items())]; print(ex.most_common(25))
# stage that named genes BV-BRC calls hypothetical, and stage that filled genes at all, in fastE2E and names/real
S=collections.Counter(); H=collections.Counter()
for g in IDS:
    G={x["id"]:x["md5"] for x in gz(f"{O}/data/calls/{g}.json.gz")["genes"]}; bv={r["aa_sequence_md5"]:r for r in bvrows(g) if r.get("aa_sequence_md5")}
    for f in gz(f"{O}/out/fastE2E/{g}.json.gz")["features"]:
        if hyp(f.get("function")): S["blank"]+=1; continue
        S[f["src"]]+=1; r=bv.get(G[f["id"]])
        if r is not None and hyp(r.get("product")): H[f["src"]]+=1
print("names by stage",S); print("BV-BRC hypothetical, named by",H); json.dump({"named_by_stage":S,"bv_hypothetical_named_by":H},open(O+"/out/stage_counts.json","w"),indent=1)
