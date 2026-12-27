"""Why does the fast route's draft lose or gain a reaction against the full pipeline? Trace each one (whole strings) to the genes behind it."""
from lib import *
def key(l):
    if len(l)!=1: return None
    c,s,d,n=l[0]; s=int(s); return (c,d,s+n-1 if d=="+" else s-n+1)
def whole(s): return {r for r in ROLE_RXN.get(FM.convert_to_search_role(norm(s)),set())} if s else set()
S=json.load(open(O+"/out/models_summary.json"))["vs_B1"]["whole|fastE2E_vs_B1"]["detail"]; T=collections.Counter(); W=[]
for x in S:
    g=x["genome"]; G={y["id"]:y for y in gz(f"{O}/data/calls/{g}.json.gz")["genes"]}; E={(G[f["id"]]["contig"],G[f["id"]]["strand"],G[f["id"]]["end"] if G[f["id"]]["strand"]=="+" else G[f["id"]]["start"]):f for f in gz(f"{O}/out/fastE2E/{g}.json.gz")["features"]}
    B={key(f["location"]):f for f in b1(g)}
    for d,ids,X,Y in (("lost",x["lost_ids"],B,E),("gained",x["gained_ids"],E,B)):
        for r in ids:
            r0=r.replace("_c0",""); hit=[(k,f) for k,f in X.items() if f.get("function") and r0 in whole(f["function"])]
            if not hit: why="not traced"; ex=""
            else: k,f=hit[0]; o=Y.get(k); why="gene not called by the other" if o is None else "other start or same gene, blank in the other" if hyp(o.get("function")) else "same gene, different name"; ex=f["function"][:60]+" | "+str(o and o.get("function"))[:60]
            T[d,why]+=1; W.append((g,d,r,why,ex))
print(T); [print(w) for w in W]; json.dump({" | ".join(k):v for k,v in T.items()},open(O+"/out/reaction_causes.json","w"),indent=1)
