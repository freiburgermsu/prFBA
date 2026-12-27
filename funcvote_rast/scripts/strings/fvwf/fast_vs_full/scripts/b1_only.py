"""Genes only the full pipeline calls (glimmer3 and other callers) and genes only pyrodigal calls: named, metabolic, length; and the reactions the fast route loses or gains against B1 in the drafts, with the genes behind them."""
from lib import *
def key(l):
    if len(l)!=1: return None
    c,s,d,n=l[0]; s=int(s); return (c,d,s+n-1 if d=="+" else s-n+1)
T=collections.Counter(); nm=collections.Counter(); per=[]
for g in IDS:
    G={x["id"]:x for x in gz(f"{O}/data/calls/{g}.json.gz")["genes"]}; E={f["id"]:f.get("function") for f in gz(f"{O}/out/fastE2E/{g}.json.gz")["features"]}
    e={(x["contig"],x["strand"],x["end"] if x["strand"]=="+" else x["start"]):i for i,x in G.items()}; b={key(f["location"]):f for f in b1(g) if key(f["location"])}; ff={norm(v) for v in E.values() if not hyp(v)}; bf={norm(f["function"]) for f in b.values() if not hyp(f["function"])}
    for k,f in b.items():
        if k not in e:
            L=int(f["location"][0][3]); T["B1 only"]+=1; T["B1 only named"]+=not hyp(f["function"]); T["B1 only metabolic"]+=bool(rxns(f["function"])); T["B1 only under 300 nt"]+=L<300; T["B1 only named, name nowhere else in the fast set"]+=(not hyp(f["function"])) and norm(f["function"]) not in ff
            if not hyp(f["function"]): nm[f["function"][:50]]+=1
    for k,i in e.items():
        if k not in b: T["fast only"]+=1; T["fast only named"]+=not hyp(E[i]); T["fast only metabolic"]+=bool(rxns(E[i])); T["fast only partial"]+=G[i]["partial"]
print(json.dumps(T,indent=0)); print(nm.most_common(12))
A=json.load(open(O+"/out/model_units.json")); D=json.load(open(O+"/out/drafts.json")); W=[]
for g in IDS:
    for a in ("A3n","fastE2E","A3"):
        p,q=(set(D[A[f"{g}|{x}|whole"]]["gene_rxns"]) for x in ("B1",a)); W+= [(g,a,"lost",r) for r in sorted(p-q)]+[(g,a,"gained",r) for r in sorted(q-p)]
import csv; w=csv.writer(open(O+"/out/reactions_vs_B1.tsv","w"),delimiter="\t"); w.writerow(("genome","arm","change","reaction")); w.writerows(W)
json.dump(T,open(O+"/out/b1_only.json","w"),indent=1)
