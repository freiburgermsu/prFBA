import gzip,json,os,collections,csv
V=os.path.expanduser("~/prfba_funcvote/venue_pilot"); O=os.path.expanduser("~/prfba_funcvote/fvwf/fast_vs_full")
gz=lambda p: json.load(gzip.open(p)); H=lambda s: not (s or "").strip() or (s or "").strip().lower().endswith("hypothetical protein")
S={l.split("\t")[0]:l.split("\t") for l in open(V+"/inputs/sample.tsv").read().splitlines()[1:]}
A=json.load(open(O+"/out/model_units.json")); D=json.load(open(O+"/out/drafts.json"))
def k1(l):
    if len(l)!=1: return None
    c,s,d,n=l[0]; s=int(s);n=int(n); return (c,d,s+n-1 if d=="+" else s-n+1)
T=collections.Counter(); Z=collections.defaultdict(collections.Counter)
for g in S:
    G={x["id"]:x for x in gz(f"{O}/data/calls/{g}.json.gz")["genes"]}; E={f["id"]:f.get("function") for f in gz(f"{O}/out/fastE2E/{g}.json.gz")["features"]}
    e={(x["contig"],x["strand"],x["end"] if x["strand"]=="+" else x["start"]):i for i,x in G.items()}
    cds=[f for f in gz(f"{V}/out/B1/{g}.json.gz")["features"] if f["type"] in("CDS","peg")]
    b={k1(f["location"]):f for f in cds if k1(f["location"])}; names={v.strip() for v in E.values() if not H(v)}
    st=("frag" if gz(f"{O}/data/calls/{g}.json.gz")["n_contigs"]>=100 else "contig")
    for k,f in b.items():
        if k not in e: T["B1only"]+=1; T["named"]+=not H(f["function"]); T["lt300"]+=int(f["location"][0][3])<300; T["name nowhere"]+=(not H(f["function"])) and f["function"].strip() not in names
    for k,i in e.items():
        if k not in b: T["fastonly"]+=1; T["fastonly named"]+=not H(E[i])
    P,Q=(set(D[A[f"{g}|{a}|whole"]]["gene_rxns"]) for a in("B1","fastE2E")); Z[st]["n"]+=1; Z[st]["ref"]+=len(P); Z[st]["lost"]+=len(P-Q); Z[st]["gain"]+=len(Q-P); Z[st]["genomes_loss"]+=bool(P-Q)
print(dict(T)); print({k:dict(v) for k,v in Z.items()})
