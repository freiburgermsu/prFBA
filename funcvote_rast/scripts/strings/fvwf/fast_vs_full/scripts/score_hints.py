from lib import *
T=collections.Counter(); D=[]; ex=[]
for p in sorted(os.listdir(O+"/out/names/nodb+relatives")):
    j=gz(f"{O}/out/names/nodb+relatives/{p}"); g=j["genome_id"]; a={f["id"]:f.get("function") for f in route("A3n",g)["features"]}; bv={r["patric_id"]:r.get("product") for r in bvrows(g)}; k=collections.Counter()
    base=set().union(*[rxns(v) for v in a.values()]); now=set().union(*[rxns(f.get("function")) for f in j["features"]])
    for f in j["features"]:
        k["genes"]+=1; k["named_before"]+=not hyp(a[f["id"]]); k["named_after"]+=not hyp(f["function"])
        if f["src"]=="annotate_proteins_similarity" and not hyp(f["function"]):
            k["by_similarity"]+=1; k["bv_hypothetical"]+=hyp(bv[f["id"]]); k["metabolic"]+=bool(rxns(f["function"])); ex.append((g,f["function"][:70]))
    k["new_template_rxns"]=len(now-base); T+=k; D.append(dict(genome=g,name=NM[g]["genome_name"],dbs=j["similarity_dbs"],seconds=j["seconds"],**k)); print(D[-1])
print(T); print(ex[::max(1,len(ex)//15)]); json.dump({"pooled":T,"per_genome":D},open(O+"/out/hints_summary.json","w"),indent=1)
