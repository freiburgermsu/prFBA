"""Task 1: per gene, A3 (placeholder name) vs A3n (real name) vs B1, over genes BV-BRC names."""
from lib import *
import csv
tot=collections.Counter(); rows=[]; left=[]; db=collections.Counter()
for g in IDS:
    bv={r["patric_id"]:r for r in bvrows(g)}; A3={f["id"]:f.get("function") for f in route("A3",g)["features"]}; jn=route("A3n",g); A3n={f["id"]:f.get("function") for f in jn["features"]}
    B={f["protein_md5"]:f.get("function") for f in b1(g)}; dbs=simdb(jn); c=collections.Counter()
    for i,b in bv.items():
        if i not in A3n: continue
        p=(b.get("product") or "").strip(); a,n=A3.get(i),A3n.get(i); f=B.get(b["aa_sequence_md5"],"UNMATCHED"); 
        if hyp(p):
            c["bv_hyp"]+=1; c["bv_hyp_A3n_named"]+=not hyp(n); c["bv_hyp_A3_named"]+=not hyp(a); c["bv_hyp_B1_named"]+= f!="UNMATCHED" and not hyp(f); continue
        c["named"]+=1; c["A3_blank"]+=hyp(a); c["A3n_blank"]+=hyp(n); c["A3_same"]+=(a or "").strip()==p; c["A3n_same"]+=(n or "").strip()==p
        if f!="UNMATCHED": c["b1m"]+=1; c["B1_blank"]+=hyp(f); c["B1_same"]+=(f or "").strip()==p; c["B1_same_A3n"]+=(f or "").strip()==(n or "").strip()
        if hyp(a):
            k="gain_same" if (n or "").strip()==p else "still_blank" if hyp(n) else "gain_other"; c[k]+=1
            if f!="UNMATCHED" and (f or "").strip()==p: c["B1only"]+=1; c["B1only_recovered"]+=(n or "").strip()==p
        if (n or "").strip()!=p:
            left.append(dict(genome=g,gene=i,name=NM[g]["genome_name"],db="|".join(dbs),aa=b.get("aa_length"),bvbrc=p,A3n=n,A3=a,B1=f,kind="blank" if hyp(n) else "different",metabolic=bool(rxns(p) or rxns(n)),
                rxn_same=rxns(p)==rxns(n),B1_kind="unmatched" if f=="UNMATCHED" else "same as BV-BRC" if (f or "").strip()==p else "blank" if hyp(f) else "same as A3n" if (f or "").strip()==(n or "").strip() else "third"))
    rows.append(dict(genome=g,name=NM[g]["genome_name"],inserted=[l for l in open(V+"/inputs/sample.tsv") if l.startswith(g+"\t")][0].split("\t")[-1].strip(),db="|".join(dbs),**c)); tot+=c; db["db" if dbs else "none",]+=1
    for k in ("named","A3_blank","A3n_blank","gain_same","still_blank","B1_blank"): db["db" if dbs else "none",k]+=c[k]
json.dump({"pooled":tot,"by_db":{"|".join(k):v for k,v in db.items()}},open(O+"/out/cause.json","w"),indent=1)
keys=sorted({k for r in rows for k in r},key=lambda k:(k not in("genome","name","inserted","db"),k)); w=csv.DictWriter(open(O+"/out/cause_per_genome.tsv","w"),keys,delimiter="\t",restval=0); w.writeheader(); w.writerows(rows)
w=csv.DictWriter(open(O+"/out/a3n_leftover_genes.tsv","w"),left[0].keys(),delimiter="\t"); w.writeheader(); w.writerows(left)
print(json.dumps(tot,indent=0)); print(json.dumps({"|".join(k):v for k,v in db.items()}))
for r in rows: print(r["genome"],r["name"][:38],r["inserted"],r["db"],"named",r["named"],"A3blank",r["A3_blank"],"A3nblank",r["A3n_blank"],"diff",r["named"]-r["A3n_same"]-r["A3n_blank"],"B1blank",r["B1_blank"])
K=collections.Counter((x["kind"],x["B1_kind"],x["metabolic"]) for x in left); print(K)
