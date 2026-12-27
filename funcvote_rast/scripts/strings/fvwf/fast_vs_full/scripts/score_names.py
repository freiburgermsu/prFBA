"""Task 4: blanks and agreement with BV-BRC for each organism name sent (same proteins). Also names given only by the similarity stage."""
from lib import *
import csv
VAR=["real","gtdb_suffix","placeholder","wrong_genus","genus_alone","placeholder+close_real","placeholder+close_family","real+close_family","uncultured"]
MAIN=["114652.24","53346.255","83456.17","3136229.3","38284.109","2049040.739","2707299.3","1495066.10"]; EXTRA=["397291.7","3069120.67"]
rows=[]; pool={}
for setn,gs in (("main",MAIN),("extra",EXTRA)):
    for v in VAR:
        c=collections.Counter(); x=collections.Counter(); sec=[]; n=0
        for g in gs:
            p=f"{O}/out/names/{v}/{g}.json.gz"
            if not os.path.exists(p): continue
            n+=1; j=gz(p); bv={r["patric_id"]:r for r in bvrows(g)}; sec.append(j["seconds"]); pr=[]; k=collections.Counter()
            real={f["id"]:f.get("function") for f in gz(f"{O}/out/names/real/{g}.json.gz")["features"]} if os.path.exists(f"{O}/out/names/real/{g}.json.gz") else {}
            for f in j["features"]:
                b=bv.get(f["id"]); fn=f.get("function")
                if b is None: continue
                k["genes"]+=1; k["named_any"]+=not hyp(fn); k["same_as_real_name"]+=(fn or "").strip()==(real.get(f["id"]) or "").strip()
                if f["src"]=="annotate_proteins_similarity" and not hyp(fn):
                    k["sim_named"]+=1
                    if hyp(b.get("product")): k["sim_bv_hyp"]+=1
                    else: k["sim_bv_named"]+=1; k["sim_same"]+=fn.strip()==b["product"].strip(); k["sim_same_rxn"]+=rxns(fn)==rxns(b["product"])
                if not hyp(b.get("product")): pr.append((b["product"],fn))
            q=ladder(pr); c+=q; x+=k; r=rate(q)
            rows.append(dict(set=setn,variant=v,genome=g,name_sent=j["name_sent"],close_sent="|".join(j["close_sent"] or []),dbs="|".join(j["similarity_dbs"]),seconds=j["seconds"],n_named=q["n"],blank=q["other_empty"]+q["other_hyp"],exact=q["exact"],exact_rate=r["exact"],rxn_metabolic=r["rxn_metabolic"],**k))
        if n:
            r=rate(c); pool[f"{setn}|{v}"]=dict(genomes=n,n=c["n"],blank=c["other_empty"]+c["other_hyp"],blank_rate=round((c["other_empty"]+c["other_hyp"])/c["n"],5),different=c["n"]-c["exact"]-c["other_empty"]-c["other_hyp"],exact_rate=round(c["exact"]/c["n"],5),
                rxn_same=round(c["rxn"]/c["n"],5),rxn_metabolic=round(c["rxn_metab_eq"]/c["rxn_metab_n"],5),metab_diff=c["rxn_metab_n"]-c["rxn_metab_eq"],seconds_median=st.median(sec),**x)
keys=[]; [keys.append(k) for r in rows for k in r if k not in keys]
w=csv.DictWriter(open(O+"/out/names_per_genome.tsv","w"),keys,delimiter="\t",restval=0); w.writeheader(); w.writerows(rows); json.dump(pool,open(O+"/out/names_summary.json","w"),indent=1)
for k,v in pool.items(): print(k,json.dumps(v))
