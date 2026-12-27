import gzip,json,os,collections,re,sys
sys.path.insert(0,os.path.expanduser("~/prfba_funcvote/fvwf/fast_vs_full/scripts"))
from lib import *   # only the pilot scorer's rxns()/hyp()
# 1 cause of reactions B1 (and A3n) gain over BV-BRC
A=json.load(open(O+"/out/model_units.json")); D=json.load(open(O+"/out/drafts.json"))
whole=lambda s: ROLE_RXN.get(FM.convert_to_search_role(norm(s)),set()) if s else set()
c=collections.Counter(); perg={}
for g in IDS:
    P=set(D[A[f"{g}|BV|whole"]]["gene_rxns"]); Q=set(D[A[f"{g}|A3n|whole"]]["gene_rxns"]); gain={x.replace("_c0","") for x in Q-P}
    R={r["patric_id"]:r for r in bvrows(g)}; why=collections.defaultdict(set)
    for f in route("A3n",g)["features"]:
        for x in whole(f.get("function"))&gain: why[x].add("BV hyp" if hyp(R[f["id"]].get("product")) else "BV named otherwise")
    k=collections.Counter()
    for x in gain:
        w=why.get(x); t="untraced" if not w else "BV hyp only" if w=={"BV hyp"} else "BV named otherwise only" if w=={"BV named otherwise"} else "both"; c[t]+=1; k[t]+=1
    perg[g]=dict(k)
print("A3n gains vs BV",c,sum(c.values())); print(sorted(perg.items(),key=lambda x:-sum(x[1].values()))[:14])
ins={l.split("\t")[0]:l.split("\t") for l in open(V+"/inputs/sample.tsv").read().splitlines()[1:]}
s=collections.Counter(); n=collections.Counter()
for g,k in perg.items(): s[ins[g][1],ins[g][2]]+=sum(k.values()); n[ins[g][1],ins[g][2]]+=1
print("gain by stratum",s,n)
# 2 similarity accuracy, placeholder+close_family main
M=[g for g in os.listdir(O+"/out/names/real")]
z=collections.Counter()
for p in os.listdir(O+"/out/names/placeholder+close_family"):
    j=gz(f"{O}/out/names/placeholder+close_family/{p}"); g=j["genome_id"]
    e="x" if g in("397291.7","3069120.67") else "m"; bv={r["patric_id"]:r.get("product") for r in bvrows(g)}
    for f in j["features"]:
        if f["src"]=="annotate_proteins_similarity" and not hyp(f["function"]):
            b=bv[f["id"]]
            if hyp(b): z[e,"bvhyp"]+=1; continue
            z[e,"n"]+=1; z[e,"same"]+=b.strip()==f["function"].strip(); a1,b1_=rxns(f["function"]),rxns(b); z[e,"samerx"]+=a1==b1_
            if a1 or b1_: z[e,"metab"]+=1; z[e,"metab_ok"]+=a1==b1_; z[e,"adds"]+=bool(a1-b1_)
print(dict(z))
# 3 traced B1
B=gz(V+"/local_rasttk/3136229.3.B1_full.json.gz"); ev=B["analysis_events"]; t0=ev[0]["execute_time"]
for e in ev: print(e["tool_name"][-40:],round((e.get("execute_time") or e.get("execution_time") or 0)-t0,1))
