"""Task 3: each arm's model against the model from BV-BRC's own strings, whole and split; gates as score.model_gates."""
from lib import *
import csv
A=json.load(open(O+"/out/model_units.json")); GT,AT=1e-5,1e-6; PRE=("Carbon","Nitrogen","Phosphate","Sulfate")
DR=json.load(open(O+"/out/drafts.json")); BYK={}      # models are looked up by draft: equal drafts give equal models (drafts.py)
for p_ in os.listdir(O+"/out/models"):
    if p_.endswith(".json") and not p_.endswith(".model.json"):
        r_=json.load(open(O+"/out/models/"+p_))
        if r_["status"]=="ok": BYK[DR[r_["unit"]]["key"]]=r_
def load(u): return BYK.get(DR[u]["key"]) if u in DR else None
def gates(R):
    if R["gapfill"].get("error"): return "gapfill_error"
    if not R["sanity_gate"]["pass"]: return "sanity_gate"
    if R["growth"]["glucose"]<=GT: return "no_growth_on_glucose"
    if R["gs_atp"].get("empty",0)>AT: return "atp_from_nothing"
    return "pass"
def bio(R): return {f"{p}|{m}":v>GT for p,x in R["biolog"].items() for m,v in x.items()}
rows=[]; miss=[]
for g in IDS:
    for m in ("whole","split"):
        B=load(A[f"{g}|BV|{m}"])
        if not B: miss.append((g,"BV",m)); continue
        b=B["record"]; bg,bb=set(b["draft"]["gene_rxns"]),bio(b)
        for a in ("BV","B1","A3n","fastE2E","A3"):
            X=load(A.get(f"{g}|{a}|{m}",""))
            if not X: miss.append((g,a,m)); continue
            x=X["record"]; xg,xb=set(x["draft"]["gene_rxns"]),bio(x); d=[k for k in bb if bb[k]!=xb[k]]
            rows.append(dict(genome=g,name=NM[g]["genome_name"],mode=m,arm=a,template=X["template"],n_fn=X["n_fn"],same_set=A[f"{g}|{a}|{m}"]==A[f"{g}|BV|{m}"],draft_gene_rxn=len(xg),lost=len(bg-xg),gained=len(xg-bg),draft_jac=round(jacc(bg,xg),4),
                gapfilled=x["gapfill"]["n_new_rxn"],d_gapfilled=x["gapfill"]["n_new_rxn"]-b["gapfill"]["n_new_rxn"],final_jac=round(jacc(set(b["final"]["rxns"]),set(x["final"]["rxns"])),4),glucose=x["growth"]["glucose"],d_glucose=round(x["growth"]["glucose"]-b["growth"]["glucose"],6),
                complete=x["growth"]["complete"],biolog_n=len(bb),biolog_grow=sum(xb.values()),biolog_flips=len(d),biolog_lost=sum(bb[k] for k in d),biolog_gained=sum(xb[k] for k in d),biolog_agree=round(1-len(d)/len(bb),4),gate=gates(x),atp_empty=x["gs_atp"].get("empty",0),bv_gate=gates(b)))
w=csv.DictWriter(open(O+"/out/models_vs_bv.tsv","w"),rows[0].keys(),delimiter="\t"); w.writeheader(); w.writerows(rows)
S={}
for m in ("whole","split"):
    for a in ("BV","B1","A3n","fastE2E","A3"):
        r=[x for x in rows if x["mode"]==m and x["arm"]==a]
        if not r: continue
        f=lambda k,h=st.median: round(h(x[k] for x in r),4)
        S[f"{m}|{a}"]=dict(genomes=len(r),lost_median=f("lost"),lost_total=sum(x["lost"] for x in r),lost_max=f("lost",max),gained_median=f("gained"),gained_total=sum(x["gained"] for x in r),gained_max=f("gained",max),draft_jac_median=f("draft_jac"),draft_jac_min=f("draft_jac",min),d_gapfilled_mean=round(st.mean(x["d_gapfilled"] for x in r),2),
            gapfilled_median=f("gapfilled"),biolog_agree_median=f("biolog_agree"),biolog_agree_mean=round(st.mean(x["biolog_agree"] for x in r),4),biolog_agree_min=f("biolog_agree",min),glucose_grow=sum(x["glucose"]>GT for x in r),gates=dict(collections.Counter(x["gate"] for x in r)),
            any_draft_change=sum(x["lost"]+x["gained"]>0 for x in r),any_loss=sum(x["lost"]>0 for x in r),any_biolog_flip=sum(x["biolog_flips"]>0 for x in r),gapfill_changed=sum(x["d_gapfilled"]!=0 for x in r))
# the question of the task: the fast route against the full pipeline itself, not against BV-BRC
C={}
for m in ("whole","split"):
    for a in ("A3n","fastE2E","A3"):
        t=[]
        for g in IDS:
            p,q=load(A[f"{g}|B1|{m}"]),load(A.get(f"{g}|{a}|{m}",""))
            if not p or not q: continue
            p,q=p["record"],q["record"]; P,Q=set(p["draft"]["gene_rxns"]),set(q["draft"]["gene_rxns"]); pb,qb=bio(p),bio(q)
            t.append(dict(genome=g,lost=len(P-Q),gained=len(Q-P),lost_ids=sorted(P-Q),gained_ids=sorted(Q-P),d_gapfilled=q["gapfill"]["n_new_rxn"]-p["gapfill"]["n_new_rxn"],flips=sum(pb[k]!=qb[k] for k in pb),gate_b1=gates(p),gate=gates(q)))
        if t: C[f"{m}|{a}_vs_B1"]=dict(genomes=len(t),lost_total=sum(x["lost"] for x in t),gained_total=sum(x["gained"] for x in t),any_draft_change=sum(x["lost"]+x["gained"]>0 for x in t),any_loss=sum(x["lost"]>0 for x in t),any_flip=sum(x["flips"]>0 for x in t),flips_total=sum(x["flips"] for x in t),gapfill_changed=sum(x["d_gapfilled"]!=0 for x in t),gate_differs=[(x["genome"],x["gate_b1"],x["gate"]) for x in t if x["gate"]!=x["gate_b1"]],detail=[x for x in t if x["lost"]+x["gained"]+x["flips"] or x["d_gapfilled"]])
json.dump({"vs_BV":S,"vs_B1":C,"missing":miss},open(O+"/out/models_summary.json","w"),indent=1)
for k,v in S.items(): print(k,json.dumps(v))
for k,v in C.items(): print(k,json.dumps({a:b for a,b in v.items() if a!="detail"}))
print("missing",len(miss),miss[:10])
