"""Draft gene-backed reactions of every arm against BV-BRC's own and against B1 (all 40 genomes; no solving needed)."""
from lib import *
A=json.load(open(O+"/out/model_units.json")); D=json.load(open(O+"/out/drafts.json")); R={}
for m in ("whole","split"):
    for ref in ("BV","B1"):
        for a in ("BV","B1","A3n","fastE2E","A3"):
            if a==ref: continue
            t=[(g,set(D[A[f"{g}|{ref}|{m}"]]["gene_rxns"]),set(D[A[f"{g}|{a}|{m}"]]["gene_rxns"])) for g in IDS]
            l=[len(p-q) for _,p,q in t]; n=[len(q-p) for _,p,q in t]
            R[f"{m}|{a} vs {ref}"]=dict(ref_rxns=sum(len(p) for _,p,_ in t),lost=sum(l),gained=sum(n),lost_median=st.median(l),gained_median=st.median(n),lost_max=max(l),genomes_with_loss=sum(x>0 for x in l),genomes_with_gain=sum(x>0 for x in n),identical=sum(p==q for _,p,q in t),jac_median=round(st.median(jacc(p,q) for _,p,q in t),4),jac_min=round(min(jacc(p,q) for _,p,q in t),4),
                same_draft=sum(D[A[f"{g}|{ref}|{m}"]]["key"]==D[A[f"{g}|{a}|{m}"]]["key"] for g in IDS),worst=sorted(((len(p-q),len(q-p),g) for g,p,q in t),reverse=True)[:4])
json.dump(R,open(O+"/out/draft_compare.json","w"),indent=1)
for k,v in R.items(): print(k,json.dumps(v))
