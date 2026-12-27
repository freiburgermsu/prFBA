"""Task 2: fastE2E (pyrodigal calls + real name) vs BV-BRC and vs B1: genes matched by protein, function-string sets, named genes, template reactions, time."""
from lib import *
import csv, hashlib
md=lambda s: hashlib.md5(s.upper().rstrip("*").encode()).hexdigest()
def nh(v): return {norm(x) for x in v if not hyp(x)}
def rx(v,split=True): return set().union(*[rxns(x) for x in v if not hyp(x)] or [set()])
def cmp_sets(ref,oth):
    a,b=nh(ref),nh(oth); ra,rb=rx(ref),rx(oth)
    return dict(n_ref=len(a),n_oth=len(b),lost=len(a-b),gained=len(b-a),str_jac=jacc(a,b),rxn_ref=len(ra),rxn_oth=len(rb),rxn_lost=len(ra-rb),rxn_gained=len(rb-ra),rxn_jac=jacc(ra,rb))
rows=[]; pool={k:collections.Counter() for k in ("E2E_vs_BV","B1_vs_BV","E2E_vs_B1","A3n_vs_BV","A3n_vs_B1")}; T=[]
for g in IDS:
    R=bvrows(g); bv=collections.defaultdict(list); [bv[r["aa_sequence_md5"]].append(r) for r in R if r.get("aa_sequence_md5")]
    C={x["id"]:x["md5"] for x in gz(f"{O}/data/calls/{g}.json.gz")["genes"]}; CG=gz(f"{O}/data/calls/{g}.json.gz"); E=gz(f"{O}/out/fastE2E/{g}.json.gz"); ef={C[f["id"]]:f.get("function") for f in E["features"]}
    bj=route("B1",g); B=b1(g); bf={f["protein_md5"]:f.get("function") for f in B}; an={f["id"]:f.get("function") for f in route("A3n",g)["features"]}
    r=dict(genome=g,name=NM[g]["genome_name"],bv_noseq=sum(not x.get("aa_sequence_md5") for x in R),bv_noseq_named=sum(not x.get("aa_sequence_md5") and not hyp(x.get("product")) for x in R),bv_genes=len(R),e2e_genes=len(ef),b1_genes=len(B),e2e_match_bv=sum(m in ef for m in bv),bv_distinct=len(bv),b1_match_bv=sum(m in bf for m in bv),e2e_match_b1=sum(m in bf for m in ef),
        bv_named=sum(not hyp(x.get("product")) for x in R),bv_named_nomatch_e2e=sum(not hyp(x.get("product")) and x.get("aa_sequence_md5") not in ef for x in R),bv_named_nomatch_b1=sum(not hyp(x.get("product")) and x.get("aa_sequence_md5") not in bf for x in R),
        e2e_named=sum(not hyp(v) for v in ef.values()),b1_named=sum(not hyp(f.get("function")) for f in B),t_pyrodigal=CG["seconds"],t_server=E["seconds"],t_b1=bj["seconds"],t_a3n=route("A3n",g)["seconds"],db="|".join(E["similarity_dbs"]))
    for k,p in (("E2E_vs_BV",[(x["product"],ef[m]) for m,v in bv.items() for x in v if m in ef and not hyp(x.get("product"))]),("B1_vs_BV",[(x["product"],bf[m]) for m,v in bv.items() for x in v if m in bf and not hyp(x.get("product"))]),
        ("E2E_vs_B1",[(bf[m] or "",ef[m]) for m in ef if m in bf and not hyp(bf[m])]),("A3n_vs_BV",[(x["product"],an.get(x["patric_id"])) for v in bv.values() for x in v if not hyp(x.get("product"))]),
        ("A3n_vs_B1",[(bf[m],an.get(v[0]["patric_id"])) for m,v in bv.items() if m in bf and not hyp(bf[m])])):
        c=ladder(p); pool[k]+=c; r[k+"_exact"]=rate(c)["exact"]
    for k,a,b in (("E2E",[x.get("product") for x in R],list(ef.values())),("B1",[x.get("product") for x in R],[f.get("function") for f in B]),("A3n",[x.get("product") for x in R],list(an.values())),
                  ("A3",[x.get("product") for x in R],[f.get("function") for f in route("A3",g)["features"]]),("E2Evs1",[f.get("function") for f in B],list(ef.values()))):
        for q,v in cmp_sets(a,b).items(): r[f"set_{k}_{q}"]=v
    # all shared proteins, including hypotheticals on either side: is the annotator the same?
    sh=[m for m in ef if m in bf]; r["shared_e2e_b1"]=len(sh); r["shared_same"]=sum((ef[m] or "").strip()==(bf[m] or "").strip() for m in sh); rows.append(r)
w=csv.DictWriter(open(O+"/out/e2e_per_genome.tsv","w"),rows[0].keys(),delimiter="\t"); w.writeheader(); w.writerows(rows)
S={k:rate(c) for k,c in pool.items()}; tot=lambda k: sum(r[k] for r in rows); med=lambda k: st.median(r[k] for r in rows)
S["pooled"]={k:tot(k) for k in ("bv_noseq","bv_noseq_named","bv_genes","bv_distinct","e2e_genes","b1_genes","e2e_match_bv","b1_match_bv","e2e_match_b1","bv_named","bv_named_nomatch_e2e","bv_named_nomatch_b1","e2e_named","b1_named","shared_e2e_b1","shared_same")}
S["match_share_median"]={"e2e":st.median(r["e2e_match_bv"]/r["bv_distinct"] for r in rows),"e2e_min":min(r["e2e_match_bv"]/r["bv_distinct"] for r in rows),"b1":st.median(r["b1_match_bv"]/r["bv_distinct"] for r in rows),"b1_min":min(r["b1_match_bv"]/r["bv_distinct"] for r in rows)}
S["time"]={k:dict(median=med(k),mean=round(st.mean(r[k] for r in rows),1),max=max(r[k] for r in rows),total=round(tot(k))) for k in ("t_pyrodigal","t_server","t_b1","t_a3n")}
S["sets_median"]={a:{q:med(f"set_{a}_{q}") for q in ("n_ref","n_oth","lost","gained","str_jac","rxn_ref","rxn_lost","rxn_gained","rxn_jac")} for a in ("E2E","B1","A3n","A3","E2Evs1")}
S["sets_total"]={a:{q:tot(f"set_{a}_{q}") for q in ("n_ref","lost","gained","rxn_ref","rxn_lost","rxn_gained")} for a in ("E2E","B1","A3n","A3","E2Evs1")}
S["genomes_same_rxns"]={a:sum(r[f"set_{a}_rxn_lost"]+r[f"set_{a}_rxn_gained"]==0 for r in rows) for a in ("E2E","B1","A3n","A3","E2Evs1")}
json.dump(S,open(O+"/out/e2e_summary.json","w"),indent=1); print(json.dumps(S,indent=1))
