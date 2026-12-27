"""quality.py RUN: named / hypothetical / blank by source and per genome."""
import sys,json,glob,numpy as np,pandas as pd,pyarrow.parquet as pq
RUN=sys.argv[1]; HYP={"hypothetical protein","hypothetical","uncharacterized protein"}; J=pd.read_parquet(RUN+"/jobs.parquet"); G=pd.read_parquet(RUN+"/out/genomes.parquet").merge(J[["genome_id","pick","expect_bp"]],on="genome_id"); out={}
K=["named","hypothetical","blank","by_kmer_v1"]
def row(g): s=g[K].div(g.n_rows,axis=0); return dict(genomes=len(g),cds=int(g.n_rows.sum()),aa=int(g.aa.sum()),**{k:round(g[k].sum()/g.n_rows.sum(),4) for k in K},**{f"per_genome_{k}":dict(zip(("min","p10","median","p90","max"),np.round(np.percentile(s[k],[0,10,50,90,100]),3).tolist())) for k in ("named","hypothetical","blank")})
G["code_group"]=np.where(G.code==11,"code 11","code "+G.code.astype(str)); out["by_source"]={s:row(g) for s,g in G.groupby("source")}; out["all"]=row(G); out["random_archives_only"]={s:row(g) for s,g in G[G.pick=="random"].groupby("source")}; out["by_code"]={s:row(g) for s,g in G.groupby("code_group")}
for s,r in list(out["by_source"].items())+[("all",out["all"])]+list(out["by_code"].items()): print(f"{s:10} genomes {r['genomes']:5} CDS {r['cds']:8} named {r['named']:.3f} hypothetical {r['hypothetical']:.3f} blank {r['blank']:.3f} (named or hypothetical by kmer_v1 {r['by_kmer_v1']:.3f}) | named per genome {r['per_genome_named']}")
F=pq.read_table(RUN+"/out/functions.parquet").to_pandas(); F["function"]=F.function.astype(object).fillna(""); F["stage"]=F.stage.astype(object).fillna("blank"); print("distinct proteins",len(F),"strings",F.function.nunique()); kind=lambda s:pd.Series(np.where(s=="","blank",np.where(s.str.strip().str.lower().isin(HYP),"hypothetical","named")),index=s.index)
print("stage x kind, distinct proteins\n",pd.crosstab(F.stage,kind(F.function)).to_string())
json.dump(out,open(RUN+"/out/quality.json","w"),indent=1)
