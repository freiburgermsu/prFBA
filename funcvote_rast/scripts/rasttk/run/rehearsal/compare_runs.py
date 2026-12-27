"""compare_runs.py A B: same proteins, each once, and how many names differ."""
import sys,pyarrow.parquet as pq,pandas as pd
a,b=(pq.read_table(r+"/out/functions.parquet").to_pandas() for r in sys.argv[1:3]); print("rows",len(a),len(b),"distinct",a.sha256.nunique(),b.sha256.nunique(),"same set and order",a.sha256.equals(b.sha256))
m=a.merge(b,on="sha256",how="outer",suffixes=("_a","_b"),indicator=True); print("in one run only",int((m._merge!="both").sum())); x=m.function_a.astype(object).fillna(""); y=m.function_b.astype(object).fillna(""); d=x!=y
print("names differ",int(d.sum()),"of",len(m),f"= {100*d.mean():.4f}%","| named/blank",int((d&((x=="")|(y==""))).sum()),"| two different names",int((d&(x!="")&(y!="")).sum())); z=m[d]; print("stages",pd.crosstab(z.stage_a.astype(object).fillna("blank"),z.stage_b.astype(object).fillna("blank")).to_string()); print(z[["function_a","hits_a","function_b","hits_b"]].head(12).to_string())
g,h=(pd.read_parquet(r+"/out/genomes.parquet").set_index("genome_id") for r in sys.argv[1:3]); print("genomes complete",int(g.complete.sum()),int(h.complete.sum()),"| CDS",int(g.n_rows.sum()),int(h.n_rows.sum()))
