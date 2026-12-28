import pyarrow.parquet as pq, csv, glob, os
R='/home/freiburger/Documents/prFBA/mag_pipeline/runs/'
A=R+'salterns_all/R2_restored_D_shore.combined_031'; B=R+'salterns_rf/R2_restored_D_shore.rf_control'
def one(d,n):
    c=[p for p in (d+'/greedy/'+n,) if os.path.exists(p)] or glob.glob(d+'/**/greedy/'+n,recursive=True); return c[0]
fa,fb=one(A,'fragment_clusters.parquet'),one(B,'fragment_clusters.parquet')
print(pq.read_schema(fa).names)
def refs(d):
    rows=list(csv.DictReader(open(one(d,'clusters.tsv')),delimiter='\t')); print(len(rows),list(rows[0])[:14]); return rows
ra,rb=refs(A),refs(B)
import pandas as pd
idc=[c for c in ra[0] if 'cluster' in c.lower()][0]; rc=[c for c in ra[0] if 'ref' in c.lower() or 'genomes' in c.lower() or 'gids' in c.lower()]; print(idc,rc)
key=[c for c in rc if ra[0][c]][0]; print('key',key,ra[0][key][:80])
ma={r[idc]:r[key] for r in ra}; mb={r[idc]:r[key] for r in rb}
sch=pq.read_schema(fa).names; fid=[c for c in sch if 'frag' in c.lower() or c in('name','id')][0]; cl=[c for c in sch if 'cluster' in c.lower()][0]; print(fid,cl)
a=pq.read_table(fa,columns=[fid,cl]).to_pandas(); b=pq.read_table(fb,columns=[fid,cl]).to_pandas()
print(len(a),len(b),'same order',a[fid].equals(b[fid]))
x=a[cl].astype(str).map(ma).fillna('-'); 
if a[fid].equals(b[fid]): y=b[cl].astype(str).map(mb).fillna('-')
else: y=a[[fid]].merge(b,on=fid,how='left')[cl].astype(str).map(mb).fillna('-')
d=x.values!=y.values; print('changed',int(d.sum()),'into 1914406.3:',int(pd.Series(y.values[d]).str.contains('1914406.3').sum()),'assigned in production',int((x!='-').sum()))
print(repr(ra[0][idc]),ra[0]['genome_key'][:80],'|',a[cl].dropna().head(3).tolist(),a[cl].dtype)
def lab(m,s): return s.map(lambda v:None if pd.isna(v) else v)
import re
def num(v):
    g=re.findall(r'(\d+)$',str(v).replace('.0','') if isinstance(v,float) else str(v)); return int(g[0]) if g else None
ka={num(r[idc]):';'.join(sorted(r['top_gids'].replace(',',';').split(';'))) for r in ra}; kb={num(r[idc]):';'.join(sorted(r['top_gids'].replace(',',';').split(';'))) for r in rb}
def conv(s,k):
    u={v:(k.get(num(v)) if pd.notna(v) else None) for v in s.dropna().unique()}; return s.map(u).fillna('-')
a['g']=conv(a[cl],ka); b['g']=conv(b[cl],kb)
m=a[[fid,'g']].merge(b[[fid,'g']],on=fid,how='outer',suffixes=('_p','_c')); print('rows',len(m),'only prod',int(m.g_c.isna().sum()),'only control',int(m.g_p.isna().sum()))
n=m.dropna(); d=n.g_p!=n.g_c
print('assigned in production',int((a.g!='-').sum()),'changed',int(d.sum()),'into 1914406.3',int(n.g_c[d].str.contains('1914406.3',regex=False).sum()))
