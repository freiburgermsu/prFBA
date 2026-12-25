import json,os,numpy as np,pandas as pd,glob
pd.set_option('display.width',250)
B=os.path.expanduser('~/magp_refine_first'); PR=os.path.expanduser('~/Documents/prFBA/mag_pipeline/runs/salterns_all'); A=json.load(open('b1_added.json')); rows=[]
def fa(p):
    q={};n=None
    for l in open(p):
        if l[0]=='>': n=l[1:].split()[0].split('|')[-1]; q[n]=[]
        else: q[n].append(l.strip().upper())
    return {a:''.join(b) for a,b in q.items()}
for x in A:
    q=fa(f"{B}/{'all39/out' if x['new'] else 'pilot'}/{x['sample']}/eval/fa/{x['hash']}.fa"); L=np.array([len(v) for v in q.values()]); g=np.array([(v.count('G')+v.count('C'))/len(v) for v in q.values()]); o=np.argsort(g); med=g[o][np.searchsorted(np.cumsum(L[o]),L.sum()/2)]
    big=L>=2500; rows.append(dict(new=x['new'],sample=x['sample'],bin=x['bin'],bp=x['bp'],comp=x['comp'],cont=x['cont'],css=x['css'],med=round(med,3),off10=round(L[abs(g-med)>.10].sum()/L.sum(),3),off10_big_kb=int(L[(abs(g-med)>.10)&big].sum()/1000)))
R=pd.DataFrame(rows); print(R.groupby('new').off10.describe(percentiles=[.5,.9,.95]).round(3)); print(R[R.new].sort_values('off10').tail(8).to_string()); print(R[~R.new].sort_values('off10').tail(3).to_string())
# R2_A_D2: production's failed MAG against the added genome that holds most of it; R1_A_H2O likewise
for s,m,b in (('R2_A_D2','maxbin2.Bin.007_sub','mb1500_Q.bin.2'),('R1_A_H2O','maxbin2.Bin.024_sub','cc1000_Q.cc.136')):
    p=fa(f'{PR}/{s}.combined_031/final/bins/{s}__{m}.fa'); k=json.load(open(f'{B}/all39/out/{s}/arm/F1_das/kept.json'))
    for n,v in k.items():
        c=set(v['contigs'])&set(p)
        if c: t=sum(len(p[z]) for z in c); print(s,m,sum(map(len,p.values())),'->',n,v['source'],len(c),'contigs',t,'bp',round(t/sum(map(len,p.values())),3),'comp',v['comp'],v['cont'],v['css'])
# final contigs of the widest one: clade of the low-GC part
s='R2_restored_D_shore'; c=set(json.load(open(f'{B}/all39/out/{s}/arm/F1_das/kept.json'))['mb1500_Q.bin.11_sub']['contigs']); ev=pd.read_csv(f'{B}/all39/out/{s}/run/F1.mb1500_Q/iter0/audit/contig_evidence.tsv',sep='\t',low_memory=False); ev=ev[(ev.mag==f'{s}__mb1500_Q.bin.11')&ev.contig.str.split('|').str[1].isin(c)]; print(len(ev),len(c)); ev['low']=ev.gc<.58; print(ev.groupby('low').length.agg(['size','sum'])); print(ev.groupby(['low','gunc_contig_clade']).length.agg(['size','sum']).sort_values('sum',ascending=False).head(12))
# self-check noise
t=pd.concat([pd.read_csv(f,sep='\t') for f in glob.glob(f'{B}/all39/out/*/eval/self_check.tsv')]); d=(t.comp_production-t.comp_here).abs(); print('self',len(t),'d_comp>0.5',(d>.5).sum(),'>1',(d>1).sum(),'>2',(d>2).sum(),'contigs equal',t.contigs_equal.sum(),'keep equal',(t.keep_production==t.keep_here).sum()); print(t[d>1][['sample','bin','comp_production','comp_here','cont_production','cont_here','keep_here']].to_string())
