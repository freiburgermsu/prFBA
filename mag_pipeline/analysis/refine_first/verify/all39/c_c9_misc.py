"""Remaining points: R2_B_D2's assembly without a recorded checksum; qc.tsv against the tools' own tables (same parser) where these still exist; R2A_A_H2O Bin.033 and R1_A_H2O Bin.024_sub against the frozen set; pick failed after trimming; CheckM1 floor over all 39."""
import os,json,glob,hashlib,numpy as np,pandas as pd
H=os.path.expanduser('~'); B=f'{H}/magp_refine_first'; O=f'{B}/all39/out'; PR=f'{H}/Documents/prFBA/mag_pipeline/runs/salterns_all'; T=lambda p:pd.read_csv(p,sep='\t',dtype=str,keep_default_na=False)
def fa(p):
    q={};n=None
    for l in open(p):
        if l[0]=='>': n=l[1:].split()[0].split('|')[-1]; q[n]=[]
        else: q[n].append(l.strip().upper())
    return {a:''.join(b) for a,b in q.items()}
a=fa(f'{B}/multi/R2_B_D2/sets/A.fa'); n=ok=bp=0
for f in glob.glob(f'{PR}/R2_B_D2.combined_031/iter0/bins/*.fa'):
    for c,q in fa(f).items(): n+=1; ok+=a.get(c)==q; bp+=len(q)
print('R2_B_D2: contigs of production\'s 90 input MAGs equal to sets/A.fa',ok,'of',n,f'({bp/1e6:.0f} Mb); assembly',len(a),sum(map(len,a.values())))
# parser: qc.tsv = raw tool tables
n=bad=runs=0; w=[]
for lab,d in [('production',x) for x in glob.glob(f'{PR}/*.combined_031')]+[('pilot',x) for x in glob.glob(f'{B}/pilot/*/run/*')]:
    for f in glob.glob(f'{d}/iter*/qc/qc.tsv'):
        i=os.path.dirname(f); r=f'{i}/checkm2/out/quality_report.tsv'; g=glob.glob(f'{i}/gunc/GUNC*maxCSS_level.tsv')
        if not os.path.exists(r) or not g: continue
        q=T(f).set_index('mag'); r=T(r).set_index('Name'); g=T(g[0]).set_index('genome'); runs+=1
        for m,z in q.iterrows():
            y=r.loc[m]; sp='Specific' in y.Completeness_Model_Used; v=float(y.Completeness_Specific if sp else y.Completeness_General); t=(v==float(z.checkm2_completeness) and float(y.Contamination)==float(z.checkm2_contamination) and (m not in g.index or ((g.loc[m]['pass.GUNC']=='True')==(z.gunc_pass=='1') and float(g.loc[m].clade_separation_score)==float(z.gunc_css)))); n+=1; bad+=not t; w.append(lab)
            if not t and bad<5: print(lab,m,z.to_dict(),y.to_dict(),g.loc[m].to_dict() if m in g.index else None)
print('qc.tsv rows checked against raw CheckM2 and GUNC tables',n,pd.Series(w).value_counts().to_dict(),'QC rounds',runs,'different',bad)
code=[{k:v['sha256'] for k,v in json.load(open(f))['code']['files'].items()}['mag_pipeline/qc.py'] for f in glob.glob(f'{O}/*/run/*/refine_state.json')+glob.glob(f'{B}/pilot/*/run/*/refine_state.json')+glob.glob(f'{PR}/*.combined_031/refine_state.json')]; print('qc.py hashes over',len(code),'runs:',{c[:12]:code.count(c) for c in set(code)})
# frozen set of the two samples
for s,m in (('R2A_A_H2O','maxbin2.Bin.033'),('R1_A_H2O','maxbin2.Bin.024_sub'),('R2_A_D2','maxbin2.Bin.007_sub')):
    k={b:set(v['contigs']) for b,v in json.load(open(f'{O}/{s}/arm/F1_das/kept.json')).items()}; p,h=set(fa(f'{PR}/{s}.combined_031/final/bins/{s}__{m}.fa')),set(fa(f'{O}/{s}/run/self/final/bins/{s}__{m}.fa')); ln=lambda c:sum(int(x.split('_length_')[1].split('_')[0]) for x in c)
    print(s,m,'production',len(p),ln(p),'self',len(h),ln(h),'| in F1_das as',[(b,b in k and False or len(c&p),ln(c&p),len(c)) for b,c in k.items() if c&p],'| only production',len(p-h),ln(p-h),'where these are in F1_das',{b:len(c&(p-h)) for b,c in k.items() if c&(p-h)})
# CheckM1 floor over all 39: kept MAGs
r=[]
for d in glob.glob(f'{PR}/*.combined_031'):
    t=T(f'{d}/final/refine_summary.tsv'); q=T(f'{d}/iter0/qc/qc.tsv').set_index('mag'); 
    for z in t.itertuples():
        if z.keep_final in('1','True'): r.append((os.path.basename(d).split('.')[0],z.mag,q.loc[z.mag].checkm1_completeness,z.n_contigs_final))
r=pd.DataFrame(r,columns=['s','mag','c1','n']); r.c1=pd.to_numeric(r.c1); print('kept MAGs in',r.s.nunique(),'samples',len(r),'without CheckM1',r.c1.isna().sum(),'below 30:',r[r.c1<30].values.tolist(),'30-40:',r[r.c1.between(30,40)].values.tolist())
