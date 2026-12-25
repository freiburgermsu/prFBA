"""Third, short rebuild of R0 and F1_das for the 29 samples from DAS Tool's contig2bin, the runs' final bins and qc tables; the six rounding differences with exact fractions; keep decisions under other scores."""
import glob, os, json, hashlib, statistics as st, numpy as np, pandas as pd
from fractions import Fraction as Fr
H=os.path.expanduser('~'); O=f'{H}/magp_refine_first/all39/out'; PR=f'{H}/Documents/prFBA/mag_pipeline/runs/salterns_all'
T=lambda p:pd.read_csv(p,sep='\t',dtype=str,keep_default_na=False); fid=lambda p:frozenset(l[1:].split()[0].split('|')[-1] for l in open(p) if l[0]=='>')
h=lambda c:hashlib.sha1('\n'.join(sorted(c)).encode()).hexdigest()[:16]; ln=lambda c:sum(int(x.split('_length_')[1].split('_')[0]) for x in c)
keep=lambda c,x,g:float(c)>=50 and float(x)<10 and g in('1','True','1.0')
S=sorted(os.path.basename(os.path.dirname(os.path.dirname(p))) for p in glob.glob(f'{O}/*/eval/summary.json'))
R0,AD,CA=[],[],[]
for s in S:
    P=f'{PR}/{s}.combined_031'; acc=json.load(open(f'{P}/refine_state.json'))['accepted']; q={}; used=set()
    for m,k in acc.items():
        if k not in q: q[k]=T(f'{P}/iter{k}/qc/qc.tsv').set_index('mag')
        r=q[k].loc[m]; kp=keep(r.checkm2_completeness,r.checkm2_contamination,r.gunc_pass); q0=q.setdefault(0,T(f'{P}/iter0/qc/qc.tsv').set_index('mag')).loc[m]
        if kp:
            c=fid(f'{P}/final/bins/{m}.fa'); used|=c; R0.append(dict(sample=s,bin=m,comp=r.checkm2_completeness,cont=r.checkm2_contamination,css=r.gunc_css,bp=ln(c),n=len(c),c1_it0=q0.checkm1_completeness,c1x_it0=q0.checkm1_contamination,c1=r.checkm1_completeness,c1x=r.checkm1_contamination))
    by={}
    for d in glob.glob(f'{O}/{s}/run/F1.*'):
        a=json.load(open(f'{d}/refine_state.json'))['accepted']; qq={int(f.split('/iter')[1].split('/')[0]):T(f).set_index('mag') for f in glob.glob(f'{d}/iter*/qc/qc.tsv')}; hr=T(f'{d}/final/refine_summary.tsv').set_index('mag')
        for m,k in a.items():
            if '__ctx.' in m: continue
            b=m.split('__',1)[1]; r,r0=qq[k].loc[m],qq[0].loc[m]; c=fid(f'{d}/final/bins/{m}.fa'); z=dict(sample=s,set=os.path.basename(d)[3:],bin=b,k=k,status=hr.loc[m].status,ref=hr.loc[m].ref_0,**{f'{x}{t}':v[y] for t,v in (('0',r0),('',r)) for x,y in dict(comp='checkm2_completeness',cont='checkm2_contamination',gen='checkm2_general_completeness',spe='checkm2_specific_completeness',mod='checkm2_model',css='gunc_css',g='gunc_pass',rrs='gunc_rrs',n='n_contigs',bp='bp').items()})
            z['keep0'],z['keep']=keep(r0.checkm2_completeness,r0.checkm2_contamination,r0.gunc_pass),keep(r.checkm2_completeness,r.checkm2_contamination,r.gunc_pass); CA.append(z)
            if z['keep']: assert c not in by or True; by[(b)]=(c,z)
    f=f'{O}/{s}/arm/F1_das/{s}_DASTool_contig2bin.tsv'
    if not os.path.exists(f): print(s,'no DAS Tool table; passing candidates',len(by)); continue
    g={}; [g.setdefault(l.rstrip('\n').split('\t')[1],set()).add(l.split('\t')[0]) for l in open(f)]
    sc={r.Name:r for r in T(f'{O}/{s}/score/checkm2/all.tsv').itertuples()}; sg={r['genome']:r for r in T(f'{O}/{s}/score/gunc/all.tsv').to_dict('records')}; seen=set()
    for b,c in g.items():
        c=frozenset(c); base=b[:-4] if b.endswith('_sub') and b not in by else b; b0,z=by[base]; tr=c!=b0; assert c<=b0
        if tr: x,y=sc[h(c)],sg[h(c)]; v=(x.Completeness,x.Contamination,y['pass.GUNC'],y['clade_separation_score'],x.Completeness_Model_Used)
        else: v=(z['comp'],z['cont'],z['g'],z['css'],z['mod'])
        ok=keep(*v[:3]); assert not (c&used),(s,b); assert not (c&seen); seen|=c
        AD.append(dict(sample=s,bin=b,hash=h(c),keep=ok,trimmed=tr,comp=v[0],cont=v[1],css=v[3],model=v[4],bp=ln(c),n=len(c),k=z['k'],keep0=z['keep0'],status=z['status'],set=z['set'],ref=z['ref'],gen=z['gen'],spe=z['spe'],rrs=z['rrs'],css_untrimmed=z['css'],comp_untrimmed=z['comp']))
R0,AD,CA=map(pd.DataFrame,(R0,AD,CA)); A=AD[AD.keep]; f=lambda d,c:d[c].astype(float)
for n,d in (('r0',R0),('picks',AD),('cands',CA)): d.to_csv(f'{n}.tsv',sep='\t',index=False)
print('R0',len(R0),'picks',len(AD),'added',len(A),'F1_das',len(R0)+len(A)); print('hq',int(((f(R0,'comp')>=90)&(f(R0,'cont')<5)).sum()),int(((f(A,'comp')>=90)&(f(A,'cont')<5)).sum())); print('bp',R0.bp.sum(),A.bp.sum()); print('median',f(A,'comp').median(),f(A,'cont').median())
print('failed picks',AD[~AD.keep].to_dict('records')); print('candidates',len(CA),'before',CA.keep0.sum(),'after',CA.keep.sum(),'f2p',(CA.keep&~CA.keep0).sum(),'p2f',(CA.keep0&~CA.keep).sum(),'noref',(CA.ref=='').sum()); print('added per sample',A.groupby('sample').size().reindex(S,fill_value=0).to_dict())
ex=lambda v:sum(Fr(x) for x in v)/len(v)
def med(v): v=sorted(v); n=len(v); return v[n//2] if n%2 else (v[n//2-1]+v[n//2])/2
for s,arm,col in (('SF2_A_D1','F1_das','cont'),('SF2_B_D1','R0','cont'),('SF2_B_D2','R0','comp'),('SF2_B_H2O','R0','comp')):
    v=list(R0[R0['sample']==s][col])+(list(A[A['sample']==s][col]) if arm=='F1_das' else []); e=ex(v); print(s,arm,col,'mean of',len(v),'exact',e,float(e))
for s,z in (('R1_B_H2O','mx1000_prod'),('R2A_C_D1','mb2500_prod')):
    t=CA[(CA['sample']==s)&(CA.set==z)]; e=med([Fr(a)-Fr(b) for a,b in zip(t.cont,t.cont0)]); print(s,z,'median contamination change of',len(t),'exact',e,float(e))
