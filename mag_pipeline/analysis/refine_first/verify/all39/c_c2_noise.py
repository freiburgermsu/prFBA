"""Run-to-run noise from raw files: every version (MAG x iteration) whose contig set is the same in production's run and in the self check of the 29 samples.
Production: own DIAMOND, block size 2.0, GUNC 2.0. Self check: hit cache (CheckM2 2.0, GUNC 0.5). Also: which MAGs differ in final contigs or keep decision, and why."""
import glob, os, json, numpy as np, pandas as pd
H=os.path.expanduser('~'); O=f'{H}/magp_refine_first/all39/out'; PR=f'{H}/Documents/prFBA/mag_pipeline/runs/salterns_all'
rd=lambda p:pd.read_csv(p,sep='\t',low_memory=False); fid=lambda p:frozenset(l[1:].split()[0].split('|')[-1] for l in open(p) if l[0]=='>')
S=sorted(os.path.basename(os.path.dirname(os.path.dirname(p))) for p in glob.glob(f'{O}/*/eval/summary.json')); assert len(S)==29
rows=[]; fin=[]
for s in S:
    P,Q=f'{PR}/{s}.combined_031',f'{O}/{s}/run/self'
    ra,rb=[rd(f'{x}/final/removed_contigs.tsv') for x in (P,Q)]; ta,tb=[json.load(open(f'{x}/refine_state.json'))['accepted'] for x in (P,Q)]
    rem=lambda r:{k:set(zip(g.contig.str.split('|').str[-1],g.iteration)) for k,g in r.groupby('mag')}; ra,rb=rem(ra),rem(rb)
    qa,qb=[{int(f.split('/iter')[1].split('/')[0]):rd(f).set_index('mag') for f in glob.glob(f'{x}/iter*/qc/qc.tsv')} for x in (P,Q)]
    for k in sorted(set(qa)&set(qb)):
        for m in qa[k].index.intersection(qb[k].index):
            a,b=qa[k].loc[m],qb[k].loc[m]; cut=lambda r:{c for c,i in r.get(m,()) if i<k}
            if k<=min(ta[m],tb[m]) or True:
                same=a.n_contigs==b.n_contigs and a.bp==b.bp and a.n50==b.n50 and (cut(ra)==cut(rb) or k==0)
            if same: rows.append(dict(sample=s,mag=m,it=k,mod_a=a.checkm2_model,mod_b=b.checkm2_model,ca=a.checkm2_completeness,cb=b.checkm2_completeness,xa=a.checkm2_contamination,xb=b.checkm2_contamination,ga=a.gunc_css,gb=b.gunc_css,pa=a.gunc_pass,pb=b.gunc_pass,bp=a.bp))
    for m in ta:
        ka,kb=ta[m],tb[m]; a,b=qa[ka].loc[m],qb[kb].loc[m]; fa,fb=fid(f'{P}/final/bins/{m}.fa'),fid(f'{Q}/final/bins/{m}.fa')
        kp=lambda q:q.checkm2_completeness>=50 and q.checkm2_contamination<10 and int(q.gunc_pass)==1
        fin.append(dict(sample=s,mag=m,equal=fa==fb,only_prod=len(fa-fb),only_here=len(fb-fa),ka=ka,kb=kb,keep_a=kp(a),keep_b=kp(b),ca=a.checkm2_completeness,cb=b.checkm2_completeness,xa=a.checkm2_contamination,xb=b.checkm2_contamination,ga=a.gunc_css,gb=b.gunc_css,g0a=qa[0].loc[m].gunc_css,g0b=qb[0].loc[m].gunc_css,p0a=qa[0].loc[m].gunc_pass,p0b=qb[0].loc[m].gunc_pass))
R=pd.DataFrame(rows); F=pd.DataFrame(fin); R.to_csv('noise_pairs.tsv',sep='\t',index=False); F.to_csv('selfcheck.tsv',sep='\t',index=False)
print('MAGs',len(F),'contigs equal',F.equal.sum(),'keep equal',(F.keep_a==F.keep_b).sum()); pd.set_option('display.width',250,'display.max_columns',40)
print(F[~F.equal|(F.keep_a!=F.keep_b)].drop(columns='sample').to_string(index=False))
R['dc'],R['dx'],R['dg']=R.cb-R.ca,R.xb-R.xa,R.gb-R.ga
for lab,t in (('iteration 0',R[R.it==0]),('later',R[R.it>0]),('all',R)):
    print(lab,len(t),'comp differs',(t.dc!=0).sum(),'>0.5',(t.dc.abs()>.5).sum(),'>1',(t.dc.abs()>1).sum(),'>2',(t.dc.abs()>2).sum(),'max',t.dc.abs().max(),'| cont differs',(t.dx!=0).sum(),'max',t.dx.abs().max(),'>0.5',(t.dx.abs()>.5).sum(),'| CSS differs',(t.dg!=0).sum(),'>0.015',(t.dg.abs()>.015).sum(),'max',round(t.dg.abs().max(),2),'| GUNC verdict differs',(t.pa!=t.pb).sum(),'| model differs',(t.mod_a!=t.mod_b).sum())
print(R[R.pa!=R.pb][['mag','it','ga','gb','pa','pb']].to_string()); print(R[R.mod_a!=R.mod_b][['mag','it','mod_a','mod_b','ca','cb']].to_string())
n=R[(R.ga.between(.40,.50))|(R.gb.between(.40,.50))]; print('versions with CSS 0.40-0.50',len(n),'verdict differs',(n.pa!=n.pb).sum()); 
print('versions with CSS 0.40-0.45 here (pass):',len(R[R.gb.between(.40,.45)]),'fail in production',((R.gb.between(.40,.45))&(R.pa==0)).sum(),'; 0.44-0.45',R.gb.between(.44,.45).sum(),((R.gb.between(.44,.45))&(R.pa==0)).sum())
c=R[R.cb.between(50,53)]; print('versions with completeness 50-53 here',len(c),'below 50 in production',(c.ca<50).sum()); c=R[R.xb.between(9,9.999)]; print('contamination 9-10 here',len(c),'>=10 in production',(c.xa>=10).sum())
