import os,json,glob,numpy as np,pandas as pd
pd.set_option('display.width',260,'display.max_columns',60,'display.max_rows',200)
H=os.path.expanduser('~'); B=f'{H}/magp_refine_first'; O=f'{B}/all39/out'; R0,AD,CA=[pd.read_csv(f'{n}.tsv',sep='\t') for n in ('r0','picks','cands')]; A=AD[AD.keep].copy(); N=pd.read_csv('noise_pairs.tsv',sep='\t')
# pilot: the 87 of F1_das at GUNC block size 2.0
g=pd.concat([pd.read_csv(f,sep='\t') for f in glob.glob(f'{B}/pilot/*/eval/genomes.tsv')]); g=g[(g.arm=='F1_das')&(g.source!='production')]; u=pd.read_csv(f'{B}/gunc_check/all.tsv',sep='\t').drop_duplicates('genome').set_index('genome'); g['g2']=(g['sample']+'__'+g.hash).map(u['pass.GUNC'].astype(str)); g['c2']=(g['sample']+'__'+g.hash).map(u.clade_separation_score)
print('pilot F1_das added',len(g),'checked at 2.0',g.g2.notna().sum(),'fail',(g.g2=='False').sum(),'CSS>=0.40',(g.css>=.4).sum(),'max CSS change',(g.css-g.c2).abs().max()); print(g[g.g2=='False'][['sample','bin','bp','comp','cont','css','c2']].to_string())
al=u.copy(); al['key']=al.index
c=pd.concat([pd.read_csv(f,sep='\t') for f in glob.glob(f'{B}/pilot/*/eval/genomes.tsv')]); c=c[c.source!='production'].drop_duplicates(['sample','hash']); c['g2']=(c['sample']+'__'+c.hash).map(u['pass.GUNC'].astype(str)); print('all distinct pilot genomes',len(c),'fail at 2.0',(c.g2=='False').sum(),'of those with CSS>=0.40',(c[c.css>=.4].g2=='False').sum(),'/',(c.css>=.4).sum(),'; >=0.44',(c[c.css>=.44].g2=='False').sum(),'/',(c.css>=.44).sum())
# noise -> probability that a genome that passes here fails when production's way of scoring is applied once
N['dc'],N['dx'],N['dg']=N.ca-N.cb,N.xa-N.xb,N.ga-N.gb
def p(col,val,d,bad,k=300):
    i=(N[col]-val).abs().argsort()[:k]; return np.mean(bad(val+N[d].values[i]))
A['p_comp']=[p('cb',v,'dc',lambda x:x<50) for v in A.comp]; A['p_cont']=[p('xb',v,'dx',lambda x:x>=10) for v in A.cont]
print('expected losses among the 180 by CheckM2 noise: completeness',round(A.p_comp.sum(),2),'contamination',round(A.p_cont.sum(),2)); print(A[(A.p_comp>0)|(A.p_cont>0)][['sample','bin','comp','cont','css','p_comp','p_cont']].to_string())
F=CA[~CA.keep&(CA.g.astype(int)==1)&(CA.cont<10)].copy(); F['p']=[p('cb',v,'dc',lambda x:x>=50) for v in F.comp]; print('candidates that fail on completeness alone',len(F),'expected to come in by noise',round(F.p.sum(),2)); print('near the limits: comp<52',(A.comp<52).sum(),'cont>9',(A.cont>9).sum(),'CSS>=0.44',(A.css>=.44).sum(),'any',((A.comp<52)|(A.cont>9)|(A.css>=.44)).sum(),'comp<53',(A.comp<53).sum(),'CSS>=.40',(A.css>=.4).sum(),'=0.45',(A.css==.45).sum())
print('score source: round 0',((A.k==0)&~A.trimmed).sum(),'later',((A.k>0)&~A.trimmed).sum(),'trimmed',A.trimmed.sum(),'| passed before refinement',A.keep0.sum(),'not',(~A.keep0).sum())
# model-switch cases: is their DNA already in the added or kept genomes?
fid=lambda p:{l[1:].split()[0].split('|')[-1] for l in open(p) if l[0]=='>'}; ln=lambda c:sum(int(x.split('_length_')[1].split('_')[0]) for x in c)
print('R1_B_D1 cc.74 added?',A[(A['sample']=='R1_B_D1')].bin.tolist())
for s,z,b in (('R2A_A_D1','mx1000_prod','maxbin2.Bin.024'),('R2_A_D1','cc1000_Q','cc1000_Q.cc.123'),('R2_C_D1','cc1000_Q','cc1000_Q.cc.71'),('R2_restored_D_shore','mb2500_prod','metabat2.bin.023'),('SF2_B_H2O','cc2500_prod','concoct.bin.121')):
    c=fid(f'{O}/{s}/run/F1.{z}/final/bins/{s}__{b}.fa'); k=json.load(open(f'{O}/{s}/arm/F1_das/kept.json')); o=sorted(((ln(c&set(v['contigs'])),n) for n,v in k.items() if c&set(v['contigs'])),reverse=True); print(s,b,ln(c),'bp;',sum(x for x,_ in o),'bp already in kept genomes:',o[:3])
A.to_csv('added_risk.tsv',sep='\t',index=False)
