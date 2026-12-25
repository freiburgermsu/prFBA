import os,json,glob,numpy as np,pandas as pd
from collections import defaultdict
H=os.path.expanduser('~'); B=f'{H}/magp_refine_first'; O=f'{B}/all39/out'; fid=lambda p:{l[1:].split()[0].split('|')[-1] for l in open(p) if l[0]=='>'}
def scg(s):
    o={}
    for z in ('bacteria','archaea'):
        d=defaultdict(list)
        for l in open(f'{B}/multi/{s}/das/prot.faa.{z}.scg'): a,b=l.rstrip('\n').split('\t')[:2]; d[a.rsplit('_',1)[0]].append(b)
        o[z]=d
    return o
for s,z,b in (('R2A_A_D1','mx1000_prod','maxbin2.Bin.024'),('R2_A_D1','cc1000_Q','cc1000_Q.cc.123'),('R2_C_D1','cc1000_Q','cc1000_Q.cc.71'),('R2_restored_D_shore','mb2500_prod','metabat2.bin.023'),('SF2_B_H2O','cc2500_prod','concoct.bin.121')):
    c=fid(f'{O}/{s}/run/F1.{z}/final/bins/{s}__{b}.fa'); g=scg(s); print(s,b,'contigs',len(c),{k:(len({x for y in c for x in v.get(y,())}),sum(len(v.get(y,())) for y in c)) for k,v in g.items()},'(distinct markers, all) of 51/38')
s='R2_restored_D_shore'; k=json.load(open(f'{O}/{s}/arm/F1_das/kept.json'))['mb1500_Q.bin.11_sub']['contigs']; f=sorted(glob.glob(f'{O}/{s}/run/F1.mb1500_Q/iter*/audit/contig_evidence.tsv'))[-1]; e=pd.read_csv(f,sep='\t',low_memory=False); e=e[e.mag==f'{s}__mb1500_Q.bin.11']; e['c']=e.contig.str.split('|').str[-1]; e=e[e.c.isin(k)]; g=scg(s)['bacteria']; core=e[(e.cov_own>=8)&e.gc.between(.60,.73)]; rest=e[~e.c.isin(core.c)]
for n,t in (('core (coverage >= 8, GC 0.60-0.73)',core),('rest',rest)): print(n,len(t),'contigs',int(t.length.sum()),'bp, markers',len({x for y in t.c for x in g.get(y,())}),'median coverage by bp',round(np.average(t.cov_own,weights=t.length),1),'share Gammaproteobacteria',round(t.length[t.gunc_contig_clade.astype(str).str.contains('1236 ')].sum()/t.length.sum(),2))
j=json.load(open(f'{B}/all39/check/R2_restored_H2O.json')); print({k:v for k,v in j['candidates'].items()},j['picks'],j['F1_das'])
A=pd.read_csv('added_gunc20.tsv',sep='\t'); G=pd.concat([pd.read_csv(f,sep='\t') for f in glob.glob(f'{O}/*/eval/genomes.tsv')]); G=G[(G.arm=='F1_das')&(G.source!='production')]; A=A.merge(G[['sample','bin','cls']],on=['sample','bin'],validate='1:1'); Z=A[A.pass20.astype(bool)]
for n,t in (('as run',A),('GUNC 2.0',Z)): print(n,len(t),'kept',795+len(t),t.cls.value_counts().to_dict(),'bp',t.bp.sum(),'F1 bp',2266896172+t.bp.sum(),'HQ',((t.comp>=90)&(t.cont<5)).sum(),'median',t.comp.median(),t.cont.median(),'per sample',round(len(t)/29,2))
r=pd.read_csv('r0.tsv',sep='\t'); x=r[r.c1_it0<30]; print('below the CheckM1 floor',x[['sample','bin','bp','comp','cont']].values.tolist())
print('markers outside the core:'); m=rest[[bool(g.get(y)) for y in rest.c]]; print(m.assign(markers=[';'.join(g[y]) for y in m.c])[['c','length','gc','cov_own','gunc_contig_clade','gunc_frac_mag_clade','gunc_n_genes','markers']].to_string())
