import pandas as pd,networkx as nx,collections
D=pd.read_csv('sk.map.tsv',sep='\t');A=pd.read_csv('added2.tsv',sep='\t');P=pd.read_csv('prod.tsv',sep='\t');A['id']=A['sample']+'__'+A.bin+'#'+A.hash
nm=dict(zip(D.path,D.name));k=pd.read_csv('sk.tsv',sep='\t');k['q'],k['r']=k.Query_file.map(nm),k.Ref_file.map(nm);k=k[k.q!=k.r];k['af']=k[['Align_fraction_ref','Align_fraction_query']].max(axis=1)
def clus(prod,add,ani=95,af=50,mode='greedy'):
    e=k[(k.ANI>=ani)&(k.af>=af)];S=collections.defaultdict(set)
    for u,v in zip(e.q,e.r): S[u].add(v);S[v].add(u)
    U=set(prod)|set(add)
    if mode=='cc':
        G=nx.Graph();G.add_nodes_from(U);G.add_edges_from((u,v) for u in U for v in S[u]&U);c=[set(x) for x in nx.connected_components(G)];GP=nx.Graph();GP.add_nodes_from(prod);GP.add_edges_from((u,v) for u in prod for v in S[u]&set(prod));return nx.number_connected_components(GP),len(c),sum(not(x&set(prod)) for x in c)
    sc={**prod,**add};rep=[];sp={}
    for g in sorted(U,key=lambda g:(g not in prod,-sc[g],g)):
        m=[r for r in rep if r in S[g]]
        if m: sp[g]=sp[m[0]]
        elif g not in prod and S[g]&set(prod): sp[g]=sp[sorted(S[g]&set(prod))[0]]
        else: rep.append(g);sp[g]=len(rep)
    a={sp[g] for g in prod};t=set(sp.values());new=t-a;return len(a),len(t),len(new),sp
Q=P[(P.keep==1)];q=Q[Q.c1>=30];prod=dict(zip(q.mag,q.comp-5*q.cont));prodall=dict(zip(Q.mag,Q.comp-5*Q.cont));K=A[A.keep];add=dict(zip(K.id,K.comp-5*K.cont));addall=dict(zip(A.id,A.comp-5*A.cont))
a=clus(prod,add);print('1051+265',a[:3]);print('1054+267',clus(prodall,addall)[:3]);print('cc',clus(prod,add,mode='cc'))
for x,y in ((95,50),(95,30),(95,20),(96,50),(94,50)): print(x,y,clus(prod,add,x,y)[:3],clus(prod,add,x,y,'cc'))
sp=a[3];new=set(sp[g] for g in add)-set(sp[g] for g in prod);n=[g for g in add if sp[g] in new];print('added genomes in new species',len(n),'in species of production MAG in another sample',len(add)-len(n))
# within-sample
e=k[(k.ANI>=95)&(k.af>=50)];S=collections.defaultdict(set)
for u,v in zip(e.q,e.r): S[u].add(v);S[v].add(u)
smp=dict(zip(D.name,D['sample']));kd=dict(zip(D.name,D.kind))
ex=[g for g in addall if any(smp[x]==smp[g] and x in prodall for x in S[g])];print('added that match a kept MAG of the same sample',ex)
pp=[(g,x) for g in addall for x in S[g] if x in addall and smp[x]==smp[g]];print('added-added same sample same species',pp)
hf=dict(zip(A.id,A.holds_failed));r=collections.Counter();cl={}
for g in add:
    m=[x for x in S[g] if kd[x]=='F' and smp[x]==smp[g]];b=hf[g]>=.5;r[(bool(m),b)]+=1;cl[g]='rescued' if m or b else 'new'
print('(species match failed MAG, holds>=50% bp)',r,collections.Counter(cl.values()),'eq',all(cl[i]==c for i,c in zip(K.id,K.cls)))
# new class: share of failed MAG or of the genome lying in failed MAGs
N=K[K.cls=='new'];print('new: holds_failed quantiles',N.holds_failed.describe().round(3).to_dict(),(N.holds_failed>.2).sum(),(N.holds_failed>.1).sum())
print('new class matching failed MAG of another sample',sum(any(kd[x]=='F' for x in S[g]) for g in add if cl[g]=='new'),'kept MAG in another sample',sum(any(x in prod for x in S[g]) for g in add if cl[g]=='new'))
# species genome counts per new species
print('clean046 vs',[(x) for x in S['clean046']]);print(k[(k.q=='clean046')&k.r.str.contains('mb1500_Q.bin.11_sub')][['r','ANI','Align_fraction_ref','Align_fraction_query']])
print('=====');K=K.copy();K['newsp']=[sp[i] in new for i in K.id];print(pd.crosstab(K.cls,K.newsp))
import os,glob
def names(p): return {l[1:].split()[0].split('|')[-1] for l in open(p) if l[0]=='>'}
H=os.path.expanduser('~');mp=dict(zip(D.name,D.path));ln=lambda c:sum(int(x.split('_length_')[1].split('_')[0]) for x in c)
F={};[F.setdefault(r.sample,set()).update(names(mp[r.mag])) for r in P[P.keep!=1].itertuples()]
o=[];
for r in K.itertuples(): c=names(mp[r.id]);o.append(ln(c&F.get(r.sample,set()))/ln(c))
K['infailed']=o;print(K.groupby('cls').infailed.describe().round(3));N=K[K.cls=='new'];print('new with >=20% / >=50% of own DNA in failed production bins',(N.infailed>=.2).sum(),(N.infailed>=.5).sum(),'any',(N.infailed>0).sum());print('new, holds 20-50% of a failed bin',(N.holds_failed>=.2).sum())
z=e2=k[(k.ANI>=95)&(k.af<50)&(k.af>=15)];x=[g for g in K.id[K.newsp] if any((v in prod) for v in list(z.r[z.q==g])+list(z.q[z.r==g]))];print('new-species genomes with ANI>=95 to a kept MAG but AF<50',len(x))
A['raw']=A.raw_c2.notna();print(A.groupby('pilot').raw.sum())
