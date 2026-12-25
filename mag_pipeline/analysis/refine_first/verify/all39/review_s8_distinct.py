import re
src=open('r6.py').read().split("# within-sample")[0]
exec(src)
S1={sp[g] for g in add};print('distinct species of the 265',len(S1),'new to the set',len(new),'already held',len(S1-new),'genomes in new',len(n),'in held',len(add)-len(n))
import collections
c=collections.Counter(sp[g] for g in add);print('species seen in >1 sample among the 265',sum(v>1 for v in c.values()),'genomes in them',sum(v for v in c.values() if v>1),'max',max(c.values()))
smp=dict(zip(D.name,D['sample']));print('any species twice in one sample',max(collections.Counter((sp[g],smp[g]) for g in list(add)+list(prod)).values()))
for af in (30,20):
    r=clus(prod,add,95,af);print(af,r[:3],'distinct among 265',len({r[3][g] for g in add}))
Kk=A[A.keep];nc=[g for g,cl in zip(Kk.id,Kk.cls) if cl=='new'];print("'new' class",len(nc),'in species held from another sample',sum(sp[g] not in new for g in nc))
