"""Why the same 777 contigs of R2_A_D2 maxbin2.Bin.007_sub got 61.99 in production and 64.91 in the self check: production's proteins and DIAMOND hits of iterations 0 and 1
against the self check's hit cache (keyed by protein sequence). Read only."""
import hashlib, os
from collections import Counter
H=os.path.expanduser('~'); P=f'{H}/Documents/prFBA/mag_pipeline/runs/salterns_all/R2_A_D2.combined_031'; O=f'{H}/magp_refine_first/all39/out/R2_A_D2'; m='R2_A_D2__maxbin2.Bin.007_sub'
def faa(p):
    d,n={},None
    for l in open(p):
        if l[0]=='>': n=l[1:].split()[0]; d[n]=[]
        else: d[n].append(l.strip())
    return {k:''.join(v) for k,v in d.items()}
cache={}
for l in open(f'{O}/score/checkm2/dmnd_cache.tsv'):
    k,v=l.rstrip('\n').split('\t',1); cache.setdefault(k,[]).append(v)
hit={}; prot={}
for i in (0,1):
    prot[i]=faa(f'{P}/iter{i}/qc/checkm2/out/protein_files/{m}.faa'); h={}
    for l in open(f'{P}/iter{i}/qc/checkm2/out/diamond_output/DIAMOND_RESULTS.tsv'):
        a,b=l.rstrip('\n').split('\t',1); g,q=a.split('Ω')
        if g==m: h.setdefault(q,[]).append(b)
    hit[i]=h; print('production iteration',i,'proteins',len(prot[i]),'with a hit',len(h))
md=lambda s:hashlib.md5(s.encode()).hexdigest(); ko=lambda v:sorted({x.split('\t')[0].split('~')[1] for x in v}) if v and v!=['NOHIT'] else []
for i in (0,1):
    miss=0; dk=[]; same=0; 
    for q,s in prot[i].items():
        c=cache.get(md(s)); 
        if c is None: miss+=1; continue
        a,b=ko(hit[i].get(q,[])),ko(c)
        if a==b: same+=1
        else: dk.append((q,len(s),a,b,hit[i].get(q,[''])[0],c[0]))
    print(f'iteration {i}: proteins not in the cache {miss}, same KO {same}, other KO {len(dk)}'); [print('  ',x) for x in dk]
    A,B=Counter(k for q in prot[i] for k in ko(hit[i].get(q,[]))),Counter(k for q,s in prot[i].items() for k in ko(cache.get(md(s),[]))); print('   KO counts production minus cache',{k:A[k]-B[k] for k in set(A)|set(B) if A[k]!=B[k]})
a={md(s):q for q,s in prot[0].items()}; b={md(s):q for q,s in prot[1].items()}; d=[(k,ko(hit[0].get(a[k],[])),ko(hit[1].get(b[k],[]))) for k in set(a)&set(b) if ko(hit[0].get(a[k],[]))!=ko(hit[1].get(b[k],[]))]
print('production, proteins in both iterations',len(set(a)&set(b)),'of',len(a),len(b),'with another KO in iteration 1',len(d),d[:10])
