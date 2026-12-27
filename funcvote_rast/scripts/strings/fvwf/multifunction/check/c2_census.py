# own census: own role map from template JSON, own splitting, sample drawn with a different seed, lineage-free gramneg + grampos
import gzip,json,os,re,random,statistics as st,collections as cl,multiprocessing as mp
FV=os.path.expanduser('~/prfba_funcvote/function_cache/fv1/records/')
TP='/home/freiburger/Documents/ModelSEEDTemplates-c12run/templates/v7.0/'
N=lambda s:re.sub(r'[\W_]+','',s.strip().lower())
def rmap(fn):
    t=json.load(open(TP+fn)); nm={r['id']:N(r['name']) for r in t['roles']}; raw={r['id']:r['name'] for r in t['roles']}
    cx={c['id']:[(nm[x['templaterole_ref'].split('/')[-1]],x) for x in c['complexroles']] for c in t['complexes']}
    m=cl.defaultdict(set)
    for r in t['reactions']:
        for c in r.get('templatecomplex_refs') or []:
            for n,x in cx[c.split('/')[-1]]: m[n].add(r['id'])
    return m,t,cx,raw
M,t,cx,raw=rmap('GramNegModelTemplateV7.json')
SP=re.compile(r'\s*;\s+|\s+[@/]\s+')
print('template roles',len(t['roles']),'containing a separator',[r['name'] for r in t['roles'] if SP.search(r['name'])][:40], sum(bool(SP.search(r['name'])) for r in t['roles']))
print('of those used by reactions',[r['name'] for r in t['roles'] if SP.search(r['name']) and N(r['name']) in M])
print('triggering values',cl.Counter(str(x.get('triggering')) for c in cx.values() for _,x in c))
print('templatecomplex empties',sum(not r.get('templatecomplex_refs') for r in t['reactions']),len(t['reactions']))
def one(g):
    d=json.load(gzip.open(FV+g+'.json.gz')); F=set(d['fn']); mu=[f for f in F if len([p for p in SP.split(f) if p.strip()])>1]
    P={N(p) for f in F for p in SP.split(f)}; W={N(f) for f in F}
    a=set().union(*[M[n] for n in W if n in M]); b=set().union(*[M[n] for n in P if n in M])
    semi=[f for f in mu if re.search(r'\s*;\s+',f)]
    SA=re.compile(r'\s+[@/]\s+'); Q={N(p) for f in F for p in SA.split(f)}; c=set().union(*[M[n] for n in Q if n in M])
    alt=cl.Counter()
    for f in semi:
        h=[set().union(*[M[N(q)] for q in SA.split(p) if N(q) in M]) if any(N(q) in M for q in SA.split(p)) else set() for p in re.split(r'\s*;\s+',f)]; h=[x for x in h if x]
        alt['none' if not h else 'one' if len(h)==1 else 'same' if all(x==h[0] for x in h) else 'diff']+=1
    return len(F),len(mu),sum(N(f) in M for f in mu),sum(any(N(p) in M for p in SP.split(f)) for f in mu),len(a),len(b),len(a-b),len(b-c),dict(alt),sorted(a-b)
if __name__=='__main__':
    L=sorted(x[:-8] for x in os.listdir(FV) if x.endswith('.json.gz')); print('store',len(L)); random.Random(77).shuffle(L); L=L[:1500]
    with mp.get_context('fork').Pool(8) as p: R=p.map(one,L,chunksize=25)
    s=lambda i:sum(r[i] for r in R); md=lambda i:st.median(r[i] for r in R)
    print('multi share',s(1)/s(0),'median',md(1),'whole hit',s(2)/s(1),'split hit',s(3)/s(1)); print('rx',md(4),md(5),'gain q',st.quantiles([r[5]-r[4] for r in R],n=4),'mean',st.mean(r[5]-r[4] for r in R)); print('genomes that lose a rxn',sum(r[6]>0 for r in R),cl.Counter(x for r in R for x in r[9])); print('semicolon only',st.quantiles([r[7] for r in R],n=4),'mean',st.mean(r[7] for r in R)); a=cl.Counter(); [a.update(r[8]) for r in R]; n=sum(a.values()); print('alt',a,{k:round(v/n,3) for k,v in a.items()},'diff share among those that touch a reaction',a['diff']/(n-a['none']))
