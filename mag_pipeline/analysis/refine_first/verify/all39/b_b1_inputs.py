"""Audit part 1+2: inputs of the 39 samples, contig-level integrity of every kept/added genome (own readers, nothing imported from the run's code)."""
import csv, glob, hashlib, json, os, sys
from collections import defaultdict, Counter
from concurrent.futures import ProcessPoolExecutor
H=os.path.expanduser('~'); B=f'{H}/magp_refine_first'; OUT=f'{B}/all39/out'; PROD=f'{H}/Documents/prFBA/mag_pipeline/runs/salterns_all'
TEN=["R2_C_D2","R2A_B_H2O","R2_restored_H2O","R1_A_D1","SF2_A_H2O","R1_C_H2O","R2_B_D1","R2A_A_D2","R2_restored_C_black","SF2_C_H2O"]
SETS=["mb1500_Q","mx1000_Q","cc1000_Q","mb2500_prod","mx1000_prod","cc2500_prod"]
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1<<22),b''): h.update(b)
    return h.hexdigest()
def fa(p):
    d,n={},None
    with open(p) as f:
        for l in f:
            if l[0]=='>': 
                n=l[1:].split()[0]; assert n not in d,(p,n); d[n]=[]
            else: d[n].append(l.strip())
    return {k:''.join(v) for k,v in d.items()}
def c2b(p):
    d=defaultdict(set); seen=set(); dup=0
    for l in open(p):
        c,b=l.rstrip('\n').split('\t')[:2]; dup+=c in seen; seen.add(c); d[b].add(c)
    return d,dup
def one(s):
    new=s not in TEN; r=dict(sample=s,new=new); pr=f'{PROD}/{s}.combined_031'; ri=json.load(open(f'{pr}/run.json')); asm=ri['inputs']['assembly']; st=ri['input_stamps']['assembly']
    root=next(x for x in (f'{B}/multi','/mnt/hot/prfba_taxfold_runs/explore_ab/multi') if os.path.exists(f'{x}/{s}/c2b/cc1000_Q.tsv')); D=f'{root}/{s}'
    r.update(prod_sample=ri['inputs']['sample'],own_library=ri['inputs']['own_library'],prod_assembly=asm,asm_sha_now=sha(asm),prod_asm_sha=st.get('sha256'),A_sha=sha(f'{D}/sets/A.fa'))
    a=fa(asm); A=fa(f'{D}/sets/A.fa'); L={k:len(v) for k,v in a.items()}
    big={k for k,v in L.items() if v>=1000}
    r.update(asm_contigs=len(a),asm_bp=sum(L.values()),asm_ge1kb=len(big),A_contigs=len(A),A_bp=sum(map(len,A.values())),A_equals_ge1kb=set(A)==big,A_same_seq=all(a.get(k)==v for k,v in A.items()),A_missing_ge1kb=len(big-set(A)),A_extra=len(set(A)-set(a)))
    info=json.load(open(f'{D}/prep_info.json')) if os.path.exists(f'{D}/prep_info.json') else None
    if info:
        r.update(prep_roll=info['roll'],prep_run_ok=info['run']==pr,roll_is_prod=asm.startswith(info['roll']+'/'),libs=len(info['libs']),own_in_libs=s in info['libs'],libs_groups=','.join(sorted({x.rsplit('_',2)[0] if not x.startswith('R2_restored') else 'R2_restored' for x in info['libs']})),depth_maxdiff=info.get('merged_d1000_vs_prod_d2500_maxabsdiff'))
        bad=[k for k,(src,h) in info.get('sources',{}).items() if sha(f'{D}/{k}')!=h] if 'sources' in info else None; r['prep_sources_sha_differ']=bad
        r['prep_sources_foreign']=[src for src,h in info.get('sources',{}).values() if f'/{s}/' not in src]
    # depth table belongs to this assembly
    dt=ri['inputs']['depth_table']; n=bad=0
    with open(dt) as f:
        hd=f.readline().rstrip('\n').split('\t')
        for l in f:
            x=l.split('\t',2); n+=1; bad+= L.get(x[0])!=int(float(x[1]))
    r.update(depth_rows=n,depth_len_mismatch=bad,depth_cols=len(hd),depth_path_ok=f'/{s}/' in dt)
    # production kept/failed
    rs=list(csv.DictReader(open(f'{pr}/final/refine_summary.tsv'),delimiter='\t')); keep={x['mag'] for x in rs if str(x['keep_final']).strip().lower() in ('1','1.0','true')}
    P={x['mag']:fa(f"{pr}/final/bins/{x['mag']}.fa") for x in rs}; P={m:{k.split('|')[-1]:v for k,v in d.items()} for m,d in P.items()}
    r.update(prod_mags=len(P),prod_kept=len(keep),prod_seq_bad=sum(a.get(k)!=v.upper() and a.get(k,'').upper()!=v.upper() for d in P.values() for k,v in d.items()))
    kc=[k for m in keep for k in P[m]]; r['prod_kept_contig_twice']=len(kc)-len(set(kc)); kc=set(kc); fc={k for m in P if m not in keep for k in P[m]}; mag=kc|fc
    # the six binner sets
    q_expected=(set(A)-mag)|fc
    for x in SETS:
        d,dup=c2b(f'{D}/c2b/{x}.tsv'); cs=set().union(*d.values()) if d else set()
        r[f'{x}.sha']=sha(f'{D}/c2b/{x}.tsv'); r[f'{x}.bins']=len(d); r[f'{x}.contigs']=len(cs); r[f'{x}.dup']=dup; r[f'{x}.notinA']=len(cs-set(A)); r[f'{x}.bins250']=sum(sum(L[c] for c in v if c in L)>=250000 for v in d.values())
        if x.endswith('_Q'): r[f'{x}.in_kept']=len(cs&kc); r[f'{x}.short']=sum(L[c]<{'mb1500_Q':1500}.get(x,1000) for c in cs if c in L); r[f'{x}.bp_share_of_Q']=round(sum(L[c] for c in cs if c in L)/sum(L[c] for c in q_expected),3)
    qi=f'{D}/sets/Q.ids'; r['Q_ids_ok']=(set(open(qi).read().split())==q_expected) if os.path.exists(qi) else None; r['Q_contigs']=len(q_expected)
    # DAS_Tool on production's sets (gate 1)
    for f in glob.glob(f'{D}/eval/das_validation.json'): r['gate1']=json.load(open(f))['identical']
    # added genomes
    O=f"{OUT if new else B+'/pilot'}/{s}"; K=json.load(open(f'{O}/arm/F1_das/kept.json')); R0=json.load(open(f'{O}/arm/R0/kept.json')); add={b:v for b,v in K.items() if v['source']!='production'}
    r.update(R0_n=len(R0),R0_equal=set(R0)==keep and all(set(R0[m]['contigs'])==set(P[m]) for m in keep),F1_n=len(K),added=len(add),frozen_same=all(set(K[m]['contigs'])==set(P[m]) for m in keep if m in K) and keep<=set(K))
    cnt=Counter(c for v in K.values() for c in v['contigs']); r['contig_twice_kept']=sum(v>1 for v in cnt.values()); r['added_contigs_in_kept_mag']=sum(c in kc for v in add.values() for c in v['contigs']); r['added_contigs_missing']=sum(c not in a for v in add.values() for c in v['contigs'])
    rows=[]
    for b,v in add.items():
        h=hashlib.sha1('\n'.join(sorted(v['contigs'])).encode()).hexdigest()[:16]; p=f'{O}/eval/fa/{h}.fa'; q=fa(p) if os.path.exists(p) else None
        seqs=[a[c] for c in v['contigs']]; bp=sum(map(len,seqs)); gc=sum(x.upper().count('G')+x.upper().count('C') for x in seqs); n_=sum(x.upper().count('N') for x in seqs); ls=sorted(map(len,seqs),reverse=True); t=0
        for z in ls:
            t+=z
            if t>=bp/2: break
        fpool={m:sum(L[c] for c in v['contigs'] if c in P[m])/bp for m in P if m not in keep}; fb=max(fpool,key=fpool.get) if fpool else ''
        rows.append(dict(sample=s,new=new,bin=b,hash=h,fa_exists=q is not None,fa_names_ok=q is not None and set(q)==set(v['contigs']),fa_seq_ok=q is not None and all(a.get(k,'').upper()==z.upper() for k,z in q.items()),n_contigs=len(ls),bp=bp,n50=z,min_len=ls[-1],max_len=ls[0],gc=round(gc/bp,4),n_frac=n_/bp,gc_sd=round((sum(len(x)*((x.upper().count('G')+x.upper().count('C'))/len(x)-gc/bp)**2 for x in seqs)/bp)**.5,4),comp=v['comp'],cont=v['cont'],gunc=v['gunc'],css=v['css'],share_from_failed_mag=round(fpool.get(fb,0),3),failed_mag=fb,in_Q=all(c in q_expected for c in v['contigs'])))
    # every fa in eval/fa
    allfa=glob.glob(f'{O}/eval/fa/*.fa'); bad=0
    for p in allfa:
        q=fa(p); bad+= any(a.get(k,'').upper()!=z.upper() for k,z in q.items()) or hashlib.sha1('\n'.join(sorted(q)).encode()).hexdigest()[:16]!=os.path.basename(p)[:-3]
    r.update(eval_fa=len(allfa),eval_fa_bad=bad)
    return r,rows
if __name__=='__main__':
    S=sorted({os.path.basename(d)[:-13] for d in glob.glob(f'{PROD}/*.combined_031') if os.path.isdir(d)}); assert len(S)==39,len(S)
    if len(sys.argv)>1: S=sys.argv[1:]
    with ProcessPoolExecutor(4) as ex: z=list(ex.map(one,S))
    json.dump([x[0] for x in z],open('b1_samples.json','w'),indent=1); json.dump([y for x in z for y in x[1]],open('b1_added.json','w'),indent=1); print('ok',len(z))
