"""Audit part 4: logs (errors, retries, failed fetches), rc of every timed step, rows returned by CheckM2 and GUNC against genomes given, truncated tables, binner results."""
import csv, glob, json, os, re, sys
from collections import Counter, defaultdict
import pandas as pd
H=os.path.expanduser('~'); B=f'{H}/magp_refine_first'; PROD=f'{H}/Documents/prFBA/mag_pipeline/runs/salterns_all'
TEN=["R2_C_D2","R2A_B_H2O","R2_restored_H2O","R1_A_D1","SF2_A_H2O","R1_C_H2O","R2_B_D1","R2A_A_D2","R2_restored_C_black","SF2_C_H2O"]
S=[s for s in sorted({os.path.basename(d)[:-13] for d in glob.glob(f'{PROD}/*.combined_031') if os.path.isdir(d)}) if s not in TEN]; assert len(S)==29
O=lambda s:f'{B}/all39/out/{s}'; M=lambda s:f'{B}/multi/{s}'; prob=[]; tot=Counter()
pat=re.compile(r'error|warn|traceback|exception|fail|kill|abort|segfault|segmentation|no space|cannot|could not|retry|retri|timed? ?out|truncat|corrupt|oom|memory|not in the cache|refus|skipp',re.I)
msgs=defaultdict(lambda:[0,set(),None])
def norm(l): return re.sub(r'\d+','#',re.sub(r'/[^ ]+','<path>',re.sub(r'(R1|R2A|R2|SF2)_[A-Za-z_]+?\d?[A-Z0-9a-z]*__[^ :,]+','<MAG>',l)))[:200]
for s in S:
    fs=glob.glob(f'{O(s)}/logs/*')+glob.glob(f'{O(s)}/score/*/batch_*/*.log')+glob.glob(f'{O(s)}/arm/F1_das/dastool.stdout')+glob.glob(f'{B}/all39/logs/{s}.*.log')+glob.glob(f'{M(s)}/mb/out_Q*/metabat2.log')+glob.glob(f'{M(s)}/mx/out_Q*/*.log')+glob.glob(f'{M(s)}/cc/out_Q*/*log*')+glob.glob(f'{M(s)}/das/B_D5/dastool.stdout'); tot['logs']+=len(fs)
    for f in fs:
        for l in re.split(r'[\r\n]',open(f,errors='replace').read()):
            if pat.search(l):
                k=norm(l.strip()); m=msgs[k]; m[0]+=1; m[1].add(s); m[2]=m[2] or (f.replace(B,''),l.strip()[:300])
    # timing rows
    t=pd.read_csv(f'{O(s)}/timing.tsv',sep='\t'); tot['timed']+=len(t); 
    if (t.rc!=0).any(): prob.append((s,'timed step rc!=0',t[t.rc!=0].to_dict('records')))
    # score batches
    a=pd.read_csv(f'{O(s)}/score/checkm2/all.tsv',sep='\t',dtype={'Name':str}); g=pd.read_csv(f'{O(s)}/score/gunc/all.tsv',sep='\t',dtype={'genome':str})
    n2=sum(int(x.split(':')[1]) for x in t.name[t.name.str.startswith('checkm2:')]); ng=sum(int(x.split(':')[1]) for x in t.name[t.name.str.startswith('gunc:')])
    tot['cm2_given']+=n2; tot['cm2_rows']+=len(a); tot['gunc_given']+=ng; tot['gunc_rows']+=len(g)
    if len(a)!=n2 or a.Name.duplicated().any() or a[['Completeness','Contamination']].isna().any().any(): prob.append((s,'checkm2 score rows',n2,len(a)))
    if len(g)!=ng or g.genome.duplicated().any(): prob.append((s,'gunc score rows',ng,len(g)))
    gn=g[g['pass.GUNC'].isna()|g['clade_separation_score'].isna()]
    if len(gn): prob.append((s,'gunc score rows without verdict',len(gn)))
    # refinement runs
    for r in sorted(glob.glob(f'{O(s)}/run/*')):
        n=os.path.basename(r); b=json.load(open(f'{r}/refine_state.json')); its=sorted(glob.glob(f'{r}/iter*'),key=lambda x:int(x.rsplit('iter',1)[1])); tot['runs']+=1; h={x['iteration']:x for x in b['history']}
        for i in its:
            k=int(i.rsplit('iter',1)[1]); tot['iters']+=1; q=f'{i}/qc/qc.tsv'
            if not os.path.exists(q): tot['iter_without_qc']+=1; prob.append((s,n,k,'no qc.tsv',h.get(k))) ; continue
            q=pd.read_csv(q,sep='\t'); want=h[k]['proposed'] if k in h else None; tot['qc_rows']+=len(q); tot['qc_want']+=want or 0
            if want is not None and len(q)!=want: prob.append((s,n,k,'qc rows',len(q),'proposed',want))
            for c in ('checkm2_completeness','checkm2_contamination','gunc_pass','gunc_css'):
                if q[c].isna().any(): prob.append((s,n,k,f'{c} empty for',q.mag[q[c].isna()].tolist()))
            for f in ('audit/contig_evidence.tsv','audit/mag_summary.tsv'):
                if os.path.exists(f'{i}/{f}'):
                    raw=open(f'{i}/{f}','rb').read()
                    if not raw.endswith(b'\n'): prob.append((s,n,k,f,'does not end in a newline'))
            sel=json.load(open(f'{i}/refine.json')) if os.path.exists(f'{i}/refine.json') else None
        rs=pd.read_csv(f'{r}/final/refine_summary.tsv',sep='\t'); 
        if len(rs)!=json.load(open(f'{r}/run.json'))['n_mags']: prob.append((s,n,'refine_summary rows'))
        fb=[x for x in glob.glob(f'{r}/final/bins/*.fa')]; w=json.load(open(f'{r}/pilot.json'))['bins']
        if len(fb)!=w: prob.append((s,n,'final bins',len(fb),w))
        for x in fb:
            raw=open(x,'rb').read()
            if not raw.endswith(b'\n') or not raw: prob.append((s,n,x,'truncated?'))
    # binners: log totals against the table used
    c={k:pd.read_csv(f'{M(s)}/c2b/{k}.tsv',sep='\t',header=None,names=['c','b'],dtype=str) for k in ('mb1500_Q','mx1000_Q','cc1000_Q')}
    m=re.search(r'(\d+) bins \((\d+) bases',open(f'{M(s)}/mb/out_Q_1500/metabat2.log').read()); 
    if int(m.group(1))!=c['mb1500_Q'].b.nunique(): prob.append((s,'metabat2 bins',m.group(1),c['mb1500_Q'].b.nunique()))
    lm=open(f'{M(s)}/mx/out_Q_1000/maxbin2.log').read(); m=re.search(r'Yielded (\d+) bins',lm); m2=re.search(r'(\d+) contigs in (\d+) bins ->',lm)
    if not(m and m2 and int(m.group(1))==c['mx1000_Q'].b.nunique()==int(m2.group(2)) and int(m2.group(1))==len(c['mx1000_Q'])): prob.append((s,'maxbin2',m and m.group(1),m2 and m2.groups(),c['mx1000_Q'].b.nunique(),len(c['mx1000_Q'])))
    if len(re.findall('Located abundance file',lm))!=len(json.load(open(f'{M(s)}/prep_info.json'))['libs']): prob.append((s,'maxbin2 abundance files'))
    if f'/{s}/' not in lm: prob.append((s,'maxbin2 log of another sample'))
    lc=open(f'{M(s)}/cc/out_Q_1000/concoct.log').read(); mm=pd.read_csv(f'{M(s)}/cc/out_Q_1000/clustering_merged.csv')
    if len(mm)!=len(c['cc1000_Q']): prob.append((s,'concoct merged rows',len(mm),len(c['cc1000_Q'])))
    a_=open(f'{M(s)}/cc/out_Q_1000/args.txt').read()
    for z in (f"/{s}/cc/Q.cov.tsv",f"/{s}/cc/Q.split.fa","clusters=400","length_threshold=1000","seed=1","iterations=500","total_percentage_pca=90"):
        if z not in a_: prob.append((s,'concoct args',z))
    for k in ('mb','mx','cc'):
        x=re.findall(r'\brc=(-?\d+)',open(f'{B}/all39/logs/{s}.{k}.log').read())
        if set(x)!={'0'}: prob.append((s,k,'rc',x))
print(dict(tot)); print('PROBLEMS',len(prob)); [print(p) for p in prob]
print('MESSAGES')
for k,(n,ss,ex) in sorted(msgs.items(),key=lambda z:-z[1][0])[:80]: print(n,len(ss),'|',k,'| e.g.',ex[0])
