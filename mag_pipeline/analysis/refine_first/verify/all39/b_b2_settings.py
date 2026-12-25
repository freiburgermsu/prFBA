"""Audit part 3: settings, code, tools, database paths, block sizes of every refinement run and DAS Tool run: the 29 against the pilot ten."""
import glob, hashlib, json, os, re
from collections import defaultdict, Counter
H=os.path.expanduser('~'); B=f'{H}/magp_refine_first'; PROD=f'{H}/Documents/prFBA/mag_pipeline/runs/salterns_all'; SN=f'{B}/code_snapshot_pinned/prFBA'
TEN=["R2_C_D2","R2A_B_H2O","R2_restored_H2O","R1_A_D1","SF2_A_H2O","R1_C_H2O","R2_B_D1","R2A_A_D2","R2_restored_C_black","SF2_C_H2O"]
S=sorted({os.path.basename(d)[:-13] for d in glob.glob(f'{PROD}/*.combined_031') if os.path.isdir(d)}); OD={s:(f'{B}/pilot/{s}' if s in TEN else f'{B}/all39/out/{s}') for s in S}
j=lambda p:json.load(open(p)); dg=lambda o:hashlib.sha1(json.dumps(o,sort_keys=True).encode()).hexdigest()[:10]
grp=defaultdict(lambda:defaultdict(list)); prob=[]; nr=Counter()
for s in S:
    O=OD[s]; g='pilot' if s in TEN else 'new'; pr=j(f'{PROD}/{s}.combined_031/run.json'); ps=j(f'{PROD}/{s}.combined_031/refine_state.json')
    runs=[r for r in glob.glob(f'{O}/run/*') if os.path.basename(r)=='self' or os.path.basename(r).startswith('F1.')]
    for r in runs:
        n=os.path.basename(r); a=j(f'{r}/run.json'); b=j(f'{r}/refine_state.json'); nr[g]+=1
        code={k:v['sha256'] for k,v in b['code']['files'].items()}; code2={k:v['sha256'] for k,v in a['code']['files'].items()}
        if code!=code2: prob.append((s,n,'run.json and refine_state.json code differ'))
        if code!={k:v['sha256'] for k,v in ps['code']['files'].items()}: prob.append((s,n,'code differs from production'))
        if b['settings']!=ps['settings']: prob.append((s,n,'settings differ from production',b['settings'],ps['settings']))
        grp['settings'][json.dumps(b['settings'],sort_keys=True)].append((g,s)); grp['code'][dg(code)].append((g,s)); grp['ext'][json.dumps({k:v['sha256'][:12] for k,v in b['code'].get('external_modules',{}).items()})].append((g,s)); grp['stop_reason'][b.get('stop_reason')].append((g,s)); grp['phase'][b['phase']].append((g,s))
        i,pi=a['inputs'],pr['inputs']
        for k in ('assembly','depth_dir','depth_table','own_library','sample'):
            if i[k]!=pi[k]: prob.append((s,n,k,i[k],pi[k]))
        if i['sample']!=s or i['own_library']!=s: prob.append((s,n,'sample/own_library',i))
        for k in ('assembly','depth_table'):
            if a['input_stamps'][k].get('sha256')!=pr['input_stamps'][k].get('sha256'): prob.append((s,n,k,'sha differs from production'))
        da,dp=({x:v.get('sha256') for x,v in z['input_stamps']['depth_dir']['other_files'].items()} for z in (a,pr))
        if da!=dp: prob.append((s,n,'depth_dir files differ from production',len(da),len(dp)))
        pj=j(f'{r}/pilot.json')
        if not pj['done'] or pj['bins']+pj['context']!=a['n_mags']: prob.append((s,n,'pilot.json',pj,a['n_mags']))
    # command templates
    for f in glob.glob(f'{O}/logs/refine_*.log'):
        if not re.search(r'refine_(self|F1\..*)\.log$',f): continue
        for l in open(f,errors='replace'):
            m=re.search(r'\] run: (.*)$',l)
            if not m: continue
            c=m.group(1).replace(O,'<O>').replace(s,'<S>'); c=re.sub(r'<O>/run/[^ ]*','<RUN>',c); c=re.sub(r'<O>/[^ ]*','<OF>',c); c=re.sub(r'/home/freiburger/magp_refine_first/(all39/out|pilot)/cache/[^ ]*','<CACHE>',c); c=re.sub(r'/home/freiburger/Documents/salterns_rollout_local/rollout(_poplar)?/<S>[^ ]*','<ROLL>',c); c=re.sub(r'/tmp/ro_[0-9a-f]+','<TMP>',c); c=re.sub(r'(--threads|-t) \d+',r'\1 N',c); c=re.sub(r'(<CACHE>|<RUN>)( \1)+',r'\1+',c)
            grp['cmd'][c[:420]].append((g,s))
    for t in ('checkm2','gunc'):
        w=open(f'{O}/env_{t}/bin/diamond').read().replace(O,'<O>'); grp['wrapper_'+t][w].append((g,s))
        ln={x:os.readlink(f'{O}/env_{t}/bin/{x}') for x in os.listdir(f'{O}/env_{t}/bin') if x!='diamond'}; grp['envlinks_'+t][dg(ln)].append((g,s))
    for f in glob.glob(f'{O}/arm/F1_das/*_DASTool.log'):
        t=open(f).read().split('Parameters:')[1].split('Analyzing')[0].replace(O,'<O>'); t=re.sub(r'/[^ \t]*/multi/'+s,'<P>',t).replace(s,'<S>'); t=re.sub(r'(--bins\t).*',r'\1..',t); t=re.sub(r'(--labels\t).*',r'\1..',t); grp['das'][t].append((g,s))
    for f in glob.glob(f'{O}/arm/F1_das/*_DASTool.log'):
        lb=re.search(r'--labels\t(.*)',open(f).read()).group(1); grp['das_labels'][lb].append((g,s))
out={}
for k,v in grp.items():
    print('##',k,len(v),'variants')
    for x,z in sorted(v.items(),key=lambda q:-len(q[1])):
        c=Counter(g for g,_ in z); ss={g:len({s for h,s in z if h==g}) for g in c}
        print('  ',dict(c),'samples',ss,'|',str(x)[:900].replace('\n',' \\n '), '' if min(len(set(s for _,s in z)),99)>4 else sorted(set(s for _,s in z)))
print('refinement runs',dict(nr)); print('problems',len(prob)); [print(p) for p in prob[:60]]
# snapshot now
import collections
ref=j(f'{OD["R1_A_H2O"]}/run/self/refine_state.json')['code']['files']; bad=[]
for k,v in ref.items():
    p=next((x for x in (f'{SN}/{k}',) if os.path.exists(x)),None); 
    if not p or hashlib.sha256(open(p,'rb').read()).hexdigest()!=v['sha256']: bad.append(k)
print('snapshot files now differing from the recorded hashes:',bad,'of',len(ref))
