# fresh genomes (random fv1, not among the agent's 30), own driver, repaired gapfiller; whole vs split
import sys,os,json,gzip,random,re,time,multiprocessing as mp
D='/home/freiburger/Documents'; FV=os.path.expanduser('~/prfba_funcvote/function_cache/fv1/records/'); H=os.path.expanduser('~/prfba_funcvote/fvwf/multifunction/check')
SP=re.compile(r'\s*;\s+|\s+[@/]\s+')
def init():
    sys.path[:0]=[D+'/prFBA/gem_flux_validation/scripts',D+'/prFBA/gem_flux_validation/atp_loops']
    import gf_core as G; G.PINS['modelseedpy']=D+'/ModelSEEDpy-c2e31a0-gfcand'
    import resolve_patch; resolve_patch.apply(); resolve_patch.apply_tolerance(); G.worker_init()
def job(a):
    g,v=a; import run_models as RM, score as S, modelseedpy; t=time.time(); F=set(json.load(gzip.open(FV+g+'.json.gz'))['fn'])
    if v=='split': F={p.strip() for f in F for p in SP.split(f) if p.strip()}
    try:
        _,_,r=RM.build_model({f:1. for f in F},'gramneg',f'chk_{g}_{v}'.replace('.','_'),'glucose')
        return dict(g=g,v=v,ms=modelseedpy.__file__,gene=sorted(r['draft']['gene_rxns']),gf=sorted(r['gapfill']['new_rxn']),err=r['gapfill'].get('error'),gate=S.model_gates(r),glc=r['growth']['glucose'],bio=sorted(f'{k}|{m}' for k,q in r['biolog'].items() for m,y in q.items() if y>1e-5),empty=r['gs_atp'].get('empty'),s=time.time()-t)
    except Exception as e: return dict(g=g,v=v,error=repr(e))
if __name__=='__main__':
    used={json.loads(l)['target'] for l in open(H+'/../out/models.jsonl')}; L=sorted(x[:-8] for x in os.listdir(FV) if x.endswith('.json.gz')); random.Random(2024).shuffle(L); P=[g for g in L if g not in used][:6]
    with mp.get_context('spawn').Pool(12,initializer=init) as p, open(H+'/c4_models.jsonl','w') as fh:
        for r in p.imap_unordered(job,[(g,v) for g in P for v in('whole','split')]): fh.write(json.dumps(r)+'\n'); fh.flush(); print(r['g'],r['v'],r.get('error'),r.get('s'),flush=True)
    print('BUILD DONE')
