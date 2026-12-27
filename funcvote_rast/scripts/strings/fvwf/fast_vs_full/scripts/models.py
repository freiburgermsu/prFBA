"""Task 3: one metabolic model per distinct function-string set. Arms BV (BV-BRC's own strings), B1, A3n, fastE2E, A3; each whole and split into single functions.
Build path: gem_flux_validation run_models.build_model with the repaired gapfiller (ModelSEEDpy-c2e31a0-gfcand + resolve_patch.apply + apply_tolerance = arm A8), templates 21a8084, gapfill on glucose."""
import argparse, gzip, hashlib, json, os, sys, time, traceback
H=os.path.dirname(os.path.abspath(__file__)); O=os.path.dirname(H); DOCS="/home/freiburger/Documents"
GF=DOCS+"/prFBA/gem_flux_validation"
def winit():
    sys.path[:0]=[GF+"/scripts",GF+"/atp_loops"]; import gf_core as G
    G.PINS["modelseedpy"]=DOCS+"/ModelSEEDpy-c2e31a0-gfcand"; G.PINS["templates"]=DOCS+"/ModelSEEDTemplates-c12run/templates/v7.0/"
    import resolve_patch; resolve_patch.apply(); resolve_patch.apply_tolerance(); G.worker_init(); import run_models as RM; globals().update(GC=G,RMM=RM)
def build(job):
    uid,tk,fns=job; t=time.time(); r=dict(unit=uid,template=tk,n_fn=len(fns),status="ok")
    try:
        mdl,_,rec=RMM.build_model({f:1.0 for f in fns},tk,GC.safe_id(uid),"glucose"); r["record"]=rec
        import cobra
        with gzip.open(f"{O}/out/models/{uid}.model.json.gz","wt") as fh: json.dump(cobra.io.model_to_dict(mdl),fh)
    except Exception as e: r["status"]=f"error {type(e).__name__}: {str(e)[:300]}"; r["tb"]=traceback.format_exc()[-2000:]
    r["s"]=round(time.time()-t,1); p=f"{O}/out/models/{uid}.json"; json.dump(r,open(p+".tmp","w")); os.replace(p+".tmp",p); return uid,r["status"],r["s"]
def units():
    from lib import IDS,NM,bvrows,route,b1,gz,FM,hyp
    sys.path.insert(0,DOCS+"/prFBA/region_validation/picrust2_comparison/scripts"); from phenotype_arm import GRAMPOS_PHYLA
    L={r["genome_id"]:r for r in json.load(open(O+"/data/lineage.json"))}; U,A={},{}
    for g in IDS:
        tk="archaea" if (L[g].get("superkingdom") or "").startswith("Arch") else "grampos" if L[g].get("phylum") in GRAMPOS_PHYLA else "gramneg"
        S={"BV":[r.get("product") for r in bvrows(g)],"B1":[f.get("function") for f in b1(g)],"A3n":[f.get("function") for f in route("A3n",g)["features"]],"A3":[f.get("function") for f in route("A3",g)["features"]]}
        p=f"{O}/out/fastE2E/{g}.json.gz"
        if os.path.exists(p): S["fastE2E"]=[f.get("function") for f in gz(p)["features"]]
        for a,v in S.items():
            w=sorted({x.strip() for x in v if x and x.strip()}); s=sorted({y.strip() for x in w for y in FM.split_role(x) if y.strip()})
            for m,z in (("whole",w),("split",s)):
                d=hashlib.sha256(("\n".join([tk]+z)).encode()).hexdigest()[:16]; U[d]=(tk,z); A[f"{g}|{a}|{m}"]=d
    return U,A
if __name__=="__main__":
    ap=argparse.ArgumentParser(); ap.add_argument("--workers",type=int,default=20); a=ap.parse_args(); sys.path.insert(0,H); os.makedirs(O+"/out/models",exist_ok=True)
    U,A=units(); json.dump(A,open(O+"/out/model_units.json","w"),indent=0)
    def ok(u):
        try: return json.load(open(f"{O}/out/models/{u}.json"))["status"]=="ok"
        except Exception: return False
    D=json.load(open(O+"/out/drafts.json")); done={D[u]["key"] for u in U if ok(u)}; T=[]        # one build per distinct draft (drafts.py): equal drafts give equal models
    for u,v in U.items():
        if D[u]["key"] not in done: done.add(D[u]["key"]); T.append((u,*v))
    print(len(A),"arms",len(U),"distinct sets",len(T),"to build",flush=True)
    import multiprocessing as mp; t=time.time()
    with mp.get_context("spawn").Pool(a.workers,initializer=winit,maxtasksperchild=6) as P:
        for i,x in enumerate(P.imap_unordered(build,T),1): print(time.strftime("%T"),i,len(T),*x,flush=True)
    print("MODELS DONE",round(time.time()-t),"s")
