"""Draft models only (about 3 s each) for every distinct function set: a key of the whole draft (reactions, equations, bounds) shows which sets lead to the same metabolic model."""
import hashlib, json, os, sys, time
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import models as M
def draft(job):
    uid,tk,fns=job; G=M.GC; b,_=G.build_draft({f:1.0 for f in fns},tk,G.safe_id("x")); core,gpr=G.rxn_sets(b)
    k=hashlib.sha256("\n".join(sorted(f"{r.id}|{r.build_reaction_string()}|{r.bounds}" for r in b.reactions)).encode()).hexdigest()[:16]
    return uid,k,tk,sorted(gpr),len(core)
if __name__=="__main__":
    import multiprocessing as mp; U,A=M.units(); t=time.time(); out={}
    with mp.get_context("spawn").Pool(8,initializer=M.winit) as P:
        for u,k,tk,g,n in P.imap_unordered(draft,[(u,*v) for u,v in U.items()],chunksize=4): out[u]=dict(key=tk+":"+k,gene_rxns=g,n_rxn=n)
    json.dump(out,open(M.O+"/out/drafts.json","w")); print(len(out),"sets",len({v["key"] for v in out.values()}),"distinct drafts",round(time.time()-t),"s")
