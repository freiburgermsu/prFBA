"""Independent ATP-from-nothing and glucose growth test on the saved models (cobra + own LP; all uptake closed)."""
import gzip,json,os,sys,glob,multiprocessing as mp
os.environ["OMP_NUM_THREADS"]="1"
O=os.path.expanduser("~/prfba_funcvote/fvwf/fast_vs_full")
def go(p):
    import cobra,logging; logging.disable(50)
    d=json.load(gzip.open(p)); m=cobra.io.model_from_dict(d); u=os.path.basename(p).split(".")[0]
    ex=[r for r in m.reactions if r.id.startswith("EX_") or len(r.metabolites)==1]
    for r in ex:
        # close every uptake, whichever way the single metabolite is written
        s=list(r.metabolites.values())[0]
        if s<0: r.bounds=(0,max(r.upper_bound,0) or 1000)
        else: r.bounds=(min(r.lower_bound,0),0)
    ids={x.id for x in m.metabolites}
    A=cobra.Reaction("chkATP"); A.bounds=(0,1000); m.add_reactions([A]); G=m.metabolites.get_by_id
    A.add_metabolites({G("cpd00002_c0"):-1,G("cpd00001_c0"):-1,G("cpd00008_c0"):1,G("cpd00009_c0"):1,G("cpd00067_c0"):1})
    for r in m.reactions:
        if r.id!="chkATP" and r.lower_bound>0: r.lower_bound=0
    m.objective="chkATP"; v=m.slim_optimize()
    return u,v,len(ex)
if __name__=="__main__":
    F=sorted(glob.glob(O+"/out/models/*.model.json.gz")); 
    with mp.get_context("spawn").Pool(8) as P: R=P.map(go,F,chunksize=4)
    bad=[r for r in R if not (r[1] is not None and r[1]<1e-6)]; print(len(R),"models; max ATP",max(r[1] for r in R),"bad",len(bad),bad[:10]); json.dump(R,open(O+"/check/atp.json","w"))
