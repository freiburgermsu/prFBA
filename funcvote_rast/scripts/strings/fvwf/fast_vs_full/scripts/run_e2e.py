"""Real fast route: contigs -> pyrodigal 3.7.1 (CPU, local) -> proteins + real organism name -> SEED A3n stages. out/fastE2E/<gid>.json.gz"""
import hashlib, os, sys, time
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0,os.path.expanduser("~/prfba_funcvote/borrow/scripts"))
import seedcall as S, pyrodigal
from match import clean
def calls(g):
    p=f"{S.O}/data/calls/{g}.json.gz"
    if os.path.exists(p): return S.gz(p)
    c=S.gz(f"{S.V}/inputs/{g}.contigs.json.gz")["contigs"]; tt=4 if g=="3066321.3" else 11; t=time.time()
    seqs=[(x["accession"],x["sequence"].upper().encode()) for x in c]; big=sum(len(s) for _,s in seqs)>=100000
    gf=pyrodigal.GeneFinder(meta=not big)
    if big: gf.train(*[s for _,s in seqs],translation_table=tt)
    out=[]
    for acc,s in seqs:
        for x in gf.find_genes(s):
            aa=clean(x.translate()); out.append({"id":f"{acc}_{x.begin}_{x.end}_{'+' if x.strand>0 else '-'}","contig":acc,"start":x.begin,"end":x.end,"strand":"+" if x.strand>0 else "-",
                "partial":bool(x.partial_begin or x.partial_end),"aa":aa,"md5":hashlib.md5(aa.encode()).hexdigest()})
    r={"genome_id":g,"table":tt,"meta_mode":not big,"pyrodigal":pyrodigal.__version__,"seconds":round(time.time()-t,2),"bp":sum(len(s) for _,s in seqs),"n_contigs":len(seqs),"genes":out}; S.save(p,r); return r
def go(g):
    p=f"{S.O}/out/fastE2E/{g}.json.gz"
    if os.path.exists(p): return
    try:
        G=calls(g); r=S.annotate(g,[(x["id"],x["aa"]) for x in G["genes"]],S.NM[g]["genome_name"],S.NM[g].get("superkingdom") or "Bacteria",G["table"]); r["call_seconds"]=G["seconds"]; S.save(p,r)
        print(time.strftime("%T"),g,S.NM[g]["genome_name"][:40],"genes",len(G["genes"]),"pyrodigal",G["seconds"],"s server",r["seconds"],"s db",r["similarity_dbs"],flush=True)
    except Exception as e: print(g,"FAILED",type(e).__name__,str(e)[:300],flush=True)
if __name__=="__main__":
    print("pyrodigal",pyrodigal.__version__); t=time.time()
    for g in S.IDS: calls(g)            # timed alone, one at a time
    print("calls",round(time.time()-t),"s",flush=True)
    with ThreadPoolExecutor(2) as ex: list(ex.map(go,S.IDS))
    print("DONE",round(time.time()-t),"s")
