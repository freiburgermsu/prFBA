"""Server route A3 again on the 40 pilot genomes, with each genome's real BV-BRC name instead of "pilot genome" (route A3n).
Tests whether the similarity stage, which picks its database by genus, accounts for A3's leftover blanks."""
import json, os, sys, time
from concurrent.futures import ThreadPoolExecutor
B=os.path.expanduser("~/prfba_funcvote/venue_pilot"); sys.path.insert(0,B+"/scripts"); import seed_proteins as SP
N={"annotate_null_only":1}; NM=json.load(open(B+"/local_rasttk/names.json"))
R=[{"name":"annotate_proteins_kmer_v2","kmer_v2_parameters":{}},{"name":"annotate_proteins_kmer_v1","kmer_v1_parameters":N},{"name":"annotate_proteins_phage","phage_parameters":N},{"name":"annotate_proteins_similarity","similarity_parameters":N},{"name":"annotate_null_to_hypothetical"}]
SP.ROUTES["A3n"]=R
real=SP.RPCClient
class Named(real):
    def call(self, m, a, *k, **kw):
        g=a[0]["id"]; a[0]["scientific_name"]=NM[g]["genome_name"]; a[0]["domain"]=NM[g].get("superkingdom") or "Bacteria"
        return super().call(m,a,*k,**kw)
SP.RPCClient=Named
def go(g):
    for k in range(3):
        try: SP.run(g,"A3n"); return
        except Exception as e: print(g,type(e).__name__,str(e)[:200],flush=True); time.sleep(15*(k+1))
t=time.time(); ids=[l.split("\t")[0] for l in open(B+"/inputs/sample.tsv").read().splitlines()[1:]]
with ThreadPoolExecutor(2) as ex: list(ex.map(go,ids))
print("DONE",round(time.time()-t),"s")
