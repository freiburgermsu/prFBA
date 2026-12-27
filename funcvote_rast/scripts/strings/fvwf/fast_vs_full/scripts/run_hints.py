"""Genomes whose own name has no similarity database (11 of the 40): how many more genes get a name if relatives' genera are passed in close_genomes? BV-BRC's own proteins, real name, max 2 calls at once."""
import os, sys, time
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import seedcall as S
H={"82803.93":["Carnobacterium","Dolosigranulum","Enterococcus"],"1307457.3":["Kineococcus","Nakamurella","Geodermatophilus"],"1874706.3":["Methanosarcina","Methanococcoides","Methanohalophilus"],"1742973.5":["Leptospirillum","Thermodesulfovibrio","Candidatus"],
   "2026809.121":["Sulfurimonas","Arcobacter","Sulfurospirillum"],"2684409.8":["Cystobacter","Stigmatella","Myxococcus"],"1937017.56":["Treponema","Spirochaeta","Sphaerochaeta"],"1797195.3":["Rubrobacter","Conexibacter","Atopobium"],
   "2692584.3":["Prolixibacter","Anaerophaga","Marinilabilia"],"1047013.8":["Acidobacterium","Candidatus","uncultured"],"1797199.3":["Rubrobacter","Conexibacter","Atopobium"]}
def go(g):
    p=f"{S.O}/out/names/nodb+relatives/{g}.json.gz"
    if os.path.exists(p): return
    try:
        i=S.gz(f"{S.V}/inputs/{g}.proteins.json.gz"); P=[(r["patric_id"],i["seq"][r["aa_sequence_md5"]]) for r in i["rows"] if r.get("aa_sequence_md5") in i["seq"]]
        r=S.annotate(g,P,S.NM[g]["genome_name"],S.NM[g].get("superkingdom") or "Bacteria",11,close=[x+" sp." for x in H[g]]); r["variant"]="nodb+relatives"; S.save(p,r); print(time.strftime("%T"),g,S.NM[g]["genome_name"][:40],r["seconds"],"s",r["similarity_dbs"],flush=True)
    except Exception as e: print(g,"FAILED",type(e).__name__,str(e)[:300],flush=True)
if __name__=="__main__":
    with ThreadPoolExecutor(2) as ex: list(ex.map(go,H))
