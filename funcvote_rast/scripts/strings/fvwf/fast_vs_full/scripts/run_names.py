"""Task 4: the same BV-BRC proteins through the fast route under different organism names (and with close_genomes hints)."""
import os, sys, time
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import seedcall as S
# genome: (genus, species, wrong genus of the same family, other family genera that have a database)
T={"114652.24":("Streptococcus","orisratti","Lactococcus",["Lactococcus"]),"53346.255":("Enterococcus","mundtii","Vagococcus",["Vagococcus","Tetragenococcus","Melissococcus","Catellicoccus"]),
   "83456.17":("Myxococcus","virescens","Corallococcus",["Corallococcus","Stigmatella","Cystobacter"]),"3136229.3":("Collinsella","sp.","Coriobacterium",["Coriobacterium","Olsenella","Atopobium"]),
   "38284.109":("Corynebacterium","accolens","Rhodococcus",["Mycobacterium","Rhodococcus","Turicella"]),"2049040.739":("Roseburia","sp.","Blautia",["Blautia","Lachnospira","Butyrivibrio"]),
   "2707299.3":("Adlercreutzia","sp.","Eggerthella",["Eggerthella","Gordonibacter","Slackia"]),"1495066.10":("Pseudomonas","capeferrum","Azotobacter",["Azotobacter"])}
M={"397291.7":["Lachnospira","Roseburia","Blautia","Butyrivibrio","Clostridium"],"3069120.67":["Acidobacterium","Terriglobus","Granulicella"]}      # MAG-type BV-BRC names
J=[]
for g,(ge,sp,wr,fam) in T.items():
    J+=[(g,"real",S.NM[g]["genome_name"],None),(g,"gtdb_suffix",f"{ge}_A {sp}",None),(g,"placeholder","UBA1234 sp001",None),(g,"wrong_genus",f"{wr} {sp}",None),(g,"genus_alone",ge,None),
        (g,"placeholder+close_real","UBA1234 sp001",[f"{ge} {sp}"]),(g,"placeholder+close_family","UBA1234 sp001",[f"{x} sp." for x in fam]),(g,"real+close_family",S.NM[g]["genome_name"],[f"{x} sp." for x in fam]),
        (g,"uncultured",f"uncultured {ge} sp.",None)]
for g,fam in M.items():
    J+=[(g,"real",S.NM[g]["genome_name"],None),(g,"placeholder","UBA1234 sp001",None),(g,"placeholder+close_family","UBA1234 sp001",[f"{x} sp." for x in fam]),(g,"real+close_family",S.NM[g]["genome_name"],[f"{x} sp." for x in fam])]
def go(j):
    g,v,n,c=j; p=f"{S.O}/out/names/{v}/{g}.json.gz"
    if os.path.exists(p): return
    try:
        i=S.gz(f"{S.V}/inputs/{g}.proteins.json.gz"); P=[(r["patric_id"],i["seq"][r["aa_sequence_md5"]]) for r in i["rows"] if r.get("aa_sequence_md5") in i["seq"]]
        r=S.annotate(g,P,n,S.NM[g].get("superkingdom") or "Bacteria",11,close=c); r["variant"]=v; S.save(p,r); print(time.strftime("%T"),g,v,n,r["seconds"],"s",r["similarity_dbs"],flush=True)
    except Exception as e: print(g,v,"FAILED",type(e).__name__,str(e)[:300],flush=True)
if __name__=="__main__":
    if len(sys.argv)>2: J.reverse()
    t=time.time()
    with ThreadPoolExecutor(int(sys.argv[1])) as ex: list(ex.map(go,J))
    print("DONE",len(J),round(time.time()-t),"s")
