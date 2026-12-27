"""How many genomes that need annotation have a similarity database for their genus, or for a relative's genus? (names only; data/genus_dbs.json from the server)"""
import json,os,re,collections,csv,pyarrow.parquet as pq,pyarrow.compute as pc
O=os.path.expanduser("~/prfba_funcvote/fvwf/fast_vs_full"); D="/home/freiburger/Documents/gtdbtk_data/release232/taxonomy/"; K="/home/freiburger/gtdbtk_kbase/"
DB=json.load(open(O+"/data/genus_dbs.json"))["has_db"]; strip=lambda g: re.sub(r"_[A-Z]+$","",g)
tax={}
for f in ("bac120_taxonomy_r232_reps.tsv","ar53_taxonomy_r232_reps.tsv"):
    for l in open(D+f): a,t=l.rstrip("\n").split("\t")[:2]; tax[re.sub(r"^(RS|GB)_","",a)]=[x.split("__",1)[1] if "__" in x else "" for x in t.split(";")]
by=[collections.defaultdict(set) for _ in range(7)]
for t in tax.values():
    if strip(t[5]) in DB:
        for k in range(1,5): by[k][t[k]].add(strip(t[5]))
def cls(t):
    if t[5] and t[5] in DB: return "1 genus as written"
    if t[5] and strip(t[5]) in DB: return "2 genus after dropping the suffix"
    for k,n in ((4,"3 another genus of the family"),(3,"4 another genus of the order"),(2,"5 another genus of the class"),(1,"6 another genus of the phylum")):
        if t[k] and by[k].get(t[k]): return n
    return "7 nothing in the phylum"
R={}
def add(n,T): c=collections.Counter(cls(t) for t in T); s=sum(c.values()); R[n]={"n":s,**{k:[v,round(v/s,4)] for k,v in sorted(c.items())}}
add("GTDB r232 species reps",tax.values())
t=pq.read_table("/mnt/hot/prfba_funcvote/clearinghouse_rast/per_genome.parquet",columns=["genome_id","is_r232_rep","medium_i","novel_rep_src"]); x=t.filter(pc.field("is_r232_rep") & ~pc.field("medium_i"))
ids=[re.sub(r"^(RS|GB)_","",i) for i in x["genome_id"].to_pylist()]; m=[tax[i] for i in ids if i in tax]; print("r232 reps without BV-BRC annotation",len(ids),"with lineage",len(m)); add("r232 reps BV-BRC has not annotated",m)
u=t.filter(pc.field("novel_rep_src").is_valid() & ~pc.field("medium_i")); print("novel reps without annotation",u.num_rows,collections.Counter(u["novel_rep_src"].to_pylist()))
def tk(p):
    out=[]
    for d in ("bac120","ar53"):
        q=f"{K}{p}/gtdbtk.{d}.summary.tsv"
        if os.path.exists(q):
            for r in csv.DictReader(open(q),delimiter="\t"):
                c=r["classification"]
                if "__" in c: y=[z.split("__",1)[1] for z in c.split(";")]; out.append(y+[""]*(7-len(y)))
    return out
for n,p in (("Salterns MAGs (2026 reassembly)","salterns_reassembly_2026/gtdbtk_out"),("GROW MAGs (2026 assembly)","grow_assembly_2026/gtdbtk_out")): add(n,tk(p))
json.dump(R,open(O+"/out/genus_db_coverage.json","w"),indent=1); print(json.dumps(R,indent=1)); print("genera with a database",len(set(DB.values())))
