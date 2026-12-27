"""check_input.py: checks in/ and genes.tsv with other code than build_input.py. The reference is the genome files the pipeline built on 2026-12-08 (runs/novel_mag_db/db/genomes/*.json)."""
import csv,glob,hashlib,json,os,re,sys
import pandas as pd,pyarrow.parquet as pq
H=os.path.dirname(os.path.abspath(__file__)); R=os.path.expanduser("~/Documents/prFBA/mag_pipeline/runs/novel_mag_db"); bad=[]
def ck(name,ok,note=""): print("ok  " if ok else "FAIL",name,note,flush=True); ok or bad.append(name)
seq={}; n=0; order=True; plan=[l.split("\t") for l in open(H+"/in/packs.tsv").read().splitlines()[1:]]; last=""
ck("a file for every pack and no other",sorted(p[0] for p in plan)==sorted(os.path.basename(x).split(".")[0] for x in glob.glob(H+"/in/packs/*")))
keys=set(); head=set()
for p,k,s in plan:
    d=json.load(open(f"{H}/in/packs/{p}.proteins.gto.json")); ids=[f["id"] for f in d["features"]]; n+=len(ids); head.add((d["scientific_name"],d["domain"],d["genetic_code"],len(d["contigs"]),tuple(d)))
    if d["id"]!=p or len(ids)!=int(k) or hashlib.sha256(b"".join(map(bytes.fromhex,ids))).hexdigest()!=s: bad.append(p); print("FAIL",p)
    for f in d["features"]: keys|=set(f); seq[f["id"]]=f["protein_translation"]
    order&=ids==sorted(ids) and ids[0]>last; last=ids[-1]
ck("no protein twice",n==len(seq),n); ck("id is the sha256 of the sequence",all(hashlib.sha256(s.encode()).hexdigest()==i for i,s in seq.items()))
ck("letters: 20 amino acids and X, no stop, not empty",all(re.fullmatch("[ACDEFGHIKLMNPQRSTVWYX]+",s) for s in seq.values()),f"with X {sum('X' in s for s in seq.values())}")
ck("features hold id, type, protein_translation, location only",keys=={"id","type","protein_translation","location"}); ck("pack headers are all alike",len(head)==1,head); ck("sha256 order over all packs",order)
G=pd.read_csv(H+"/genes.tsv",sep="\t"); A=pd.read_csv(H+"/genes_recalled.tsv",sep="\t"); P=pd.read_csv(H+"/proteins.tsv",sep="\t").set_index("protein_sha256")
ck("proteins.tsv holds the same proteins",set(P.index)==set(seq)); ck("genes.tsv and genes_recalled.tsv use exactly these",set(G.protein_sha256)|set(A.protein_sha256)==set(seq))
ck("md5 in proteins.tsv",all(hashlib.md5(seq[i].encode()).hexdigest()==m for i,m in P.protein_md5.items()))
old={}
with open(R+"/rast_functions.tsv") as f: next(f); old=dict(l.rstrip("\n").split("\t") for l in f)
M=list(csv.DictReader(open(R+"/db/manifest.tsv"),delimiter="\t")); md5=P.protein_md5.to_dict(); same=fn=0; by={g:x.protein_sha256.tolist() for g,x in G.groupby("genome")}; ck("335 genomes, the manifest's",len(M)==335 and {m["genome_id"] for m in M}==set(by))
for m in M:
    g=m["genome_id"]; F=json.load(open(f"{R}/db/genomes/{g}.json"))["features"]; mine=by[g]
    same+=len(F)==len(mine) and all(f["id"]==f"{g}_{i}" and f["protein_translation"]==seq[h] for i,(f,h) in enumerate(zip(F,mine),1)); fn+=all((f["functions"] or [""])[0]==old[md5[h]] for f,h in zip(F,mine))
ck("genes equal the 335 genome files, in order",same==335,same); ck("their names equal rast_functions.tsv",fn==335,fn); print("genes",len(G),"distinct present",G.protein_sha256.nunique(),"called again",len(A),"new distinct",len(set(A.protein_sha256)-set(G.protein_sha256)),"rows of the old table outside the 335",len(set(old)-set(md5.values())))
T=dict(l.split() for l in open(R+"/gtdbtk/identify/gtdbtk.translation_table_summary.tsv")); C=G.groupby("genome").genetic_code.agg(["nunique","first"]); ck("genetic code is GTDB-Tk's",(C["nunique"]==1).all() and all(C["first"][g]==int(c) for g,c in T.items()),f"{len(T)} of 335 have a row; codes {C['first'].value_counts().to_dict()}")
names={m["mag"] for m in M}|{m["sample"] for m in M}|{"NODE_","nmag_","salterns","freiburger"}; txt=[p for p in glob.glob(H+"/in/**",recursive=True) if os.path.isfile(p)]; hit=[]
for p in txt:
    b=open(p,"rb").read(); b=b if not p.endswith("proteins.gto.json") else re.sub(rb'"protein_translation":"[A-Z]*"',b"",b); hit+=[(p,x) for x in names if x.encode() in b]
for p in glob.glob(H+"/in/*/*.parquet")+[H+"/in/jobs.parquet"]:
    t=pq.read_table(p); hit+=[(p,c) for c in t.column_names if str(t[c].type)=="string" and c!="seq" and set(t[c].unique().to_pylist())-{"pool","present"}]
ck("no sample, MAG, contig or genome name anywhere in in/",not hit,hit[:3]); print("ALL OK" if not bad else f"{len(bad)} FAILED: {bad}"); sys.exit(bool(bad))
