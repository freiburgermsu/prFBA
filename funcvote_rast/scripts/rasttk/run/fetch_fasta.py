"""fetch_fasta.py RUN [ACCESSION ...]: download the genomes of RUN/jobs.parquet that are not in KBDL from NCBI, one at a time, into RUN/local_fasta/<genome_id>.fna.
First asks NCBI in one request which of them exist in exactly this version. A file is kept only if its accession.version and its length (the worklist's bp) are right.
Files that are there already are skipped: run it again to resume. With accessions only those are fetched. Only public GCA/GCF accessions are sent."""
import sys,os,io,re,time,json,zipfile,urllib.request,pandas as pd
API="https://api.ncbi.nlm.nih.gov/datasets/v2/genome/"; RUN=os.path.abspath(sys.argv[1])
def ask(url,data=None):
    q=urllib.request.Request(API+url,data=json.dumps(data).encode() if data else None,headers={"Content-Type":"application/json"} if data else {})
    for wait in (10,30,90,0):
        try: return urllib.request.urlopen(q,timeout=300).read()
        except OSError:
            if not wait: raise
            time.sleep(wait)
J=pd.read_parquet(RUN+"/jobs.parquet"); J=J[J.archive_oid=="local_fasta"]; bp=dict(zip(J.genome_id,J.expect_bp)); want=sorted(bp); get=sys.argv[2:] or want
if not want or set(get)-set(bp): sys.exit("not on the list of genomes without a KBDL sequence (was jobs.py run with --in-kbdl-only?): "+" ".join(set(get)-set(bp)))
assert all(re.fullmatch(r"GC[AF]_\d{9}\.\d+",g) for g in want)
info={r["accession"]:r for r in json.loads(ask("dataset_report",dict(accessions=want,page_size=1000))).get("reports",[])}; gone=[g for g in want if g not in info]
print("genomes",len(want),"| at NCBI in this version",len(want)-len(gone),"| status",pd.Series([r["assembly_info"].get("assembly_status","?") for r in info.values()]).value_counts().to_dict(),"| length as in the worklist",sum(int(info[g]["assembly_stats"]["total_sequence_length"])==bp[g] for g in want if g in info),"| not there:",*(gone or ["none"]),flush=True)
os.makedirs(RUN+"/local_fasta",exist_ok=True); bad=[]
for g in get:
    f=f"{RUN}/local_fasta/{g}.fna"
    if os.path.exists(f): continue
    if g in gone: bad.append(g); continue
    z=zipfile.ZipFile(io.BytesIO(ask(f"accession/{g}/download?include_annotation_type=GENOME_FASTA"))); n=[x for x in z.namelist() if x.startswith(f"ncbi_dataset/data/{g}/") and x.endswith(".fna")]
    s=b"".join(z.read(x) for x in n); k=sum(len(l.strip()) for l in s.split(b"\n") if l[:1]!=b">")
    if len(n)!=1 or k!=bp[g]: bad.append(g); print("NOT KEPT",g,n,k,"bp, expected",bp[g],flush=True); continue
    with open(f+".tmp","wb") as o: o.write(s)
    os.rename(f+".tmp",f); print(g,n[0].split("/")[-1],k,"bp",flush=True); time.sleep(1)
print("DONE",len(get)-len(bad),"of",len(get),"files; without a good file:",*(bad or ["none"])); sys.exit(1 if bad else 0)
