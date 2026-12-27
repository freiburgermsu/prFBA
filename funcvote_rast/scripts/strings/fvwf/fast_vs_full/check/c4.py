# similarity source genomes, own computation; B1-only genes; names arms by own code; A4 pgfam
import gzip,json,os,collections,re,statistics as st
V=os.path.expanduser("~/prfba_funcvote/venue_pilot"); O=os.path.expanduser("~/prfba_funcvote/fvwf/fast_vs_full")
IDS=[l.split("\t")[0] for l in open(V+"/inputs/sample.tsv").read().splitlines()[1:]]
gz=lambda p: json.load(gzip.open(p)); H=lambda s: not (s or "").strip() or (s or "").strip().lower().endswith("hypothetical protein"); S=lambda s:(s or "").strip()
NM=json.load(open(V+"/local_rasttk/names.json"))
j=json.load(open(O+"/out/similarity_source_genomes.json")); tot=0; same2=0; det=[]
for g,c in j.items():
    n=sum(c.values()); tot+=n; w=NM[g]["genome_name"].split()
    k=sum(v for x,v in c.items() if x.split()[:2]==w[:2]); same2+=k
    if k: det.append((g,NM[g]["genome_name"][:45],k,n,[x for x in c if x.split()[:2]==w[:2]][:3]))
print("sources total",tot,"same first two words",same2,len(j)); [print(d) for d in det]
# hits text present in fastE2E own
t2=collections.Counter()
for g in IDS:
    E=gz(f"{O}/out/fastE2E/{g}.json.gz")
    for f in E["features"]:
        if f["src"]=="annotate_proteins_similarity" and not H(f["function"]):
            t2["n"]+=1; m=re.search(r"was found in genome (.*?) feature",f["hit"] or ""); t2["samesp"]+=bool(m) and m.group(1).split()[:2]==NM[g]["genome_name"].split()[:2] and NM[g]["genome_name"].split()[1] not in("sp.","bacterium")
print("fastE2E",t2)
# A4 pgfam
c=collections.Counter(); tm=[]
for g in IDS:
    R={r["patric_id"]:r for r in gz(f"{V}/inputs/{g}.proteins.json.gz")["rows"]}; a=gz(f"{V}/out/A4/{g}.json.gz"); tm.append(a["seconds"])
    for f in a["features"]:
        p=R[f["id"]].get("pgfam_id")
        if p: c["n"]+=1; c["same"]+=p in {x[1] for x in f.get("family_assignments") or [] if x[0]=="PGFAM"}
    B=gz(f"{V}/out/B1/{g}.json.gz"); by=collections.defaultdict(set)
    for r in R.values():
        if r.get("pgfam_id"): by[r.get("aa_sequence_md5")].add(r["pgfam_id"])
    for f in B["features"]:
        if f["type"] in("CDS","peg") and f["protein_md5"] in by: c["bn"]+=1; c["bs"]+=bool(by[f["protein_md5"]]&{x[1] for x in f.get("family_assignments") or [] if x[0]=="PGFAM"})
print("A4 pgfam",c,c["same"]/c["n"],c["bs"]/c["bn"],"A4 s median",st.median(tm))
# names
for v in sorted(os.listdir(O+"/out/names")):
    c=collections.Counter()
    for p in os.listdir(f"{O}/out/names/{v}"):
        q=gz(f"{O}/out/names/{v}/{p}"); g=q["genome_id"]; R={r["patric_id"]:r for r in gz(f"{V}/inputs/{g}.proteins.json.gz")["rows"]}; ex="x" if g in("397291.7","3069120.67") else "m"
        for f in q["features"]:
            b=R[f["id"]].get("product")
            if not H(b): c[ex,"n"]+=1; c[ex,"blank"]+=H(f["function"]); c[ex,"same"]+=S(b)==S(f["function"])
    print(v,dict(c),{e:round(c[e,"blank"]/c[e,"n"],4) for e in "mx" if c[e,"n"]})
