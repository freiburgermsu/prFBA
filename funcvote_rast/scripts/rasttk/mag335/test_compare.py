"""test_compare.py: compare.py on a made-up result. The made-up pack results go through the driver's own collect.py (unchanged) first, so the way from ann/*.tsv.gz to
out/functions.parquet is tested too. Expected numbers are counted a second time with plain loops and the older census code. Everything is written to a temporary folder."""
import collections,contextlib,gzip,io,json,os,random,re,shutil,subprocess,sys,tempfile
import pandas as pd,pyarrow as pa,pyarrow.parquet as pq
H=os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode=True; sys.path.insert(0,H); HOME=os.path.expanduser("~"); sys.path.insert(0,HOME+"/prfba_funcvote/fvwf/multifunction/scripts")
import compare as C,census
R=HOME+"/Documents/prFBA/mag_pipeline/runs/novel_mag_db"; DRV=HOME+"/prfba_funcvote/scale_plan/run"; bad=[]
def ck(n,ok,note=""): print("ok  " if ok else "FAIL",n,note,flush=True); ok or bad.append(n)
def run(*a):
    with contextlib.redirect_stdout(io.StringIO()) as o: r=C.main(list(a))
    return r,o.getvalue()
def dies(*a):
    try: run(*a); return ""
    except SystemExit as e: return str(e.code)
W=tempfile.mkdtemp(prefix="mag335_test_"); rnd=random.Random(1729)
try:
    P=pd.read_csv(H+"/proteins.tsv",sep="\t"); old=dict((l.rstrip("\n").split("\t")+[""])[:2] for l in open(R+"/rast_functions.tsv")); O={h:" ".join(old.get(m,"").split()) for h,m in zip(P.protein_sha256,P.protein_md5)}
    hyp=lambda s:s.lower() in ("hypothetical protein","hypothetical","uncharacterized protein"); named=sorted({s for s in O.values() if s and not hyp(s)}); multi=[s for s in named if re.search(r" / | @ |; ",s)]
    V1=["Made-up protein A","FMN adenylyltransferase (EC 2.7.7.2) / Riboflavin kinase (EC 2.7.1.26)","Phosphoglycerate kinase (EC 2.7.2.3)","FIG000001: hypothetical protein"]+rnd.sample(named,60)+rnd.sample(multi,20); N={}
    for h,s in O.items():
        u=rnd.random()
        if not s: N[h]=(rnd.choice(V1),"kmer_v1",3) if u<.04 else ("hypothetical protein","kmer_v2",5) if u<.05 else ("","","")
        elif hyp(s): N[h]=(rnd.choice(named),"kmer_v2",9) if u<.01 else (s,"kmer_v2",7)
        else: N[h]=("","","") if u<.005 else (rnd.choice(named),"kmer_v2",8) if u<.015 else (s.replace(" ","  ",1).upper().replace("  "," "),"kmer_v2",8) if u<.02 else (s,"kmer_v2",11)
    shutil.copytree(H+"/in",W+"/in",ignore=shutil.ignore_patterns("packs","prot","*.lock")); os.makedirs(W+"/in/ann")
    for l in open(H+"/in/packs.tsv").read().splitlines()[1:]:
        p=l.split("\t")[0]; ids=[f["id"] for f in json.load(open(f"{H}/in/packs/{p}.proteins.gto.json"))["features"]]
        with gzip.open(f"{W}/in/ann/{p}.tsv.gz","wt",compresslevel=1) as f: f.writelines("\t".join([h,*map(str,N[h])])+"\n" for h in ids)
    r=subprocess.run([sys.executable,"-B",DRV+"/collect.py",W+"/in","8"],capture_output=True,text=True); ck("the driver's collect.py accepts in/ and calls it COMPLETE",r.returncode==0 and "COMPLETE: 1 genomes" in r.stdout,(r.stdout.strip().splitlines() or [r.stderr[-300:]])[-1])
    F=W+"/in/out/functions.parquet"; out,txt=run("--functions",F,"--out",W+"/cmp"); print(txt)
    # the same numbers, counted slowly
    M={k:census.role_map(k) for k in ("archaea","grampos","gramneg")}; norm=lambda s:re.sub(r"[\W_]+","",s.strip().lower()); parts=lambda s:[x for x in re.split(r"\s*;\s+|\s+[@/]\s+",s) if x.strip()]
    def rxs(strings,m,split): return {q for s in strings for t in ([s]+parts(s) if split else [s]) for q in m.get(norm(t),()) if norm(t) and q.startswith("rxn")}
    man=pd.read_csv(R+"/db/manifest.tsv",sep="\t").set_index("genome_id"); G=pd.read_csv(H+"/genes.tsv",sep="\t"); T=pd.read_csv(W+"/cmp/per_genome.tsv",sep="\t").set_index("genome"); wrong=collections.Counter(); kd=lambda s:"blank" if not s else "hypothetical" if hyp(s) else "named"; tot=collections.Counter(); chg=collections.Counter(); byg=collections.defaultdict(list)
    for g,h in zip(G.genome,G.protein_sha256): byg[g].append(h)
    for g,hs in byg.items():
        e=collections.Counter(genes=len(hs)); lin=man.gtdbtk_r232[g]; ph=lin.split(";")[1]; m=M["archaea" if lin.startswith("d__Archaea") else "grampos" if ph.startswith("p__Bacillota") or ph=="p__Actinomycetota" else "gramneg"]
        so,sn,s1,s2=set(),set(),set(),set()
        for h in hs:
            a,(b,st,_)=O[h],N[h]; ka,kb=kd(a),kd(b); e["old_"+ka]+=1; e["new_"+kb]+=1; e["kmer_v1_genes"]+=st=="kmer_v1"
            if ka!=kb: e[f"{ka}_to_{kb}"]+=1
            elif ka=="named" and a!=b: e["renamed"]+=1; e["renamed_same_functions"]+={norm(x) for x in parts(a)}=={norm(x) for x in parts(b)}
            if a!=b: chg[a,b,st]+=1
            ka=="named" and so.add(a); kb=="named" and sn.add(b); st=="kmer_v1" and s1.add(b); st=="kmer_v2" and s2.add(b)
            for pre,x in (("old_",a),("new_",b)): e[pre+"genes_template_whole"]+=bool(rxs([x],m,0)) if x else 0; e[pre+"genes_template_split"]+=bool(rxs([x],m,1)) if x else 0; e[pre+"named_uninformative"]+=("hypothetical" in x.lower()) and not hyp(x)
        for pre,q in (("old_",so),("new_",sn)): e[pre+"strings"]=len(q); e[pre+"strings_template_whole"]=sum(bool(rxs([x],m,0)) for x in q); e[pre+"strings_template_split"]=sum(bool(rxs([x],m,1)) for x in q); e[pre+"reactions_whole"]=len(rxs(q,m,0)); e[pre+"reactions_split"]=len(rxs(q,m,1))
        for k,z in (("whole",0),("split",1)): e["reactions_gained_"+k]=len(rxs(sn,m,z)-rxs(so,m,z)); e["reactions_lost_"+k]=len(rxs(so,m,z)-rxs(sn,m,z))
        e["kmer_v1_only_strings"]=len(s1-s2); e["kmer_v1_only_strings_template_split"]=sum(bool(rxs([x],m,1)) for x in s1-s2); e["kmer_v1_only_reactions_split"]=len(rxs(sn,m,1)-rxs(s2,m,1)); tot.update(e)
        for c in T.columns:
            if c not in ("class","keep","hq","completeness","lineage","template","genetic_code") and T.at[g,c]!=e[c]: wrong[c]+=1
    ck("all 335 rows of per_genome.tsv, every count",len(T)==335 and not wrong,dict(wrong)); a=out["genes"]["all"]; ck("the totals",all(a[c]==tot[c] for c in a if c in tot),f"{sum(c in tot for c in a)} counts")
    E=pd.read_csv(W+"/cmp/changed_names.tsv",sep="\t",keep_default_na=False); ck("changed_names.tsv",{(x.old,x.new,x.stage):x.genes for x in E.itertuples()}==dict(chg),f"{len(chg)} pairs")
    Z=pd.read_csv(W+"/cmp/kmer_v1_strings.tsv",sep="\t"); e=collections.Counter(N[h][0] for hs in byg.values() for h in hs if N[h][1]=="kmer_v1"); ck("kmer_v1_strings.tsv",dict(zip(Z.function,Z.genes))==dict(e),f"{len(e)} strings"); rc=out["recalled"]["total"]; A=pd.read_csv(H+"/genes_recalled.tsv",sep="\t"); ck("recalled part",rc["genes"]==int((G.code_called!=G.genetic_code).sum())==5151 and rc["genomes"]==G[G.code_called!=G.genetic_code].genome.nunique() and rc["genes_recalled"]==len(A) and rc["named_recalled"]==sum(kd(N[h][0])=="named" for h in A.protein_sha256),rc)
    ck("the old side is the paper's: 43.8% informative, 36.2% blank, median 42.3%",[round(100*a[k],1) for k in ("old_informative_share","old_blank_share","old_median_genome_informative_share")]==[43.8,36.2,42.3])
    # other forms of the table, and tables that must be refused
    t=pq.read_table(F); hexed=t.set_column(0,"sha256",pa.array([x.hex() for x in t["sha256"].to_pylist()])); w=lambda x,n:(pq.write_table(x,f"{W}/{n}.parquet"),f"{W}/{n}.parquet")[1]
    o2,_=run("--functions",w(hexed.take(list(range(len(t)-1,-1,-1))),"hex"),"--out",W+"/cmp2"); ck("hex keys in another order give the same result",{k:v for k,v in o2.items() if k!="inputs"}=={k:v for k,v in out.items() if k!="inputs"})
    ck("a missing protein stops it","no row" in dies("--functions",w(t.slice(1),"miss"),"--out",W+"/x")); ck("a protein that is there twice stops it","twice" in dies("--functions",w(pa.concat_tables([t,t.slice(0,1)]),"twice"),"--out",W+"/x")); ck("a name without a stage stops it","stage" in dies("--functions",w(t.set_column(t.column_names.index("stage"),"stage",pa.array([None]*len(t),pa.string())),"stage"),"--out",W+"/x")); ck("none of these wrote a result",not os.path.exists(W+"/x"))
    same=pa.table({"sha256":pa.array([bytes.fromhex(h) for h in O],pa.binary(32)),"function":pa.array([s or None for s in O.values()]),"stage":pa.array(["kmer_v2" if s else None for s in O.values()]),"hits":pa.array([1]*len(O))}); o3,_=run("--functions",w(same,"same"),"--out",W+"/cmp3"); z=o3["genes"]["all"]; ck("the old names as new ones: no change",not sum(v for k,v in z.items() if "_to_" in k or k.startswith("renamed")) and len(pd.read_csv(W+"/cmp3/changed_names.tsv",sep="\t"))==0 and z["mean_per_genome"]["reactions_gained_split"]==z["mean_per_genome"]["reactions_lost_split"]==0 and z["kmer_v1_genes"]==0)
finally: shutil.rmtree(W)
print("ALL OK" if not bad else f"{len(bad)} FAILED: {bad}"); sys.exit(bool(bad))
