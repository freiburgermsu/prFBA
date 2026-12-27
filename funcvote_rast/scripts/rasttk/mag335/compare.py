"""compare.py [--functions out/functions.parquet] [--out compare]: the present names of the 335 self-annotated MAGs against the local RASTtk run. Reads files only, no network, changes neither side.
  old  ~/Documents/prFBA/mag_pipeline/runs/novel_mag_db/rast_functions.tsv (protein_md5, function): RastClient, no organism name, no kmer_v1 step
  new  functions.parquet (sha256 as 32 raw bytes or as hex, function, stage, hits; null = blank), one row for every protein of proteins.tsv, or the script stops
Writes to --out: summary.json, per_genome.tsv, changed_names.tsv (every old -> new pair), kmer_v1_strings.tsv; prints the main numbers.

Terms
  blank         no name. "No match", not "function absent".
  hypothetical  exactly 'hypothetical protein', 'hypothetical' or 'uncharacterized protein' (the driver's rule, collect.py). named = the rest;
                named_uninformative counts the named strings with 'hypothetical' in them ('FIG003003: hypothetical protein'). informative = named without those:
                the paper's rule, 43.8% of the genes on the old side.
  renamed       named on both sides with another string (runs of white space count as one space). same_functions: the same set of single functions, so only
                the spelling or the order differs.
  whole, split  a string reaches a template reaction if the whole string, or (split) the whole string or one of its parts at ' / ', ' @ ' and '; ', equals the name of a
                triggering role after ModelSEEDpy's normalize_role. This is the model builder's rule: one role of a complex is enough. Only rxn reactions are counted.
  template      Archaea: ArchaeaTemplateV6; phyla Bacillota* and Actinomycetota: gram-positive V7; all others: gram-negative V7. The phylum is GTDB-Tk's.
  kmer_v1 only  genes: named by that step. strings: in this genome (or, in total, in all 335) no gene has the string from kmer_v2. reactions: not reached without them.
Genes are the present calls (genes.tsv). recalled in summary.json covers the contigs that Prodigal read with another genetic code than the genome's (genes_recalled.tsv).
Two runs of the local RASTtk differ in about 0.02% of the proteins (kmer_v1 name against blank); smaller differences mean nothing."""
import argparse,collections,hashlib,json,os,re,subprocess,sys
import numpy as np,pandas as pd,pyarrow.parquet as pq
H=os.path.dirname(os.path.abspath(__file__)); DOCS=os.path.expanduser("~/Documents"); R=DOCS+"/prFBA/mag_pipeline/runs/novel_mag_db"
sys.dont_write_bytecode=True; sys.path.insert(0,DOCS+"/prFBA-fv")
from function_strings import normalize_role,roles,split_role
TEMPLATES={"archaea":"ArchaeaTemplateV6.json","grampos":"GramPosModelTemplateV7.json","gramneg":"GramNegModelTemplateV7.json"}
HYP={"hypothetical protein","hypothetical","uncharacterized protein"}; KINDS=("blank","hypothetical","named"); STAGES=("","kmer_v2","kmer_v1")
def clean(s): return "" if s is None else re.sub(r"\s+"," ",s).strip()
def kind(s): return 0 if not s else 1 if s.lower() in HYP else 2
def role_map(path):
    """normalised role name -> template reactions it can trigger"""
    t=json.load(open(path)); nm={r["id"]:normalize_role(r["name"]) for r in t["roles"]}; m=collections.defaultdict(set)
    cx={c["id"]:[nm[x["templaterole_ref"].rsplit("/",1)[-1]] for x in c["complexroles"] if x.get("triggering",1)] for c in t["complexes"]}
    for r in t["reactions"]:
        if r["id"].startswith("rxn"):
            for c in r.get("templatecomplex_refs") or []:
                for n in cx[c.rsplit("/",1)[-1]]: m[n].add(r["id"])
    m.pop("",None); return dict(m)
def reach(s,M):
    w=M.get(normalize_role(s),frozenset()); return frozenset(w),frozenset(w).union(*(M.get(normalize_role(p),()) for p in split_role(s)))
def template_of(lineage):
    if lineage.startswith("d__Archaea"): return "archaea"
    p=(re.search("p__([^;]*)",lineage) or [None,""])[1]; return "grampos" if p.startswith("Bacillota") or p=="Actinomycetota" else "gramneg"
def read_new(path,want):
    t=pq.read_table(path); c=set(t.column_names)
    if not {"sha256","function","stage"}<=c: sys.exit(f"{path}: columns sha256, function, stage expected, found {sorted(c)}")
    k=[x.hex() if isinstance(x,bytes) else x for x in t["sha256"].to_pylist()]; f=[clean(x) for x in t["function"].to_pylist()]; s=[x or "" for x in t["stage"].to_pylist()]
    if len(set(k))!=len(k): sys.exit(f"{path}: {len(k)-len(set(k))} proteins are there twice")
    miss=want-set(k)
    if miss: sys.exit(f"{path}: {len(miss)} of {len(want)} proteins have no row (a missing row is not a blank), for example {sorted(miss)[0]}")
    odd=set(s)-set(STAGES); x=sum((not a)!=(not b) for a,b in zip(f,s))
    if odd or x: sys.exit(f"{path}: unknown stages {odd}, {x} rows with a name but no stage or the reverse")
    return {a:(b,STAGES.index(d)) for a,b,d in zip(k,f,s) if a in want},len(set(k)-want)
def main(argv=None):
    a=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter); a.add_argument("--functions",default=H+"/out/functions.parquet"); a.add_argument("--out",default=H+"/compare")
    a.add_argument("--old",default=R+"/rast_functions.tsv"); a.add_argument("--input",default=H,help="folder of genes.tsv, genes_recalled.tsv, proteins.tsv"); a.add_argument("--templates",default=DOCS+"/ModelSEEDTemplates-c12run/templates/v7.0"); a=a.parse_args(argv)
    P=pd.read_csv(a.input+"/proteins.tsv",sep="\t"); G=pd.read_csv(a.input+"/genes.tsv",sep="\t"); A=pd.read_csv(a.input+"/genes_recalled.tsv",sep="\t"); ids=P.protein_sha256.tolist(); at={h:i for i,h in enumerate(ids)}
    with open(a.old,encoding="utf8") as f:
        if next(f).split()!=["protein_md5","function"]: sys.exit(a.old+": header protein_md5, function expected")
        old=dict((l.rstrip("\n").split("\t")+[""])[:2] for l in f)
    present=(P["set"]=="present").values; gone=[m for m,p in zip(P.protein_md5,present) if p and m not in old]
    if gone: sys.exit(f"{len(gone)} proteins are not in the old table")
    new,extra=read_new(a.functions,set(ids)); voc={"":0}; add=lambda s:voc.setdefault(s,len(voc))
    O=np.array([add(clean(old.get(m,""))) for m in P.protein_md5]); N=np.array([add(new[h][0]) for h in ids]); S=np.array([new[h][1] for h in ids])
    V=list(voc); K=np.array([kind(s) for s in V]); U=np.array([k==2 and "hypothetical" in s.lower() for s,k in zip(V,K)]); keys=[frozenset(r.key for r in roles(s)) for s in V]
    man=pd.read_csv(R+"/db/manifest.tsv",sep="\t").set_index("genome_id"); cls=pd.read_csv(R+"/final/classes.tsv",sep="\t").set_index("sha256")["class"]
    RX={k:[reach(s,M) if s else (frozenset(),)*2 for s in V] for k,M in ((k,role_map(f"{a.templates}/{f}")) for k,f in TEMPLATES.items())}; HIT={k:np.array([[bool(w),bool(p)] for w,p in v]) for k,v in RX.items()}
    def rx(strings,t,j): return frozenset().union(*(RX[t][i][j] for i in strings))
    def side(v,t,pre):
        k=K[v]; u=np.unique(v[k==2]); h=HIT[t]; w,s=rx(u,t,0),rx(u,t,1)
        return {pre+"named":int((k==2).sum()),pre+"hypothetical":int((k==1).sum()),pre+"blank":int((k==0).sum()),pre+"named_uninformative":int(U[v].sum()),pre+"genes_template_whole":int(h[v,0].sum()),pre+"genes_template_split":int(h[v,1].sum()),
                pre+"strings":len(u),pre+"strings_template_whole":int(h[u,0].sum()),pre+"strings_template_split":int(h[u,1].sum()),pre+"reactions_whole":len(w),pre+"reactions_split":len(s)},w,s
    def steps(o,n):
        d=collections.Counter(zip(K[o].tolist(),K[n].tolist())); c={f"{KINDS[x]}_to_{KINDS[y]}":d[x,y] for x in range(3) for y in range(3) if x!=y}; r=np.flatnonzero((K[o]==2)&(K[n]==2)&(o!=n)); c["renamed"]=len(r); c["renamed_same_functions"]=sum(keys[o[i]]==keys[n[i]] for i in r); return c
    G["p"]=[at[h] for h in G.protein_sha256]; A["p"]=[at[h] for h in A.protein_sha256]; rows=[]; pool=collections.defaultdict(set); B=dict(tuple(A.groupby("genome"))); rec=collections.Counter(); recg={}
    for g,x in G.groupby("genome",sort=True):
        m=man.loc[g]; t=template_of(m.gtdbtk_r232); p=x.p.values; o,n,s=O[p],N[p],S[p]; A1,ow,os_=side(o,t,"old_"); B1,nw,ns=side(n,t,"new_"); v2,v1=set(n[s==1].tolist()),set(n[s==2].tolist()); only=v1-v2; base=rx(v2,t,1)
        r=dict(genome=g,**{"class":cls[m.sha256]},keep=int(m.keep),hq=int(m.hq),completeness=m.checkm2_completeness,lineage=m.gtdbtk_r232,template=t,genetic_code=int(x.genetic_code.iloc[0]),genes=len(x),**A1,**B1,**steps(o,n),reactions_gained_whole=len(nw-ow),reactions_lost_whole=len(ow-nw),reactions_gained_split=len(ns-os_),reactions_lost_split=len(os_-ns),
               kmer_v1_genes=int((s==2).sum()),kmer_v1_only_strings=len(only),kmer_v1_only_strings_template_split=int(HIT[t][list(only),1].sum()) if only else 0,kmer_v1_only_reactions_split=len(ns-base)); rows.append(r)
        for k,z in (("old_whole",ow),("old_split",os_),("new_whole",nw),("new_split",ns)): pool[k]|=z
        q=(x.code_called!=x.genetic_code).values
        if q.any():   # the contigs read with another code: present calls against the genes called again, both with the new names
            c=B[g].p.values if g in B else p[:0]; e=np.r_[N[p[~q]],N[c]]; z=rx(np.unique(e),t,1); d=dict(genes=int(q.sum()),named=int((K[n[q]]==2).sum()),genes_recalled=len(c),named_recalled=int((K[N[c]]==2).sum()),proteins_shared=len(set(p[q])&set(c)),reactions_gained=len(z-ns),reactions_lost=len(ns-z)); rec.update(d); rec["genomes"]+=1; recg[g]=d
    T=pd.DataFrame(rows); cnt=[c for c in T.columns if c not in ("genome","class","keep","hq","completeness","lineage","template","genetic_code")]
    def total(q):
        s=T[q]; n=int(s.genes.sum()); o={c:int(s[c].sum()) for c in cnt if not re.search("strings|reactions",c)}; o["genomes"]=len(s)
        for e in ("old_","new_"): o.update({e+k+"_share":round(o[e+k]/n,6) for k in KINDS}); o.update({f"{e}median_genome_{k}_share":round(float((s[e+k]/s.genes).median()),6) for k in KINDS}); f=s[e+"named"]-s[e+"named_uninformative"]; o[e+"informative_share"]=round(int(f.sum())/n,6); o[e+"median_genome_informative_share"]=round(float((f/s.genes).median()),6)
        o["median_per_genome"]={c:float(s[c].median()) for c in cnt if re.search("strings|reactions",c)}; o["mean_per_genome"]={c:round(float(s[c].mean()),2) for c in cnt if re.search("strings|reactions",c)}; return o
    groups={"all":T.genes>0,"keep":T.keep==1,"class_C":T["class"]=="C","class_B-self":T["class"]=="B-self","archaea":T.template=="archaea"}; pp=np.flatnonzero(present); o,n,s=O[pp],N[pp],S[pp]; anyhit=np.logical_or.reduce(list(HIT.values()))
    def strings(v): u=np.unique(v[K[v]==2]); return dict(distinct=len(u),template_whole=int(anyhit[u,0].sum()),template_split=int(anyhit[u,1].sum()))
    v2,v1=set(n[s==1].tolist()),set(n[s==2].tolist()); only=np.array(sorted(v1-v2),int)
    prot=dict(proteins=len(pp),**{f"old_{k}":int((K[o]==i).sum()) for i,k in enumerate(KINDS)},**{f"new_{k}":int((K[n]==i).sum()) for i,k in enumerate(KINDS)},**steps(o,n),kmer_v2_named=int(((s==1)&(K[n]==2)).sum()),kmer_v1_named=int(((s==2)&(K[n]==2)).sum()))
    sha=lambda f:hashlib.sha256(open(f,"rb").read()).hexdigest(); git=subprocess.run(["git","-C",a.templates,"rev-parse","HEAD"],capture_output=True,text=True).stdout.strip()
    out=dict(inputs={"old":[a.old,sha(a.old)],"new":[a.functions,sha(a.functions)],"templates":[a.templates,git],"rows_of_new_that_are_not_ours":extra},genes={k:total(q) for k,q in groups.items() if q.any()},distinct_proteins=prot,
             distinct_strings={"old":strings(o),"new":strings(n),"only_old":len(set(o.tolist())-set(n.tolist())-{0}),"only_new":len(set(n.tolist())-set(o.tolist())-{0}),"kmer_v1_only":dict(distinct=len(only),template_whole=int(anyhit[only,0].sum()),template_split=int(anyhit[only,1].sum()))},
             reactions_in_any_genome={k:len(v) for k,v in pool.items()}|{"gained_split":len(pool["new_split"]-pool["old_split"]),"lost_split":len(pool["old_split"]-pool["new_split"])},recalled=dict(total=dict(rec),genomes=recg))
    os.makedirs(a.out,exist_ok=True); T.to_csv(a.out+"/per_genome.tsv",sep="\t",index=False)
    g=G.p.values; D=pd.DataFrame(dict(o=O[g],n=N[g],stage=S[g],p=g,genome=G.genome.values)); same=lambda x,y:keys[x]==keys[y]
    D=D[D.o!=D.n].groupby(["o","n","stage"]).agg(genes=("p","size"),proteins=("p","nunique"),genomes=("genome","nunique")).reset_index().sort_values(["genes","o","n"],ascending=[False,True,True])
    E=pd.DataFrame(dict(old=[V[i] for i in D.o],new=[V[i] for i in D.n],stage=[STAGES[i] for i in D.stage],change=[f"{KINDS[K[x]]}_to_{KINDS[K[y]]}" if K[x]!=K[y] else "renamed_same_functions" if K[x]==2 and same(x,y) else "renamed" if K[x]==2 else "hypothetical_spelling" for x,y in zip(D.o,D.n)],genes=D.genes,proteins=D.proteins,genomes=D.genomes,old_template_split=anyhit[D.o,1].astype(int),new_template_split=anyhit[D.n,1].astype(int))); E.to_csv(a.out+"/changed_names.tsv",sep="\t",index=False)
    g=G.p.values; g=g[S[g]==2]; c=collections.Counter(N[g].tolist()); gs=pd.DataFrame(dict(n=N[G.p.values],s=S[G.p.values],genome=G.genome)).query("s==2").groupby("n").genome.nunique()
    pd.DataFrame([dict(function=V[i],genes=k,genomes=int(gs[i]),also_from_kmer_v2=int(i in v2),template_whole=int(anyhit[i,0]),template_split=int(anyhit[i,1])) for i,k in sorted(c.items(),key=lambda x:(-x[1],V[x[0]]))],columns=["function","genes","genomes","also_from_kmer_v2","template_whole","template_split"]).to_csv(a.out+"/kmer_v1_strings.tsv",sep="\t",index=False)
    json.dump(out,open(a.out+"/summary.json","w"),indent=1); x=out["genes"]["all"]; m=x["median_per_genome"]; pc=lambda v:f"{100*v:.1f}%"
    print(f"{x['genomes']} genomes, {x['genes']} genes, {len(pp)} distinct proteins\n{'':34}{'old':>12}{'new':>12}")
    for k in KINDS: print(f"{'genes '+k:34}{pc(x[f'old_{k}_share']):>12}{pc(x[f'new_{k}_share']):>12}")
    print(f"{'genes informative (paper rule)':34}{pc(x['old_informative_share']):>12}{pc(x['new_informative_share']):>12}\n{'median genome, informative':34}{pc(x['old_median_genome_informative_share']):>12}{pc(x['new_median_genome_informative_share']):>12}")
    print(f"{'median genome, named':34}{pc(x['old_median_genome_named_share']):>12}{pc(x['new_median_genome_named_share']):>12}")
    for k,l in (("strings_template_whole","median template strings, whole"),("strings_template_split","median template strings, split"),("reactions_whole","median reactions, whole"),("reactions_split","median reactions, split")): print(f"{l:34}{m['old_'+k]:>12g}{m['new_'+k]:>12g}")
    print("changes (genes):",", ".join(f"{k} {v}" for k,v in x.items() if "_to_" in k or k.startswith("renamed"))); print(f"reactions per genome, split (mean): gained {x['mean_per_genome']['reactions_gained_split']}, lost {x['mean_per_genome']['reactions_lost_split']}")
    print(f"kmer_v1: {x['kmer_v1_genes']} genes; {len(only)} of {out['distinct_strings']['new']['distinct']} distinct strings come from no other step; reactions only through it, median per genome {m['kmer_v1_only_reactions_split']:g}"); print("written to",a.out); return out
if __name__=="__main__": main()
