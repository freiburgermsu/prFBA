"""All genus names of GTDB r232 representatives, plus the first words BV-BRC genome names use: which have a similarity database on the SEED server."""
import collections, json, re, sys, os, time
from probe_genus import probe
D="/home/freiburger/Documents/gtdbtk_data/release232/taxonomy/"; G=collections.Counter(); 
for f in ("bac120_taxonomy_r232_reps.tsv","ar53_taxonomy_r232_reps.tsv"):
    for l in open(D+f):
        a,t=l.rstrip("\n").split("\t")[:2]; G[t.split(";g__")[1].split(";")[0]]+=1
strip=lambda g: re.sub(r"_[A-Z]+$","",g)
W=set(G)|{strip(g) for g in G}|{x.split("__")[1] for f in ("bac120_taxonomy_r232_reps.tsv","ar53_taxonomy_r232_reps.tsv") for l in open(D+f) for x in map(str.strip,l.rstrip("\n").split("\t")[1].split(";")[:5])}
W|={strip(w) for w in W}; W|={"uncultured","Candidatus","bacterium","archaeon","marine","Clostridiales","Lachnospiraceae","Ruminococcaceae","Firmicutes","Proteobacteria","Bacteroidetes","Actinobacteria","Chloroflexi","Acidobacteria","Planctomycetes","Verrucomicrobia","Spirochaetes","Euryarchaeota","Crenarchaeota","Thaumarchaeota","alpha","beta","gamma","delta","epsilon","unclassified","endosymbiont","secondary","candidate","Methanosarcinales","halophilic","haloarchaeon"}
W=sorted(w for w in W if w and not any(c.isspace() for c in w)); print(len(G),"genera",len(W),"words"); H={}
for i in range(0,len(W),5000):
    d,s,_=probe(W[i:i+5000]); H.update(d); print(i,len(d),s,flush=True); time.sleep(2)
json.dump({"probed":W,"has_db":H,"gtdb_r232_rep_counts":G},open(os.path.expanduser("~/prfba_funcvote/fvwf/fast_vs_full/data/genus_dbs.json"),"w"))
n=sum(G.values()); print("reps",n,"genus as is",sum(v for g,v in G.items() if g in H),"suffix stripped",sum(v for g,v in G.items() if strip(g) in H),"genera with db",len({H[w] for w in H}))
