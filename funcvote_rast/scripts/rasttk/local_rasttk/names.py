import json, os, sys
B=os.path.expanduser("~/prfba_funcvote/venue_pilot"); sys.path.insert(0, os.path.expanduser("~/prfba_funcvote/scripts")); import fetch_fv1 as F
ids=[l.split("\t")[0] for l in open(B+"/inputs/sample.tsv").read().splitlines()[1:]]
page,_,_=F.get("https://www.bv-brc.org/api/genome/?in(genome_id,("+",".join(ids+["3039388.5"])+"))&select(genome_id,genome_name,superkingdom)&limit(100)&http_accept=application/json")
json.dump({p["genome_id"]:p for p in page},open(B+"/local_rasttk/names.json","w"),indent=1); print(len(page),{p.get("superkingdom") for p in page})
