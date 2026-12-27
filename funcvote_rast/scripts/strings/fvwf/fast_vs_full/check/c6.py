"""What the advised name rule would do on the pilot genomes whose BV-BRC first word is not a genus, and where fast-vs-full losses fall."""
import json,os,csv,collections,re,gzip
O=os.path.expanduser("~/prfba_funcvote/fvwf/fast_vs_full"); V=os.path.expanduser("~/prfba_funcvote/venue_pilot")
DB={k.lower() for k in json.load(open(O+"/data/genus_dbs.json"))["has_db"]}
rows=list(csv.DictReader(open(O+"/out/cause_per_genome.tsv"),delimiter="\t"))
non={"uncultured","candidatus","lachnospiraceae","chloroflexi"}
a=collections.Counter()
for r in rows:
    w=r["name"].split()[0].lower(); k="nongenus word with db" if w in non else "genus db" if r["db"] else "no db"
    a[k,"genomes"]+=1
    for c in("named","A3_blank","A3n_blank"): a[k,c]+=int(r[c])
for k in("genus db","nongenus word with db","no db"): print(k,{c:a[k,c] for c in("genomes","named","A3_blank","A3n_blank")},"placeholder",round(a[k,"A3_blank"]/a[k,"named"],4),"real",round(a[k,"A3n_blank"]/a[k,"named"],4))
e=list(csv.DictReader(open(O+"/out/e2e_per_genome.tsv"),delimiter="\t"))
for r in sorted(e,key=lambda r:int(r["e2e_match_bv"])/int(r["bv_distinct"]))[:8]: print(r["genome"],r["name"][:35],round(int(r["e2e_match_bv"])/int(r["bv_distinct"]),3),"b1",round(int(r["b1_match_bv"])/int(r["bv_distinct"]),3),"named",r["bv_named"],"nomatch",r["bv_named_nomatch_e2e"],r["bv_named_nomatch_b1"],"str jac vs B1",r["set_E2Evs1_str_jac"])
