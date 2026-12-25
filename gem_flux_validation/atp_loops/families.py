import json, collections, gzip
R=[json.loads(l) for l in open('data/loop_census.jsonl')]
F=[('Nucleotide remade from its base and ribose-5-P (rxn00362 reversed)',lambda s:'rxn00362<' in s),
   ('NAD precursor remade from AMP (rxn02154 reversed)',lambda s:'rxn02154<' in s),
   ('Glucose-6-P antiport against proton symport (rxn05563 reversed)',lambda s:'rxn05563<' in s),
   ('Acetate reduced by PQQH2 (rxn00749 reversed)',lambda s:'rxn00749<' in s),
   ('Non-phosphorylating GAPDH reversed (rxn23850)',lambda s:'rxn23850<' in s),
   ('Ammonia oxidised by quinones (rxn13647 / rxn13648 reversed)',lambda s:'rxn13647<' in s or 'rxn13648<' in s),
   ('One-ferredoxin copy of 2-oxoglutarate synthase (rxn05939)',lambda s:'rxn05939>' in s),
   ('Sugar hydrolases reversed (trehalase, ADP-glucose, maltodextrin, uridine)',lambda s:bool(s&{'rxn00007<','rxn00697<','rxn01375<','rxn08933<','rxn08934<','rxn08935<','rxn08936<','rxn05746<','rxn00797<'})),
   ('Aspartate oxidase reversed (rxn08166)',lambda s:'rxn08166<' in s)]
C=collections.OrderedDict((f[0],0) for f in F); C['Other']=0; T=collections.defaultdict(collections.Counter); oth=collections.Counter()
for r in R:
    s={x[0][:-3]+x[1] for x in r['loop']}
    for n,f in F:
        if f(s): C[n]+=1; T[n][r['template']]+=1; break
    else: C['Other']+=1; T['Other'][r['template']]+=1; oth.update([tuple(sorted(s))])
for k,v in C.items(): print(v,'%.1f%%'%(100*v/len(R)),k,dict(T[k]))
print(oth.most_common(8)); json.dump({'families':C,'by_template':T,'n':len(R)},open('data/families.json','w'),indent=1)
# net of the dominant loop from a saved model
import cobra
r=next(x for x in R if {a[0][:-3]+a[1] for a in x['loop']}=={'rxn00239<','rxn00362<','rxn00778>','rxn01128<','rxn01648>','rxn09562>'})
m=cobra.io.model_from_dict(json.load(gzip.open(f"../data/panel10k/models/{r['unit']}.json.gz",'rt')))
net=collections.Counter()
for rid,d,x,o in r['loop']:
    rx=m.reactions.get_by_id(rid); print(rid,d,x,o,rx.name[:50],'|',rx.build_reaction_string(use_metabolite_names=True))
    for a,c in rx.metabolites.items(): net[a.name+'['+a.compartment+']']+=c*x
print('NET',{k:round(v,3) for k,v in net.items() if abs(v)>1e-6}, r['unit'])
