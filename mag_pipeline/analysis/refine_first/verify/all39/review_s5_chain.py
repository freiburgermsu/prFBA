import json,glob,os
R=os.path.expanduser('~/Documents/prFBA/mag_pipeline/runs/salterns_all');t=0;n=0;f=0;x=[]
for p in sorted(glob.glob(R+'/*.combined_031/clusters/work/tophits.json')):
    d=json.load(open(p));w=os.path.dirname(p);j=[q for q in glob.glob(w+'/*.json')]
    x.append(sum((json.load(open(q)).get('seconds') or 0) for q in j));n+=1
print(n,'cluster work json seconds sum h',sum(x)/3600)
print([os.path.basename(q) for q in j])
