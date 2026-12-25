# wall time per stage and the calendar span of each campaign, from the 39 pipeline.json files and the step-7/8 lane
import json,glob,os,collections,pandas as pd
R=os.path.expanduser('~/Documents/prFBA/mag_pipeline/runs/salterns_all');rows=[]
for f in sorted(glob.glob(R+'/*.combined_031/pipeline.json')):
    d=json.load(open(f));s=f.split('/')[-2].split('.')[0]
    for a in d.get('attempts',[]): rows.append((s,a.get('stage'),a.get('started'),a.get('finished'),a.get('wall_s') or 0,a.get('exit'),' '.join(a.get('argv') or [])))
t=pd.DataFrame(rows,columns='s stage start end wall exit argv'.split());t=t[t.exit==0]
t['camp']=pd.cut(pd.to_datetime(t.start.str[:19],format='mixed'),pd.to_datetime(['2026-12-01','2026-12-09','2026-12-16 08:00','2026-12-17 10:00','2026-12-20 12:00','2026-12-30'],format='mixed'),labels=['1 refine+recruit','2 steps7-8 maps','3 greedy B','4 landing2 redo','5 L3 format'])
print(t.groupby(['camp','stage'],observed=True).agg(n=('s','nunique'),h=('wall',lambda v:round(v.sum()/3600,1)),first=('start','min'),last=('end','max')).to_string())
l=t[t.camp=='4 landing2 redo'];print('landing2 first',l.start.min(),'last',l.end.max())
for g in ('greedy','clearinghouse','cluster-pool','recruit','fragments'):
    x=t[(t.stage==g)];print(g,x.groupby('camp',observed=True).argv.last().str[-260:].to_dict())
print('stages recorded per run',collections.Counter(tuple(sorted(json.load(open(f)).get('stages',{}))) for f in glob.glob(R+'/*.combined_031/pipeline.json')))
import re,datetime as dt
T=lambda x:dt.datetime.strptime(x,'%Y-%m-%d %H:%M:%S');st={};tot=0;n=0
for l in open('/mnt/hot/magp_s78/lane.status'):
    m=re.match(r'\[(.{19}) CST\] (\S+): (start|rc=(\d+))',l)
    if not m: continue
    if m[3]=='start': st[m[2]]=T(m[1])
    elif m[4]=='0': h=(T(m[1])-st[m[2]]).total_seconds()/3600;tot+=h;n+=1
print('steps 7+8 maps: runs',n,'sum of run hours',round(tot,1))
tot=n=0;mode={}
for l in open('/mnt/hot/magp_greedyB/redo_L2/lane.status'):
    m=re.search(r'\] (\S+): start .*greedy=--redo (\w+)',l)
    if m: mode[m[1]]=m[2]
    m=re.search(r'rc=0 \(wall ([\d:.]+),',l)
    if m: p=[float(x) for x in m[1].split(':')];tot+=sum(v*60**i for i,v in enumerate(reversed(p)))/3600;n+=1
print('landing-2 redo: runs',n,'sum of wall h',round(tot,1),pd.Series(mode).value_counts().to_dict())
