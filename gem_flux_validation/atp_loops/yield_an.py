"""Are the panel's PASSING truth models inflated too? Stored records only.
Compares genome-scale ATP (ATPM objective, after gapfill) on the 54 ATP media with the core model's
ATP on the same medium (record core_atp), and glucose growth per glucose."""
import json, collections, statistics as st, sys, os
from concurrent.futures import ThreadPoolExecutor
P='../data/panel10k/'
tr=[k for k,u in json.load(open(P+'units.json')).items() if u['truth_of']]
def rd(k):
    r=json.load(open(P+f'models/{k}.json'))['record']
    return k,dict(t=r['template'] if 'template' in r else k.split('_')[0],ok=r['sanity_gate']['pass'],gs=r['gs_atp'],core=r['core_atp'],sel=r['atp_correction']['selected_media'],g=r['growth'],yc=r['yield_check'])
with ThreadPoolExecutor(16) as ex: D=dict(ex.map(rd,tr))
json.dump(D,open('data/yield_records.json','w'))
