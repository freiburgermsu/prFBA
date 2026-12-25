import pandas as pd
pd.set_option('display.width',260,'display.max_columns',40,'display.max_rows',400,'display.max_colwidth',60)
R=pd.read_csv('b6_added.tsv',sep='\t'); P=pd.DataFrame(columns=['new','both_added','af'])
for n,r in (('29',R[R.new]),('pilot',R[~R.new])):
    print('=====',n)
    x=r[r.same_ref_kept.fillna('')!='']; print('added genomes sharing the reference genome with a kept MAG of the sample:',len(x),'species tier for the added:',int((x.tier=='species').sum())); print(x[x.tier=='species'][['sample','bin','bp','comp','cont','gc','ref','same_ref_kept','same_ref_tier']].to_string())
    d=r[r.duplicated(['sample','ref'],keep=False)&r.ref.notna()&(r.tier=='species')]; print('added pairs with the same species-tier reference:',len(d)); print(d[['sample','bin','bp','comp','cont','ref']].to_string())
    print('SCG completeness (DAS Tool) quantiles',r.scg.quantile([0,.05,.25,.5,.75,1]).round(1).tolist(),'| < 30:',int((r.scg<30).sum()),'| redundant SCGs >=5',int((r.rSCG>=5).sum())); print(r.sort_values('scg').head(6)[['sample','bin','bp','n','comp','cont','uSCG','rSCG','scg','scg_set','clade','lvl']].to_string())
    print('tiers',r.tier.value_counts().to_dict())
r=R[R.new]
print(r[r.bin.isin(['cc1000_Q.cc.121','mb1500_Q.bin.62','cc1000_Q.cc.16','mb1500_Q.bin.103','mb1500_Q.bin.4','mb1500_Q.bin.11_sub','mb1500_Q.bin.25'])|(r.gc_sd>.044)|(r.bp<6e5)][['sample','bin','bp','n','gc','gc_sd','comp','cont','css','uSCG','rSCG','scg','scg_set','ref','tier','clade','lvl']].to_string())
