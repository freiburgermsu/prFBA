import pandas as pd,re
pd.set_option('display.width',250,'display.max_columns',60)
A=pd.read_csv('added2.tsv',sep='\t');K=A[A.keep]
print('c1 30-50',((K.c1>=30)&(K.c1<50)).sum(),'cont>=10',(K.c1x>=10).sum(),'both',((K.c1<50)&(K.c1x>=10)).sum(),'range',K.c1x[K.c1x>=10].min(),K.c1x.max())
print(K[K.hq][['sample','bin','pilot','bp','comp','cont','c1','c1x','css20']].to_string())
print('HQ by checkm1 too',((K.hq)&(K.c1>=90)&(K.c1x<5)).sum(),'mbp',K.bp.sum()/1e6,'comp<60',(K.comp<60).sum(),'comp50-55',(K.comp<55).sum())
print('css20>=.44',(K.css20>=.44).sum())
