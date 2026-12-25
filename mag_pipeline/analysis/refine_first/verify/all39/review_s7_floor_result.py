import pandas as pd,os,glob
W=os.path.expanduser('~/magp_refine_first/all39/check/report_review/floor')
b=pd.read_csv(f'{W}/bins.tsv',sep='\t');q=pd.read_csv(f'{W}/out/quality_report.tsv',sep='\t').set_index('Name')
b['alt_c2']=b.hash.map(q.Completeness);b['alt_x2']=b.hash.map(q.Contamination)
print('scored',b.alt_c2.notna().sum(),'of',len(b))
s=lambda c,x:(c>=50)&(x<50);p=lambda c,x:(c>=50)&(x<10)
b['serious_run']=s(b.run_c2,b.run_x2);b['serious_alt']=s(b.alt_c2,b.alt_x2);b['pass_run']=p(b.run_c2,b.run_x2);b['pass_alt']=p(b.alt_c2,b.alt_x2)
print(b.groupby('sample')[['serious_run','serious_alt','pass_run','pass_alt']].sum())
print(b[(b.serious_alt!=b.serious_run)|(b.pass_alt!=b.pass_run)|b.serious_alt][['sample','set','bin','alt_bp','floor_bp','run_c2','run_x2','alt_c2','alt_x2','cand_final']].to_string())
