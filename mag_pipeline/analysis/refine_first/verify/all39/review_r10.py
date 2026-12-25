import os,glob,json,pandas as pd,re
pd.set_option('display.width',250)
H=os.path.expanduser('~');B=f'{H}/magp_refine_first';A=pd.read_csv('added2.tsv',sep='\t');Q=A[(~A.pilot)&(A.bp<600000)]
for r in Q.itertuples():
    d=f'{B}/all39/out/{r.sample}';c=pd.read_csv(f'{d}/arm/F1/candidates.tsv',sep='\t');c=c[c.bin.isin([r.bin,r.bin[:-4] if r.bin.endswith('_sub') else r.bin])].iloc[0]
    fs=glob.glob(f'{d}/run/{c.run}/iter*/audit/contig_evidence.tsv');e=pd.concat([pd.read_csv(f,sep='\t',low_memory=False) for f in fs]);e=e[e.mag==f'{r.sample}__{c.bin}'].drop_duplicates('contig')
    ms=pd.concat([pd.read_csv(f,sep='\t') for f in glob.glob(f'{d}/run/{c.run}/iter0/audit/mag_summary.tsv')]);ms=ms[ms.mag==f'{r.sample}__{c.bin}'].iloc[0].to_dict()
    print(r.sample,r.bin,r.bp,'est full size kb',round(r.bp/r.comp/10),r.lineage,'keep',r.keep);print('   gunc clade',e.gunc_mag_clade.value_counts().head(1).to_dict(),'contig clades',e.groupby(e.gunc_contig_clade.astype(str)).length.sum().sort_values(ascending=False).head(5).to_dict());print('   ',{k:v for k,v in ms.items() if re.search('ref|tier|tax|ani',k)})
