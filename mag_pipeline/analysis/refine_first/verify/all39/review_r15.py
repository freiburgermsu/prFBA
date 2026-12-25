import pandas as pd,json,os
pd.set_option('display.width',250,'display.max_columns',60)
A=pd.read_csv('added2.tsv',sep='\t');K=A[A.keep];R=pd.read_csv('alternatives.tsv',sep='\t').merge(K[['sample','bin','c1','c1x','hq','bp']],left_on=['s','bin'],right_on=['sample','bin'])
R=R[R.sh_alt>=.5]
h=R[(R.acomp>=90)&(R.acont<5)&~R.hq].sort_values('gain',ascending=False).drop_duplicates(['s','bin']);print('not HQ, but an HQ alternative',len(h));print(h[['s','bin','mb','comp','cont','css','c1','c1x','run','alt','amb','acomp','acont','acss','sh_chosen','sh_alt']].to_string())
q=R[(R.c1x>=10)&(R.acont<=R.cont-2)].sort_values('gain',ascending=False).drop_duplicates(['s','bin']);print('of 24 with CheckM1 cont>=10, alternative with CheckM2 cont at least 2 lower',len(q));print(q[['s','bin','mb','comp','cont','c1','c1x','run','alt','amb','acomp','acont','sh_alt']].to_string())
# alternatives overlap with other kept genomes; das score
H=os.path.expanduser('~');B=f'{H}/magp_refine_first';pil=dict(zip(A['sample'],A.pilot))
def names(p): return {l[1:].split()[0].split('|')[-1] for l in open(p) if l[0]=='>'}
for r in h.itertuples():
    d=f"{B}/pilot/{r.s}" if pil[r.s] else f'{B}/all39/out/{r.s}';k=json.load(open(f'{d}/arm/F1_das/kept.json'));Y=names(f'{d}/run/{r.run}/final/bins/{r.s}__{r.alt}.fa')
    o={b:sum(int(c.split('_length_')[1].split('_')[0]) for c in Y&set(v['contigs'])) for b,v in k.items() if Y&set(v['contigs'])}
    e=pd.read_csv(f'{d}/arm/F1_das/{r.s}_allBins.eval',sep='\t').set_index('bin');print(r.s,r.alt,o,'DAS score alt',round(e.loc[r.alt].bin_score,3) if r.alt in e.index else None,'chosen',round(e.loc[r.bin if r.bin in e.index else r.bin[:-4]].bin_score,3))
