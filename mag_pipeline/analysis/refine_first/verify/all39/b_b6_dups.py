"""Audit part 6: near-duplicates among the genomes kept in F1_das (own skani runs), same reference in a kept MAG, marker genes by DAS Tool, taxonomy, outliers."""
import csv, glob, json, os, subprocess
import pandas as pd
H=os.path.expanduser('~'); B=f'{H}/magp_refine_first'; PROD=f'{H}/Documents/prFBA/mag_pipeline/runs/salterns_all'; SK=f'{H}/Documents/prFBA/bin/skani'
A=pd.DataFrame(json.load(open('b1_added.json'))); rd=lambda p:pd.read_csv(p,sep='\t',low_memory=False); rows=[]; pairs=[]
for s,g in A.groupby('sample',sort=True):
    O=f"{B}/{'all39/out' if g.new.iloc[0] else 'pilot'}/{s}"; G=rd(f'{O}/eval/genomes.tsv'); G=G[G.arm=='F1_das']; add=set(g.hash); nm=dict(zip(G.hash,G.bin)); cp=dict(zip(G.hash,G.comp))
    open(f'sk/{s}.list','w').writelines(f'{O}/eval/fa/{h}.fa\n' for h in G.hash); o=f'sk/{s}.tsv'
    if not os.path.exists(o): subprocess.run(['nice','-n','10',SK,'dist','--ql',f'sk/{s}.list','--rl',f'sk/{s}.list','-t','4','--min-af','1','-s','80','-o',o],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
    k=rd(o)
    for r in k.itertuples():
        a,b=(os.path.basename(x)[:-3] for x in (r.Query_file,r.Ref_file))
        if a<b and (a in add or b in add) and r.ANI>=95: pairs.append(dict(sample=s,new=g.new.iloc[0],a=nm[a],b=nm[b],both_added=a in add and b in add,ani=r.ANI,af=max(r.Align_fraction_ref,r.Align_fraction_query),comp_a=cp[a],comp_b=cp[b]))
    # DAS Tool markers and references
    d=rd(glob.glob(f'{O}/arm/F1_das/*_DASTool_summary.tsv')[0]).set_index('bin'); C=rd(f'{O}/arm/F1/candidates.tsv'); C=C.drop_duplicates('bin').set_index('bin')
    pr=f'{PROD}/{s}.combined_031'; ps=rd(f'{pr}/final/refine_summary.tsv').set_index('mag'); keepref={}
    for m,x in ps.iterrows():
        if str(x.keep_final) in('1','True','1.0') and isinstance(x.ref_0,(str,float)) and str(x.ref_0)!='nan': keepref.setdefault(str(x.ref_0),[]).append((m,x.tier_0))
    for x in g.itertuples():
        base=x.bin if x.bin in C.index else x.bin.removesuffix('_sub'); c=C.loc[base]; rs=rd(f"{O}/run/{c['run']}/final/refine_summary.tsv").set_index('mag').loc[f'{s}__{base}']; ev=rd(f"{O}/run/{c['run']}/iter0/audit/contig_evidence.tsv"); ev=ev[ev.mag==f'{s}__{base}']; cl=ev.gunc_mag_clade.dropna(); lv=ev.gunc_level.dropna()
        z=d.loc[x.bin] if x.bin in d.index else None; ref=str(rs.ref_0); 
        rows.append(dict(sample=s,new=x.new,bin=x.bin,bp=x.bp,n=x.n_contigs,gc=x.gc,gc_sd=x.gc_sd,comp=x.comp,cont=x.cont,css=x.css,uSCG=z.unique_SCGs if z is not None else None,rSCG=z.redundant_SCGs if z is not None else None,scg=z.SCG_completeness if z is not None else None,scg_set=z.SCG_set if z is not None else None,ref=ref,tier=rs.tier_0,clade=cl.mode().iloc[0] if len(cl) else '',lvl=lv.mode().iloc[0] if len(lv) else '',same_ref_kept=';'.join(m for m,t in keepref.get(ref,[]) ) if ref!='nan' else '',same_ref_tier=';'.join(str(t) for m,t in keepref.get(ref,[])) if ref!='nan' else ''))
R=pd.DataFrame(rows); P=pd.DataFrame(pairs); R.to_csv('b6_added.tsv',sep='\t',index=False); P.to_csv('b6_pairs.tsv',sep='\t',index=False); print(len(R),len(P))
