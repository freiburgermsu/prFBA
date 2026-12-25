"""Audit part 5: every production MAG whose contigs or keep decision the self check did not reproduce; at which round and by which evidence the two runs part."""
import glob, json, os
import pandas as pd
pd.set_option('display.width',260,'display.max_columns',60,'display.max_colwidth',90)
H=os.path.expanduser('~'); O=f'{H}/magp_refine_first/all39/out'; PROD=f'{H}/Documents/prFBA/mag_pipeline/runs/salterns_all'
rd=lambda p:pd.read_csv(p,sep='\t',low_memory=False); fid=lambda p:{l[1:].split()[0].split('|')[-1] for l in open(p) if l[0]=='>'}
A=pd.DataFrame(json.load(open('b1_added.json'))); tot=0; k_=0; ks=0; ds=0
for f in sorted(glob.glob(f'{O}/*/eval/self_check.tsv')):
    t=rd(f); s=t['sample'][0]; tot+=len(t); t=t[(~t.contigs_equal)|(t.keep_production!=t.keep_here)|(t.status_production!=t.status_here)]
    ks+=len(t)>0
    for r in t.itertuples():
        k_+=1; m=f'{s}__{r.bin}'; P=f'{PROD}/{s}.combined_031'; Q=f'{O}/{s}/run/self'
        a,b=rd(f'{P}/final/removed_contigs.tsv'),rd(f'{Q}/final/removed_contigs.tsv'); a,b=a[a.mag==m],b[b.mag==m]
        oa,ob=set(a.contig)-set(b.contig),set(b.contig)-set(a.contig)
        print(f'\n### {m}: keep {r.keep_production}->{r.keep_here} status {r.status_production}->{r.status_here}; bp {r.bp_production}->{r.bp_here}; removed only in production {len(oa)}, only here {len(ob)}')
        for lab,x,o in (('prod',a,oa),('here',b,ob)):
            z=x[x.contig.isin(o)]; print(lab,z[['contig','length','iteration','decision','rule','reason']].head(6).to_string(index=False,header=False) if len(z) else '-')
        ta,tb=rd(f'{P}/final/trajectory.tsv'),rd(f'{Q}/final/trajectory.tsv'); c=[x for x in ('iteration','version','accepted','n_contigs','ref','tier','checkm2_model','checkm2_completeness','checkm2_contamination','gunc_pass','gunc_css','gate_reason','audit_status','n_flagged','n_removed') if x in ta]
        print(ta[ta.mag==m][c].to_string(index=False)); print(tb[tb.mag==m][c].to_string(index=False))
        cs=fid(f'{P}/final/bins/{m}.fa')|fid(f'{Q}/final/bins/{m}.fa'); 
        for x in A[A['sample']==s].itertuples():
            kj=json.load(open(f'{O}/{s}/arm/F1_das/kept.json'))[x.bin]['contigs'] if True else None; n=len(cs&set(kj))
            if n: print(f'   added genome {x.bin} holds {n} of this MAG\'s contigs; comp {x.comp} cont {x.cont} css {x.css}')
print('\nMAGs checked',tot,'with any difference',k_,'in samples',ks)
