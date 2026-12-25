"""Genomes for a GUNC check at block size 2.0 that the run's own check leaves out: refined candidates that fail only GUNC with a CSS of 0.45 or 0.46,
the trimmed pick that failed (R2_B_D2 cc1000_Q.cc.54_sub), and the cleaner version of the mixed genome in R2_restored_D_shore."""
import glob, json, os
import pandas as pd
O=os.path.expanduser('~/magp_refine_first/all39/out'); D=os.path.dirname(os.path.abspath(__file__)); rows=[]
for d in sorted(glob.glob(O+'/*/run/F1.*')):
    s=d.split('/')[-3]; r=os.path.basename(d); st=json.load(open(d+'/refine_state.json'))['accepted']; qs={k:pd.read_csv(f'{d}/iter{k}/qc/qc.tsv',sep='\t').set_index('mag') for k in set(st.values())}
    for m,k in st.items():
        b=m.split('__',1)[1]
        if b.startswith('ctx.') or m not in qs[k].index: continue
        q=qs[k].loc[m]; css=float(q.get('gunc_css',float('nan')))
        if q.checkm2_completeness>=50 and q.checkm2_contamination<10 and str(q.gunc_pass).lower() in('0','false','0.0') and css<=.465 or (s=='R2_restored_D_shore' and 'mx1000_Q' in r and b=='mx1000_Q.Bin.046') or (s=='R2_restored_D_shore' and b in('metabat2.bin.027','concoct.bin.011')):
            f=f'{d}/final/bins/{m}.fa'; assert os.path.exists(f); n=f'{s}__{r}__{b}'; rows.append(dict(name=n,css=css,comp=q.checkm2_completeness,cont=q.checkm2_contamination)); l=f'{D}/in/{n}.fa'; os.path.lexists(l) or os.symlink(f,l)
print(pd.DataFrame(rows).to_string())
