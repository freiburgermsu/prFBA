import json,pandas as pd
from collections import defaultdict
pd.set_option('display.width',250,'display.max_columns',60,'display.max_rows',200)
D=pd.DataFrame(json.load(open('b1_samples.json'))); A=pd.DataFrame(json.load(open('b1_added.json'))); N=D[D.new]
print(len(D),len(N)); T=lambda c:print(c, 'all true:',bool(N[c].all()), '' if N[c].all() else N[['sample',c]][~N[c].astype(bool)].to_string())
for c in ['A_equals_ge1kb','A_same_seq','prep_run_ok','roll_is_prod','own_in_libs','depth_path_ok','Q_ids_ok','gate1','R0_equal','frozen_same']: T(c)
for c in ['A_missing_ge1kb','A_extra','depth_len_mismatch','prod_seq_bad','prod_kept_contig_twice','contig_twice_kept','added_contigs_in_kept_mag','added_contigs_missing','eval_fa_bad']+[c for c in D if c.endswith(('.dup','.notinA','.in_kept','.short'))]: print(c,'sum new',N[c].sum(),'sum pilot',D[~D.new][c].sum())
print('asm sha == production recorded sha:',(N.asm_sha_now==N.prod_asm_sha).sum(),'/29; A.fa byte-identical to the assembly:',(N.A_sha==N.asm_sha_now).sum()); print('prod sample/own lib',(N.prod_sample==N['sample']).all(),(N.own_library==N['sample']).all())
print('foreign sources',[x for x in N.prep_sources_foreign if x],'sha differ',[x for x in N.prep_sources_sha_differ if x])
seen=defaultdict(list)
for _,r in D.iterrows():
    for c in ['asm_sha_now']+[c for c in D if c.endswith('.sha')]: seen[r[c]].append((r['sample'],c))
print('files hashed',sum(map(len,seen.values())),'distinct',len(seen),'shared:',[v for v in seen.values() if len(v)>1])
print(N[['sample','asm_contigs','asm_bp','A_contigs','A_bp','libs','libs_groups','depth_cols','prod_mags','prod_kept']+[c for c in D if c.endswith('.bins')]+['added']].to_string())
print('Q coverage'); print(D[['sample','new']+[c for c in D if c.endswith('share_of_Q')]+[c for c in D if c.endswith('bins250')]].to_string())
print('added new',len(A[A.new]),'pilot',len(A[~A.new])); 
for c in ['fa_exists','fa_names_ok','fa_seq_ok','in_Q']: print(c,A[c].sum(),'of',len(A))
print('contigs in added genomes (29):',A[A.new].n_contigs.sum(),'bp',A[A.new].bp.sum())
