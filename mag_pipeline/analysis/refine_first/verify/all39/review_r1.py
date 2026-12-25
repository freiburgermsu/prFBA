import os,glob,json,hashlib,pandas as pd
H=os.path.expanduser('~');B=f'{H}/magp_refine_first';PR=f'{H}/Documents/prFBA/mag_pipeline/runs/salterns_all'
RES=f'{H}/Documents/prFBA-taxfold/mag_pipeline/analysis/refine_first/results'
S=sorted(os.path.basename(d).split('.')[0] for d in glob.glob(f'{PR}/*.combined_031'));assert len(S)==39
root={s:(f'{B}/pilot' if os.path.isdir(f'{B}/pilot/{s}') else f'{B}/all39/out') for s in S}
print('pilot',sum('pilot' in r for r in root.values()))
def fa(p):
    q={};n=None
    for l in open(p):
        if l[0]=='>': n=l[1:].split()[0].split('|')[-1]; assert n not in q; q[n]=[]
        else: q[n].append(l.strip().upper())
    return {a:''.join(b) for a,b in q.items()}
rows=[];prod=[];fl=[]
cm=pd.concat([pd.read_csv(f,sep='\t') for f in (f'{B}/verify/checkm1/qa.tsv',f'{B}/all39/checkm1/qa.tsv')]);assert not cm['Bin Id'].duplicated().any();cm=cm.set_index('Bin Id')
gu=pd.concat([pd.read_csv(f,sep='\t').assign(f=f) for f in glob.glob(f'{B}/gunc_check/batch*/out/GUNC*.tsv')+glob.glob(f'{B}/all39/gunc_check/batch*/out/GUNC*.tsv')]);print('gunc dup',gu.genome.duplicated().sum());gu=gu.set_index('genome')
for s in S:
    R=root[s]; d=f'{R}/{s}'; k=json.load(open(f'{d}/arm/F1_das/kept.json'))
    P=f'{PR}/{s}.combined_031'; q=pd.read_csv(f'{P}/final/refine_summary.tsv',sep='\t'); kk=q[q.keep_final==1]
    pm={}
    for r in q.itertuples():
        f=f'{P}/final/bins/{r.mag}.fa'; ok=os.path.exists(f)
        if not ok: print('no fa',r.mag); continue
        pm[r.mag]=fa(f)
    for r in q.itertuples(): prod.append(dict(sample=s,mag=r.mag,keep=r.keep_final,comp=r.checkm2_completeness_final,cont=r.checkm2_contamination_final,g=r.gunc_pass_final,c1=r.checkm1_completeness_final,c1x=r.checkm1_contamination_final,hq=r.hq_final,bp=sum(map(len,pm[r.mag].values())),bp_tab=r.bp_final))
    pk={b:v for b,v in k.items() if v['source']=='production'}; ad={b:v for b,v in k.items() if v['source']!='production'}
    # frozen: kept prod contigs identical
    a={m:frozenset(pm[m]) for m in kk.mag}; c={b:frozenset(v['contigs']) for b,v in pk.items()}
    fl.append(dict(s=s,prod=len(kk),frozen=len(pk),names_eq=set(a)==set(c),identical=sum(a.get(b)==c[b] for b in c)))
    allc=[x for v in k.values() for x in v['contigs']]; fl[-1]['dupcontigs']=len(allc)-len(set(allc))
    c2=pd.read_csv(f'{d}/score/checkm2/all.tsv',sep='\t').drop_duplicates('Name',keep='last').set_index('Name'); g5=pd.read_csv(f'{d}/score/gunc/all.tsv',sep='\t').drop_duplicates('genome',keep='last').set_index('genome') if os.path.exists(f'{d}/score/gunc/all.tsv') else None
    G=pd.read_csv(f'{d}/eval/genomes.tsv',sep='\t'); G=G[(G.arm=='F1_das')&(G.source!='production')].set_index('bin')
    seqP={}
    for m in kk.mag:
        for ct,sq in pm[m].items(): seqP[ct]=m
    failed={m:pm[m] for m in q.mag[q.keep_final!=1]}
    fl[-1]['genomes_eq_kept']=set(G.index)==set(ad)
    for b,v in ad.items():
        h=G.loc[b].hash; F=fa(f'{d}/eval/fa/{h}.fa'); assert set(F)==set(v['contigs'])
        inK=[x for x in F if x in seqP]
        ho={m:sum(len(z) for x,z in t.items() if x in F)/sum(map(len,t.values())) for m,t in failed.items()}
        n=f'{s}__{h}'; 
        ld=f"{B}/verify/checkm1/in/{n}.fa" if 'pilot' in R else f"{B}/all39/checkm1/in/{n}.fa"
        gf=os.path.dirname(os.path.dirname(gu.loc[n].f))+f'/in/{n}.fa'
        rows.append(dict(sample=s,pilot='pilot' in R,bin=b,hash=h,bp=sum(map(len,F.values())),n=len(F),comp=v['comp'],cont=v['cont'],css=v['css'],cls=G.loc[b].cls,sp=G.loc[b].species,holds_failed=max(ho.values(),default=0),holdm=max(ho,key=ho.get) if ho else '',raw_c2=c2.loc[h].Completeness if h in c2.index else None,raw_x2=c2.loc[h].Contamination if h in c2.index else None,model=c2.loc[h].Completeness_Model_Used if h in c2.index else None,g05=g5.loc[h]['pass.GUNC'] if g5 is not None and h in g5.index else None,g20=gu.loc[n]['pass.GUNC'],css20=gu.loc[n].clade_separation_score,c1=cm.loc[n].Completeness,c1x=cm.loc[n].Contamination,inkept=len(inK),same_c1=fa(ld)==F,same_g=(fa(gf)==F) if os.path.exists(gf) else None,lineage=cm.loc[n]['Marker lineage'],asm=None))
A=pd.DataFrame(rows);P=pd.DataFrame(prod);X=pd.DataFrame(fl);W=f'{B}/all39/check/report_review';A.to_csv(f'{W}/added.tsv',sep='\t',index=False);P.to_csv(f'{W}/prod.tsv',sep='\t',index=False)
print(X.to_string())
