"""Exploratory subgroup uncertainty, frozen2024 baselines and conditional nulls."""
import json, math
from pathlib import Path
import numpy as np
import pandas as pd
import compare_issue_01_baselines as core
from compare_issue_01_baselines import Ranking,sha,digest_ids

PKG=core.PKG;OUT=PKG/'analysis/issue_01_baselines/extension'
REPS=2000;PERMS=5000
COMPS=['logistic_consequence_frequency','logistic_gene_consequence_frequency']


def load_2024():
    path=core.DATA/'datasets/modeling/ready/modeling_table_temporal_clinvar_2024.tsv'
    cols=core.ANN+core.SPLICE+['clinvar_2024_class','clinvar_current_class','temporal_source_weight']
    ann=core.read(path,cols);assert ann.variant_id.is_unique
    saved=core.read(core.DATA/'results/models/cardioqueue_temporal_clinvar_2024_in_scope_public300/primary_binary_predictions_split_temporal_2024_in_scope.tsv')
    validation=saved[saved.split_temporal_2024_in_scope.eq('validation')]
    saved=saved[saved.split_temporal_2024_in_scope.eq('train')]
    assert len(saved)==23851 and len(validation)==4210
    tr=saved[['variant_id','y_true']].merge(ann,on='variant_id',validate='one_to_one')
    assert tr.clinvar_2024_class.isin(['Benign','Pathogenic']).all()
    tr['y']=tr.clinvar_2024_class.eq('Pathogenic').astype(int)
    assert tr.y.eq(tr.y_true).all()
    tr=core.annotate(tr)
    ev=core.read(core.BRANCH/'predictions/category_ablation_v1/predictions_temporal.tsv')
    f=ev[['variant_id','score_c4_plus_context_with_ag','outcome']].merge(ann,on='variant_id',validate='one_to_one')
    assert len(f)==25481 and f.clinvar_2024_class.eq('VUS').all()
    assert not set(tr.variant_id)&set(f.variant_id)
    f['cq']=f.score_c4_plus_context_with_ag
    f['outcome']=f.clinvar_current_class.map({'Pathogenic':'P','Benign':'B','VUS':'V'}).fillna('O')
    assert f.outcome.value_counts().to_dict()=={'V':24879,'B':309,'P':146,'O':147}
    tie=np.random.default_rng(42).random(len(f));order=np.lexsort((tie,-f.cq.to_numpy()))
    assert (f.outcome.to_numpy()[order[:500]]=='P').sum()==22
    assert (f.outcome.to_numpy()[order[:5000]]=='P').sum()==95
    w=tr.temporal_source_weight.to_numpy(float);assert np.isfinite(w).all() and (w>0).all()
    return tr,core.annotate(f),w,{'validation_n':len(validation),'validation_id_sha256':digest_ids(validation.variant_id)}


def subgroup_uncertainty(f,scores):
    strata={'AF_known':f.af.notna(),'AF_unknown':f.af.isna(),'missense_SNV':f.missense_snv,
        'other_consequence_or_type':~f.missense_snv,'rare_known_AF_missense_SNV':f.missense_snv&f.af.lt(.001),
        'known_AF_at_least_0.001':f.af.ge(.001)}
    methods={'CardioQueue':f.cq.to_numpy(),**{c:scores[c] for c in COMPS}}
    codes,genes=pd.factorize(f.gene,sort=True);rng=np.random.default_rng(20261202)
    weights=np.array([np.bincount(rng.integers(len(genes),size=len(genes)),minlength=len(genes))[codes] for _ in range(REPS)],dtype=np.int16)
    rows=[];joint=[];saved=[]
    for group,mask in strata.items():
        mask=mask.to_numpy();sub=f.loc[mask];n=len(sub);k=math.ceil(.1*n);resolved=sub.outcome.isin(['P','B']).to_numpy()
        y=sub.outcome.eq('P').to_numpy();b=sub.outcome.eq('B').to_numpy();sparse=min(y.sum(),b.sum())<10
        sw=weights[:,mask];unit=np.ones(n)
        ranks={(m,t):Ranking(s[mask],sub.outcome.eq(t),'high' if t=='P' else 'low') for m,s in methods.items() for t in ['P','B']}
        for c in COMPS:
            aucq=Ranking(methods['CardioQueue'][mask][resolved],y[resolved]);aucb=Ranking(methods[c][mask][resolved],y[resolved])
            av=[]
            for w in sw:
                d=aucq.auc(w[resolved])-aucb.auc(w[resolved])
                if np.isfinite(d):av.append(d)
            lo,hi=np.quantile(av,[.025,.975]) if av else [np.nan,np.nan]
            rows.append(dict(stratum=group,comparator=c,endpoint='resolved_AUROC',n=n,plp=int(y.sum()),blb=int(b.sum()),sparse=sparse,
                budget=k,cq=aucq.auc(unit[resolved]),baseline=aucb.auc(unit[resolved]),difference=aucq.auc(unit[resolved])-aucb.auc(unit[resolved]),
                ci95_low=lo,ci95_high=hi,valid_replicates=len(av)))
            for t,target in [('P',y),('B',b)]:
                a=ranks[('CardioQueue',t)];z=ranks[(c,t)];point=a.at(unit,k)[0]-z.at(unit,k)[0]
                samples=[];rec=[]
                for w in sw:
                    size=int(w.sum());total=float(np.dot(w,target))
                    if size==0:continue
                    kk=math.ceil(.1*size);dif=a.at(w,kk)[0]-z.at(w,kk)[0]
                    samples.append(dif);rec.append(dif/total if total else np.nan)
                for endpoint,estimate,arr,qa,ba in [(t+'_found',point,np.array(samples),a.at(unit,k)[0],z.at(unit,k)[0]),
                    (t+'_recovery',point/target.sum(),np.array(rec),a.at(unit,k)[0]/target.sum(),z.at(unit,k)[0]/target.sum())]:
                    valid=np.isfinite(arr);lo,hi=np.quantile(arr[valid],[.025,.975]) if valid.any() else [np.nan,np.nan]
                    row=dict(stratum=group,comparator=c,endpoint=endpoint,n=n,plp=int(y.sum()),blb=int(b.sum()),sparse=sparse,budget=k,cq=qa,baseline=ba,
                        difference=estimate,ci95_low=lo,ci95_high=hi,valid_replicates=int(valid.sum()))
                    rows.append(row)
                    if endpoint.endswith('_recovery') and not sparse:
                        assert len(arr)==REPS
                        joint.append((arr-estimate)/np.nanstd(arr,ddof=1));saved.append((row,np.nanstd(arr,ddof=1)))
    critical=float(np.quantile(np.nanmax(np.abs(np.array(joint)),axis=0),.95))
    for row,sd in saved:row.update(joint95_low=row['difference']-critical*sd,joint95_high=row['difference']+critical*sd)
    pd.DataFrame(rows).to_csv(OUT/'subgroup_intervals.tsv',sep='\t',index=False)
    return {'replicates':REPS,'global_case_normalized_genes':len(genes),'joint_contrasts':len(joint),'joint_critical':critical}


def selection_weights(scores,k,direction):
    s=np.asarray(scores);o=np.argsort(-s if direction=='high' else s,kind='stable');threshold=s[o[k-1]]
    before=s>threshold if direction=='high' else s<threshold
    tied=s==threshold;w=before.astype(float);w[tied]=(k-before.sum())/tied.sum();assert abs(w.sum()-k)<1e-9
    return w


def conditional_null(cohort,f):
    rng=np.random.default_rng(20261203);rows=[];inventory=[]
    sel={'P':selection_weights(f.cq,500,'high'),'B':selection_weights(f.cq,500,'low')}
    targets=f.outcome.to_numpy();gene=f.gene.to_numpy();cons=f.consequence.to_numpy()
    for conditioning,labels in [('gene',gene),('gene_consequence',np.array([g+'|'+c for g,c in zip(gene,cons)]))]:
        groups=[np.flatnonzero(labels==key) for key in sorted(set(labels))]
        expected={t:sum(sel[t][ix].sum()*np.mean(targets[ix]==t) for ix in groups) for t in ['P','B']}
        observed={t:float(np.dot(sel[t],targets==t)) for t in ['P','B']};null={t:np.empty(PERMS) for t in ['P','B']}
        for rep in range(PERMS):
            shuffled=targets.copy()
            for ix in groups:shuffled[ix]=rng.permutation(targets[ix])
            for t in ['P','B']:null[t][rep]=np.dot(sel[t],shuffled==t)
        for t in ['P','B']:
            lo,hi=np.quantile(null[t],[.025,.975]);p=(1+np.sum(null[t]>=observed[t]-1e-10))/(PERMS+1)
            rows.append(dict(cohort=cohort,conditioning=conditioning,target=t,n=len(f),strata=len(groups),budget=500,observed=observed[t],
                exact_null_mean=expected[t],permutation_mean=float(null[t].mean()),null95_low=lo,null95_high=hi,
                observed_minus_null=observed[t]-expected[t],permutation_p=p,permutations=PERMS))
    for typ,col in [('gene','gene'),('consequence','consequence')]:
        for key,g in f.groupby(col):
            ix=g.index.to_numpy()
            inventory.append(dict(cohort=cohort,group_type=typ,group=key,n=len(g),plp=int(g.outcome.eq('P').sum()),blb=int(g.outcome.eq('B').sum()),
                high500_plp=float(np.dot(sel['P'][ix],g.outcome.eq('P'))),low500_blb=float(np.dot(sel['B'][ix],g.outcome.eq('B')))))
    return rows,inventory


def holm(values):
    p=np.array(values);order=np.argsort(p);out=np.empty(len(p));out[order]=np.minimum(1,np.maximum.accumulate((len(p)-np.arange(len(p)))*p[order]));return out


def main():
    OUT.mkdir(exist_ok=True);tr,f,w,_=core.load_historical();scores,_=core.baseline_scores(tr,f,w)
    subgroup_audit=subgroup_uncertainty(f,scores);print('Subgroup uncertainty complete',flush=True)
    nullrows,inventory=conditional_null('historical_2020',f);print('2020 conditional checks complete',flush=True)
    tr,q,w,extra=load_2024();scores,audit=core.baseline_scores(tr,q,w);audit.update(extra)
    cov=[];points=[];boots=[];composition=[];mask=np.ones(len(q),bool)
    # Core compare recognizes this cohort label to retain both targets/fixed budgets.
    # Restore its output labels explicitly afterwards.
    for name,s in scores.items():
        if name=='consequence_frequency':core.compare('historical_2020',q,-q.af.to_numpy(),name+'_missing_last',mask,cov,points,boots,composition,True,q.severity.to_numpy())
        else:core.compare('historical_2020',q,s,name,mask,cov,points,boots,composition)
    core.compare('historical_2020',q,-q.af.to_numpy(),'frequency_missing_last',mask,cov,points,boots,composition,True)
    for name,field,eligible in [('REVEL','revel',q.missense_snv),('AlphaMissense_direct','am_direct',q.missense_snv),('AlphaMissense_fallback','am_fallback',q.missense_snv),
        ('CADD_PHRED','cadd',mask),('SpliceAI_all_scored','spliceai',mask),('SpliceAI_splice_consequence','spliceai',q.splice_related)]:
        core.compare('historical_2020',q,q[field].to_numpy(),name,eligible,cov,points,boots,composition)
    common=q.missense_snv&q[['revel','am_direct','cadd']].notna().all(axis=1)
    for name,field in [('REVEL','revel'),('AlphaMissense','am_direct'),('CADD','cadd')]:core.compare('historical_2020',q,q[field].to_numpy(),name+'_common_missense',common,cov,points,boots,composition)
    cb=core.cardioboost(q);joined=q[['variant_id']].merge(cb,on='variant_id',how='left',validate='one_to_one')
    for name,eligible in [('CardioBoost_strict_rare',joined.score.notna()),('CardioBoost_no_training_or_HiRO',joined.score.notna()&~joined.training_match.fillna(False).astype(bool)&~joined.hiro_linked.fillna(False).astype(bool))]:
        core.compare('historical_2020',q,joined.score.to_numpy(),name,eligible,cov,points,boots,composition)
    for name,data in [('coverage_2024',cov),('metrics_2024',points),('paired_intervals_2024',boots),('consequence_coverage_2024',composition)]:
        for row in data:row['cohort']='historical_2024_original'
        pd.DataFrame(data).to_csv(OUT/(name+'.tsv'),sep='\t',index=False)
    more,inv=conditional_null('historical_2024_original',q);nullrows+=more;inventory+=inv
    adjusted=holm([r['permutation_p'] for r in nullrows])
    for row,p in zip(nullrows,adjusted):row['holm_p_8_tests']=p
    pd.DataFrame(nullrows).to_csv(OUT/'conditional_nulls.tsv',sep='\t',index=False)
    pd.DataFrame(inventory).to_csv(OUT/'gene_consequence_yields.tsv',sep='\t',index=False)
    core.SOURCES.add(Path(__file__).with_name('compare_issue_01_baselines.py'))
    d={'status':'exploratory completion analyses; frozen original2024 scores; no clinical or independent-validation claim',
        'protocol_sha256':sha(OUT/'PROTOCOL.md'),'code_sha256':sha(Path(__file__)),'subgroups':subgroup_audit,'2024_training_audit':audit,
        'sources':{str(p.relative_to(core.ROOT)):sha(p) for p in sorted(core.SOURCES)},'outputs':{p.name:sha(p) for p in OUT.glob('*.tsv')}}
    (OUT/'MANIFEST.json').write_text(json.dumps(d,indent=2)+'\n');print('Completion analyses saved',flush=True)


if __name__=='__main__':main()
