"""Aggregate concentration, fixed-score label vintage and circularity sensitivities."""
import json,re,math
from pathlib import Path
import numpy as np
import pandas as pd
from catboost import CatBoostClassifier,Pool
import compare_issue_01_baselines as core
from complete_issue_01_analyses import selection_weights
from extract_issues_02_03_metadata import CACHE

OUT=core.PKG/'analysis/issues_02_03';REPS=2000
COMPS=['logistic_consequence_frequency','logistic_gene_consequence_frequency']
SARC={'ACTC1','MYBPC3','MYH7','MYL2','MYL3','TNNI3','TNNT2','TPM1'}


def bands(rows,samples):
    if not rows:return dict(contrasts=0,joint_valid_replicates=0,status='no eligible contrasts')
    a=np.asarray(samples).T;point=np.array([r['difference'] for r in rows]);sd=np.nanstd(a,axis=0,ddof=1)
    valid=np.isfinite(a).all(axis=1);n=int(valid.sum())
    if n<.9*REPS:return dict(contrasts=len(rows),joint_valid_replicates=n,status='insufficient jointly valid replicates; no joint band')
    varying=sd>1e-12
    critical=float(np.quantile(np.max(np.abs((a[valid][:,varying]-point[varying])/sd[varying]),axis=1),.95)) if varying.any() else 0.
    for i,r in enumerate(rows):r.update(joint95_low=point[i]-critical*sd[i],joint95_high=point[i]+critical*sd[i])
    return dict(contrasts=len(rows),joint_valid_replicates=n,status='estimated',critical=critical)


def auc(scores,labels,weights):
    resolved=np.isin(labels,['Pathogenic','Benign'])
    if not resolved.any():return np.nan
    return core.Ranking(np.asarray(scores)[resolved],labels[resolved]=='Pathogenic').auc(np.asarray(weights)[resolved])


def concentration(f):
    records=[];concs=[]
    for budget in [500,5000]:
        selections={t:selection_weights(f.cq,budget,'high' if t=='P' else 'low') for t in ['P','B']}
        for kind,labels in [('gene',f.gene),('consequence',f.consequence),('gene_consequence',f.gene+'|'+f.consequence)]:
            rows=[]
            for group in sorted(labels.unique()):
                ix=np.flatnonzero(labels.eq(group));g=f.iloc[ix];r=dict(budget=budget,group_type=kind,group=group,n=len(g),plp=int(g.outcome.eq('P').sum()),blb=int(g.outcome.eq('B').sum()),still_vus=int(g.outcome.eq('V').sum()),other=int(g.outcome.eq('O').sum()))
                for t in ['P','B']:
                    r[t+'_selected_n']=float(selections[t][ix].sum());r[t+'_found']=float(np.dot(selections[t][ix],g.outcome.eq(t)))
                    r[t+'_within_group_null_mean']=r[t+'_selected_n']*g.outcome.eq(t).mean()
                rows.append(r)
            records.extend(rows);d=pd.DataFrame(rows)
            for t in ['P','B']:
                for order in ['selected_target_yield','queue_size']:
                    z=d.sort_values([t+'_found' if order=='selected_target_yield' else 'n','group'],ascending=[False,True])
                    for k in [1,3,5,10]:
                        head=z.head(k);total=float(d[t+'_found'].sum())
                        concs.append(dict(budget=budget,group_type=kind,target=t,ordering=order,top_k=k,groups_taken=len(head),
                            groups=';'.join(head.group),queue_n_in_groups=int(head.n.sum()),target_found=float(head[t+'_found'].sum()),
                            selected_target_total=total,share_of_selected_target=float(head[t+'_found'].sum())/total if total else np.nan))
    pd.DataFrame(records).to_csv(OUT/'group_contributions.tsv',sep='\t',index=False)
    pd.DataFrame(concs).to_csv(OUT/'concentration.tsv',sep='\t',index=False)
    source=core.OUT/'extension';manifest=json.loads((source/'MANIFEST.json').read_text())
    assert core.sha(source/'conditional_nulls.tsv')==manifest['outputs']['conditional_nulls.tsv']
    old=pd.read_csv(source/'conditional_nulls.tsv',sep='\t');assert len(old)==8
    assert np.allclose(old.holm_p_8_tests,8/5001)
    d=pd.DataFrame(records)
    for _,r in old[old.cohort.eq('historical_2020')].iterrows():
        g=d[d.budget.eq(500)&d.group_type.eq(r.conditioning)]
        assert abs(g[r.target+'_found'].sum()-r.observed)<1e-9
        assert abs(g[r.target+'_within_group_null_mean'].sum()-r.exact_null_mean)<1e-9
    return dict(original_eight_tests_verified=True,original_permutations=5000,holm_p=8/5001)


def feature_audit(tr,f):
    schema=json.loads((core.PKG/'analysis/feature_schema.json').read_text())
    ag=[c for c in schema['features'] if c.startswith('ag_')]
    extra=core.read(core.BRANCH/'data/alphagenome_features.tsv',['variant_id','primary_gene']+ag)
    tr=tr.merge(extra,on=['variant_id','primary_gene'],how='left',validate='one_to_one')
    for c in ag:
        if c.startswith('ag_available_'):tr[c]=tr[c].fillna(0).astype(int)
    for c in schema['categorical_features']:tr[c]=tr[c].astype('string').fillna('__MISSING__').astype(str)
    for c in schema['numeric_features']:tr[c]=pd.to_numeric(tr[c],errors='coerce')
    contribution=pd.read_csv(core.PKG/'tables/Table_S1_exact_feature_contributions.tsv',sep='\t').set_index('feature')
    model=CatBoostClassifier();model.load_model(core.BRANCH/'data/earlier_window_models/2020_2026_226.cbm')
    assert model.feature_names_==schema['features']
    importance=dict(zip(model.feature_names_,model.get_feature_importance(data=Pool(f[schema['features']],cat_features=schema['categorical_features']),type='PredictionValuesChange')));records=[]
    for col in schema['features']:
        direct=bool(re.search(r'clinvar|clinical_significance|(?:^|_)label(?:_|$)|outcome|review_stars|submitter|class_20',col,re.I))
        if col in ['clingen_gene_validity_status','clingen_variant_evidence_status']:risk='curated_status_indicator'
        elif contribution.loc[col,'category']=='Population frequency':risk='population_evidence_shared_with_classification'
        elif 'Conservation' in contribution.loc[col,'category']:risk='evolutionary_evidence_shared_with_classification'
        elif col.startswith('ag_'):risk='later_molecular_predictor; correlated_evidence_possible'
        elif any(t in col.lower() for t in ['hgv','transcript','accession','genename','gene_name','primary_gene']):risk='identity_or_gene_context; issue5'
        else:risk='consequence_biological_or_processing_context; not_proven_independent'
        records.append(dict(feature=col,category=contribution.loc[col,'category'],direct_label_metadata_match=direct,
            training_distinct=int(tr[col].nunique(dropna=False)),queue_distinct=int(f[col].nunique(dropna=False)),
            fixed_model_queue_prediction_value_change_importance=float(importance[col]),assessment=risk))
    d=pd.DataFrame(records);assert len(d)==226 and not d.direct_label_metadata_match.any()
    for col in ['clingen_gene_validity_status','clingen_variant_evidence_status']:
        r=d[d.feature.eq(col)].iloc[0];assert r.training_distinct==r.queue_distinct==1 and r.fixed_model_queue_prediction_value_change_importance==0
    d.to_csv(OUT/'feature_circularity_audit.tsv',sep='\t',index=False)
    return dict(direct_label_metadata_fields=0,constant_unused_clingen_status_fields=2,
        note='No direct label fields does not prove reference-label independence; frequency/consequence/evolutionary evidence can overlap adjudication.')


def metadata_strata(f,metadata):
    m=metadata[2026].set_index('variant_id').reindex(f.variant_id).reset_index()
    stars=pd.to_numeric(m.review_stars,errors='coerce');submitters=pd.to_numeric(m.number_submitters,errors='coerce')
    latest=pd.to_datetime(m.last_evaluated_max,errors='coerce');all_dated=pd.to_numeric(m.unknown_support_dates,errors='coerce').eq(0)&latest.notna()
    years=latest.dt.year
    vintage={year:metadata[year].set_index('variant_id').reindex(f.variant_id).release_class.fillna('Other').to_numpy() for year in [2022,2024,2026]}
    first=np.full(len(f),'not_binary_in_2026',dtype=object)
    final=np.isin(vintage[2026],['Pathogenic','Benign'])
    first[final]='first_observed_2026'
    first[final&np.isin(vintage[2024],['Pathogenic','Benign'])]='first_observed_2024'
    first[final&np.isin(vintage[2022],['Pathogenic','Benign'])]='first_observed_2022'
    strata={}
    for val in [0,1,2]:strata[('review_stars',str(val))]=stars.eq(val).to_numpy()
    strata[('review_stars','3_or_4')]=stars.ge(3).to_numpy();strata[('review_stars','unknown')]=stars.isna().to_numpy()
    strata[('review_sensitivity','at_least2')]=stars.ge(2).to_numpy()
    strata[('submitter_count','one')]=submitters.eq(1).to_numpy();strata[('submitter_count','multiple')]=submitters.ge(2).to_numpy()
    strata[('submitter_count','unknown_or_zero')]=~(submitters.eq(1)|submitters.ge(2)).to_numpy()
    for name,mask in [('through2019',years.le(2019)),('2020_to_2022',years.between(2020,2022)),('2023_to_2024',years.between(2023,2024)),('2025_to_2026',years.between(2025,2026))]:
        strata[('last_evaluated_bin',name)]=(all_dated&mask).to_numpy()
    strata[('last_evaluated_bin','unknown_mixed_or_out_of_range')]=~(all_dated&years.le(2026)).to_numpy()
    strata[('evaluation_cutoff','all_support_dates_known_latest_through2022')]=(all_dated&years.le(2022)).to_numpy()
    strata[('evaluation_cutoff','latest_after2022')]=years.gt(2022).to_numpy()
    strata[('evaluation_cutoff','unknown_or_partly_unknown_not_known_late')]=~((all_dated&years.le(2022))|years.gt(2022)).to_numpy()
    for name in ['first_observed_2022','first_observed_2024','first_observed_2026','not_binary_in_2026']:strata[('first_observed_binary',name)]=first==name
    strata[('sarcomeric_context','eight_genes')]=f.gene.isin(SARC).to_numpy();strata[('sarcomeric_context','other_genes')]=~f.gene.isin(SARC).to_numpy()
    strata[('archive_sensitivity','binary_by_Jan2022_and_still_binary_2026')]=final&np.isin(vintage[2022],['Pathogenic','Benign'])
    # Exact exhaustive partitions should neither lose unknowns nor double count.
    for partition in ['review_stars','submitter_count','last_evaluated_bin','evaluation_cutoff','first_observed_binary','sarcomeric_context']:
        assert np.array([mask for (part,_),mask in strata.items() if part==partition]).sum(axis=0).tolist()==[1]*len(f),partition
    return strata,vintage


def vintage_analysis(f,methods,weights,vintage):
    points=[];transitions=[];drift=[];drift_samples=[];unit=np.ones(len(f))
    for year,labels in vintage.items():
        for method,scores in methods.items():
            values=np.array([auc(scores,labels,w) for w in weights]);lo,hi=np.nanquantile(values,[.025,.975])
            points.append(dict(year=year,method=method,n=len(f),plp=int((labels=='Pathogenic').sum()),blb=int((labels=='Benign').sum()),
                still_vus=int((labels=='VUS').sum()),other=int((labels=='Other').sum()),resolved_auroc=auc(scores,labels,unit),
                ci95_low=lo,ci95_high=hi,valid_replicates=int(np.isfinite(values).sum())))
    for earlier in [2022,2024]:
        for a in ['Pathogenic','Benign','VUS','Other']:
            for b in ['Pathogenic','Benign','VUS','Other']:
                transitions.append(dict(earlier_year=earlier,later_year=2026,earlier_class=a,later_class=b,n=int(((vintage[earlier]==a)&(vintage[2026]==b)).sum())))
        common=np.isin(vintage[earlier],['Pathogenic','Benign'])&np.isin(vintage[2026],['Pathogenic','Benign'])
        for panel,mask in [('snapshot_resolved_membership',np.ones(len(f),bool)),('common_binary_resolved_identities',common)]:
            a,b=vintage[earlier][mask],vintage[2026][mask];s=methods['CardioQueue'][mask];wsub=weights[:,mask]
            point=auc(s,b,np.ones(mask.sum()))-auc(s,a,np.ones(mask.sum()))
            values=np.array([auc(s,b,w)-auc(s,a,w) for w in wsub]);lo,hi=np.nanquantile(values,[.025,.975])
            row=dict(earlier_year=earlier,later_year=2026,panel=panel,n=int(mask.sum()),earlier_binary=int(np.isin(a,['Pathogenic','Benign']).sum()),
                later_binary=int(np.isin(b,['Pathogenic','Benign']).sum()),difference=point,ci95_low=lo,ci95_high=hi,valid_replicates=int(np.isfinite(values).sum()))
            drift.append(row);drift_samples.append(values)
    audit=bands(drift,drift_samples)
    for name,rows in [('fixed_score_vintage_metrics',points),('outcome_transitions',transitions),('fixed_score_vintage_differences',drift)]:pd.DataFrame(rows).to_csv(OUT/(name+'.tsv'),sep='\t',index=False)
    return audit


def stratified_analysis(f,methods,weights,strata):
    rows=[];contrasts=[];joint=[];unit=np.ones(len(f))
    labels=f.clinvar_current_class.fillna('Other').to_numpy()
    for (partition,group),mask in strata.items():
        sub=f.loc[mask];p,b=int(sub.outcome.eq('P').sum()),int(sub.outcome.eq('B').sum());genes=sub.gene.nunique();n=len(sub)
        eligible=min(p,b)>=10 and genes>=5
        values={};point={};local_budget=math.ceil(.2*n) if n else 0
        for method,scores in methods.items():
            score=scores[mask];point[method]=auc(score,labels[mask],unit[mask])
            if eligible:values[method]=np.array([auc(score,labels[mask],w) for w in weights[:,mask]])
            lo,hi=np.nanquantile(values[method],[.025,.975]) if eligible else (np.nan,np.nan)
            row=dict(partition=partition,group=group,method=method,n=n,genes=genes,plp=p,blb=b,still_vus=int(sub.outcome.eq('V').sum()),other=int(sub.outcome.eq('O').sum()),
                inference_eligible=eligible,resolved_auroc=point[method],ci95_low=lo,ci95_high=hi,valid_replicates=int(np.isfinite(values[method]).sum()) if eligible else 0,
                local_budget=local_budget)
            for target,total in [('P',p),('B',b)]:
                count=core.Ranking(score,sub.outcome.eq(target),'high' if target=='P' else 'low').at(np.ones(n),local_budget)[0] if n else np.nan
                row[target+'_found']=count;row[target+'_recovery']=count/total if total else np.nan
            rows.append(row)
        if eligible:
            for comp in COMPS:
                dif=values['CardioQueue']-values[comp];lo,hi=np.nanquantile(dif,[.025,.975])
                row=dict(partition=partition,group=group,comparator=comp,n=n,genes=genes,plp=p,blb=b,difference=point['CardioQueue']-point[comp],
                    ci95_low=lo,ci95_high=hi,valid_replicates=int(np.isfinite(dif).sum()))
                contrasts.append(row);joint.append(dif)
    audit=bands(contrasts,joint)
    pd.DataFrame(rows).to_csv(OUT/'metadata_stratum_metrics.tsv',sep='\t',index=False)
    pd.DataFrame(contrasts).to_csv(OUT/'metadata_stratum_comparisons.tsv',sep='\t',index=False)
    return audit


def main():
    tr,f,w,_=core.load_historical();scores,training_audit=core.baseline_scores(tr,f,w)
    methods={'CardioQueue':f.cq.to_numpy(),**{c:scores[c] for c in COMPS}}
    meta_manifest=json.loads((OUT/'METADATA_MANIFEST.json').read_text())
    metadata={}
    for year in [2020,2022,2024,2026]:
        path=CACHE/f'metadata_{year}.tsv';assert core.sha(path)==meta_manifest['caches'][str(path.relative_to(core.ROOT))]
        metadata[year]=pd.read_csv(path,sep='\t')
    audit2=concentration(f);features=feature_audit(tr,f)
    codes,genes=pd.factorize(f.gene,sort=True);rng=np.random.default_rng(20261220)
    weights=np.array([np.bincount(rng.integers(len(genes),size=len(genes)),minlength=len(genes))[codes] for _ in range(REPS)],dtype=np.int16)
    strata,vintage=metadata_strata(f,metadata)
    assert np.sum(np.isin(vintage[2026],['Pathogenic','Benign']))==449
    drift_audit=vintage_analysis(f,methods,weights,vintage);print('Fixed-score vintage assessment complete',flush=True)
    strata_audit=stratified_analysis(f,methods,weights,strata);print('Metadata strata and paired intervals complete',flush=True)
    core.SOURCES.update([Path(__file__),Path(__file__).with_name('compare_issue_01_baselines.py'),Path(__file__).with_name('complete_issue_01_analyses.py'),Path(__file__).with_name('extract_issues_02_03_metadata.py'),OUT/'METADATA_MANIFEST.json',core.OUT/'extension/conditional_nulls.tsv',core.OUT/'extension/MANIFEST.json',core.PKG/'tables/Table_S1_exact_feature_contributions.tsv'])
    manifest=dict(status='exploratory sensitivity; classification circularity not eliminated',protocol_sha256=core.sha(OUT/'PROTOCOL.md'),replicates=REPS,seed=20261220,
        issue2=audit2,feature_audit=features,drift_family=drift_audit,metadata_comparator_family=strata_audit,training_audit=training_audit,
        sources={str(p.relative_to(core.ROOT)):core.sha(p) for p in sorted(core.SOURCES)},outputs={p.name:core.sha(p) for p in OUT.glob('*.tsv')})
    (OUT/'MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Issues2–3 aggregate assessment saved',flush=True)


if __name__=='__main__':main()
