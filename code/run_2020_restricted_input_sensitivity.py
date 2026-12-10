#!/usr/bin/env python3
"""Single prespecified conservative refit of the 2020-label historical model."""
from pathlib import Path
import argparse
import json
import time
from collections import Counter
import numpy as np
import pandas as pd
from catboost import CatBoostClassifier, Pool
from sklearn.model_selection import train_test_split
from sklearn.metrics import roc_auc_score, average_precision_score, confusion_matrix
from fit_earlier_windows import digest

ROOT=Path(__file__).resolve().parents[2]
P=ROOT/'main_cardioqueue';A=P/'analysis';T=P/'tables';F=P/'figures'
TABLE=ROOT/'data_and_results/datasets/modeling/ready/modeling_table_temporal_clinvar_2024.tsv'
LABELS=ROOT/'data_and_results/alphagenome branch/data/earlier_window_labels.tsv'
AG=ROOT/'data_and_results/alphagenome branch/data/alphagenome_features.tsv'
SCHEMA=A/'feature_schema.json'
LOCAL=ROOT/'data_and_results/alphagenome branch/data/earlier_window_models'
BASE=LOCAL/'2020_2026_226.cbm'
MODEL=LOCAL/'2020_2026_restricted42_20261115.cbm'
SEED=20260702

def exclusion(c):
    l=c.lower()
    if 'hgv' in l:return 'HGVS allele annotation strings'
    if l.startswith('gnomad') or 'gnomad' in l or 'popmax' in l:return 'Later population-resource observations and availability'
    if l.startswith('uniprot_') or l.startswith('protein_feature_') or 'interpro' in l:return 'Later curated protein/resource context'
    if l.startswith('clingen_') or l=='gene_panel_decisions':return 'Later gene/variant curation or panel metadata'
    if c in ['primary_gene','dbnsfp_genename','dbnsfp_gene_name_raw','vep_symbol','vep_gene_id','vep_feature'] or 'transcript' in l or 'accession' in l or 'uniprot_acc' in l:return 'Gene/transcript/protein identifiers or counts'
    if 'position' in l or l=='dbnsfp_aapos' or l=='vep_codons':return 'Positional or codon allele proxies'
    if 'mane' in l or l=='vep_canonical':return 'Later transcript-selection metadata'
    if 'status' in l or 'missing' in l:return 'Annotation processing and availability metadata'
    if l in ['genome_build','modeling_scope','primary_model_inclusion']:return 'Administrative cohort metadata'
    return ''

def plan():
    schema=json.loads(SCHEMA.read_text())
    audit=[{'feature':c,'action':'remove' if exclusion(c) else 'retain',
            'reason':exclusion(c) or ('Retain complete AlphaGenome block, including availability' if c.startswith('ag_') else 'Generic consequence, amino-acid substitution or conservation')} for c in schema['features']]
    kept=[r['feature'] for r in audit if r['action']=='retain']
    assert len(kept)==42 and sum(c.startswith('ag_') for c in kept)==16
    pd.DataFrame(audit).to_csv(T/'Table_S26_restricted_input_audit.tsv',sep='\t',index=False)
    settings={'iterations':1500,'learning_rate':.035,'depth':6,'l2_leaf_reg':6,
        'loss_function':'Logloss','eval_metric':'PRAUC','random_seed':SEED,
        'od_type':'Iter','od_wait':80,'thread_count':4,'allow_writing_files':False,'verbose':False}
    protocol={'date':'2026-11-15','status':'Feature set fixed before restricted-model outcome evaluation',
        'design':'One joint removal sensitivity, no feature search and no outcome-tuned score cutoff',
        'features':kept,'removed_n':184,'retained_n':42,'settings':settings,
        'primary_endpoints':['later P/LP in first 500 high-score ranks','later B/LB in first 500 low-score ranks'],
        'comparison':'Same 2020 binary train/validation partitions and complete eligible 7699 baseline VUS as frozen 226 historical fit; equal observation weights and same early-stopping rule',
        'limits':'Joint removal cannot identify effects of individual fields. Later-generated conservation, consequence and AlphaGenome predictions remain; numeric patterns and AG availability can convey annotation availability. This is not a 2020-frozen model.',
        'paired_bootstrap':'5000 resamples of primary genes, fixed scores, same resampled gene multiplicities and tie order for both fits; differences are restricted minus 226, descriptive conditional intervals; no model refitting inside bootstrap'}
    (A/'restricted_input_sensitivity_protocol_20261115.json').write_text(json.dumps(protocol,indent=2)+'\n')
    print('Frozen input audit:',len(kept),'retained;184 removed',flush=True)
    return schema,kept,settings

def fit():
    schema,kept,settings=plan()
    frozen=json.loads((A/'earlier_window_exploratory_manifest.json').read_text())
    for path in (TABLE,LABELS,AG,SCHEMA):
        assert digest(path)==frozen['inputs'][str(path.relative_to(ROOT))]
    assert digest(BASE)==next(r['model_sha256'] for r in frozen['models'] if r['window']=='2020-2026' and r['model']=='CardioQueue 226')
    features=schema['features'];nonag=[c for c in features if not c.startswith('ag_')];agcols=[c for c in features if c.startswith('ag_')]
    needed=set(nonag)|{'variant_id','primary_gene','primary_model_inclusion','clinvar_current_class'}
    frame=pd.read_csv(TABLE,sep='\t',usecols=lambda c:c in needed,low_memory=False)
    frame=frame.merge(pd.read_csv(LABELS,sep='\t'),on='variant_id',validate='one_to_one')
    frame=frame.merge(pd.read_csv(AG,sep='\t',usecols=['variant_id','primary_gene']+agcols),on=['variant_id','primary_gene'],how='left',validate='one_to_one')
    for c in agcols:
        if c.startswith('ag_available_'):frame[c]=frame[c].fillna(0).astype(int)
    for c in schema['categorical_features']:frame[c]=frame[c].astype('string').fillna('__MISSING__').astype(str)
    for c in schema['numeric_features']:frame[c]=pd.to_numeric(frame[c],errors='coerce')
    binary=frame.primary_model_inclusion.eq('include')&frame.class_2020.isin(['Benign','Pathogenic'])
    queue=frame.primary_model_inclusion.eq('include')&frame.class_2020.eq('VUS')
    y=frame.loc[binary,'class_2020'].eq('Pathogenic').astype(int)
    train,val=train_test_split(frame.index[binary],test_size=.15,random_state=SEED,stratify=y)
    assert (len(train),len(val),int(queue.sum()))==(9559,1688,7699)
    assert not (set(train)|set(val)) & set(frame.index[queue])
    cats=[c for c in schema['categorical_features'] if c in kept]
    start=time.monotonic()
    print('Fitting one restricted model on 9559 train / 1688 validation; no VUS or 2026 labels in fitting',flush=True)
    model=CatBoostClassifier(**settings)
    model.fit(Pool(frame.loc[train,kept],y.loc[train],cat_features=cats),
              eval_set=Pool(frame.loc[val,kept],y.loc[val],cat_features=cats),use_best_model=True)
    model.save_model(MODEL)
    print('Fit complete; best iteration',model.get_best_iteration(),flush=True)
    q=frame.loc[queue].copy().reset_index(drop=True)
    base=CatBoostClassifier();base.load_model(BASE)
    scores={'CardioQueue 226':base.predict_proba(Pool(q[features],cat_features=schema['categorical_features']))[:,1],
            'Restricted 42':model.predict_proba(Pool(q[kept],cat_features=cats))[:,1]}
    outcome=q.clinvar_current_class.map({'Pathogenic':'later_plp','Benign':'later_blb','VUS':'still_vus'}).fillna('other_or_unavailable').to_numpy()
    assert Counter(outcome)=={'later_plp':170,'later_blb':279,'still_vus':6934,'other_or_unavailable':316}
    tie=np.random.default_rng(42).random(len(q));orders={};rows=[];metrics=[]
    for name,score in scores.items():
        for direction,order,target in [('high',np.lexsort((tie,-score)),'later_plp'),('low',np.lexsort((tie,score)),'later_blb')]:
            orders[(name,direction)]=order
            for k in (100,500,1000,2500,5000):
                for category,total in Counter(outcome).items():
                    count=int(np.sum(outcome[order[:k]]==category))
                    rows.append({'model':name,'direction':direction,'budget':k,'queue_n':len(q),'outcome':category,
                        'outcome_total':total,'found':count,'recovery_pct':100*count/total,'selected_pct':100*count/k})
        mask=np.isin(outcome,['later_plp','later_blb']);truth=outcome[mask]=='later_plp';p=score[mask]
        tn,fp,fn,tp=map(int,confusion_matrix(truth,p>=.5,labels=[False,True]).ravel())
        metrics.append({'model':name,'threshold':.5,'n':449,'tp':tp,'fn':fn,'fp':fp,'tn':tn,
            'sensitivity':tp/170,'specificity':tn/279,'auroc':roc_auc_score(truth,p),'auprc':average_precision_score(truth,p)})
    result=pd.DataFrame(rows)
    assert int(result[(result.model=='CardioQueue 226')&result.direction.eq('high')&result.budget.eq(500)&result.outcome.eq('later_plp')].found.iloc[0])==62
    assert int(result[(result.model=='CardioQueue 226')&result.direction.eq('low')&result.budget.eq(500)&result.outcome.eq('later_blb')].found.iloc[0])==177
    assert metrics[0]['tp']==168 and metrics[0]['tn']==247
    result.to_csv(T/'Table_S27_restricted_input_queue_recovery.tsv',sep='\t',index=False)
    pd.DataFrame(metrics).to_csv(T/'Table_S29_restricted_input_resolved_test.tsv',sep='\t',index=False)
    genes,codes=np.unique(q.primary_gene.to_numpy(),return_inverse=True)
    rng=np.random.default_rng(20261115);diffs={'later_plp':[],'later_blb':[]}
    for _ in range(5000):
        multiplicity=np.bincount(rng.integers(len(genes),size=len(genes)),minlength=len(genes))
        for target,direction in [('later_plp','high'),('later_blb','low')]:
            counts=[]
            for name in scores:
                order=orders[(name,direction)]
                outcomes=np.repeat(outcome[order]==target,multiplicity[codes[order]])
                assert len(outcomes)>=500
                counts.append(int(outcomes[:500].sum()))
            diffs[target].append(counts[1]-counts[0])
    intervals=[]
    for target,direction in [('later_plp','high'),('later_blb','low')]:
        observed=[]
        for name in scores:
            observed.append(int(np.sum(outcome[orders[(name,direction)][:500]]==target)))
        intervals.append({'outcome':target,'direction':direction,'budget':500,
            'baseline_found':observed[0],'restricted_found':observed[1],
            'difference_restricted_minus_baseline':observed[1]-observed[0],
            'gene_bootstrap_95_low':float(np.quantile(diffs[target],.025)),
            'gene_bootstrap_95_high':float(np.quantile(diffs[target],.975)),
            'replicates':5000,'genes':len(genes)})
    pd.DataFrame(intervals).to_csv(T/'Table_S28_restricted_input_paired_differences.tsv',sep='\t',index=False)
    manifest={'date':'2026-11-15','protocol':str((A/'restricted_input_sensitivity_protocol_20261115.json').relative_to(ROOT)),
        'source_input_hashes_verified':True,'baseline_model_sha256':digest(BASE),'restricted_model_sha256':digest(MODEL),
        'train_n':len(train),'validation_n':len(val),'queue_n':len(q),'retained_features':kept,
        'best_iteration':model.get_best_iteration(),'elapsed_seconds':time.monotonic()-start,
        'train_id_digest':__import__('hashlib').sha256('\n'.join(frame.loc[train,'variant_id']).encode()).hexdigest(),
        'validation_id_digest':__import__('hashlib').sha256('\n'.join(frame.loc[val,'variant_id']).encode()).hexdigest(),
        'outcome_totals':dict(Counter(outcome)),'first500':intervals}
    (A/'restricted_input_sensitivity_manifest_20261115.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(pd.DataFrame(intervals).to_string(index=False),flush=True)
    print(pd.DataFrame(metrics).to_string(index=False),flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--fit',action='store_true');args=parser.parse_args()
    if args.fit:fit()
    else:plan()
