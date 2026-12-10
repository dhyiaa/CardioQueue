"""Secondary fixed 0.1/0.9 abstention analysis of frozen 2020 historical fits.

Only aggregate results are written. The middle score interval is defer, not VUS.
"""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
from catboost import CatBoostClassifier,Pool
from sklearn.metrics import roc_auc_score,average_precision_score

ROOT=Path(__file__).resolve().parents[2]
PACKAGE=ROOT/'main_cardioqueue'
OUT=PACKAGE/'analysis/secondary_abstention_20261115'
CATEGORIES=['later_plp','later_blb','still_vus','other_or_unavailable']

def sha(path):
 h=hashlib.sha256()
 with path.open('rb') as stream:
  for chunk in iter(lambda:stream.read(8*1024*1024),b''):h.update(chunk)
 return h.hexdigest()

def ratio(a,b):return a/b if b else None

def main():
 protocol=json.loads((OUT/'protocol.json').read_text())
 assert protocol['refit'] is False
 assert protocol['score_groups']=={'high':'score > 0.9','deferred':'0.1 <= score <= 0.9','low':'score < 0.1'}
 prior=json.loads((PACKAGE/'analysis/full_queue_score_sides_manifest_20261115.json').read_text())
 schema_path=PACKAGE/'analysis/feature_schema.json';schema=json.loads(schema_path.read_text());cols=schema['features']
 source=ROOT/'data_and_results/datasets/modeling/ready/modeling_table_temporal_clinvar_2024.tsv'
 labels_path=ROOT/'data_and_results/alphagenome branch/data/earlier_window_labels.tsv'
 ag_path=ROOT/'data_and_results/alphagenome branch/data/alphagenome_features.tsv'
 for path,key in [(schema_path,'schema_sha256'),(source,'source_sha256'),(labels_path,'labels_sha256'),(ag_path,'alphagenome_sha256')]:
  assert sha(path)==prior[key],f'Frozen input changed: {path.name}'
 nonag=[x for x in cols if not x.startswith('ag_')];ag=[x for x in cols if x.startswith('ag_')]
 needed=set(nonag)|{'variant_id','primary_gene','primary_model_inclusion','clinvar_current_class'}
 frame=pd.read_csv(source,sep='\t',usecols=lambda x:x in needed,low_memory=False)
 labels=pd.read_csv(labels_path,sep='\t',usecols=['variant_id','class_2020'])
 frame=frame.merge(labels,on='variant_id',validate='one_to_one')
 frame=frame[frame.primary_model_inclusion.eq('include')&frame.class_2020.eq('VUS')].copy().reset_index(drop=True)
 extras=pd.read_csv(ag_path,sep='\t',usecols=['variant_id','primary_gene']+ag)
 frame=frame.merge(extras,on=['variant_id','primary_gene'],how='left',validate='one_to_one')
 assert len(frame)==7699 and frame.variant_id.is_unique
 for col in ag:
  if col.startswith('ag_available_'):frame[col]=frame[col].fillna(0).astype(int)
 for col in schema['categorical_features']:frame[col]=frame[col].astype('string').fillna('__MISSING__').astype(str)
 for col in schema['numeric_features']:frame[col]=pd.to_numeric(frame[col],errors='coerce')
 outcome=frame.clinvar_current_class.map({'Pathogenic':'later_plp','Benign':'later_blb','VUS':'still_vus'}).fillna('other_or_unavailable').to_numpy()
 totals={c:int(np.sum(outcome==c)) for c in CATEGORIES};assert list(totals.values())==[170,279,6934,316]
 known=np.isin(outcome,['later_plp','later_blb']);assert known.sum()==449
 baseline=pd.read_csv(PACKAGE/'tables/Table_S30_full_queue_score_sides.tsv',sep='\t')
 cross=[];metrics=[];boundaries=[];models={}
 for name,suffix,features in [('CardioQueue 226','226',cols),('No-AlphaGenome 210','210',nonag)]:
  model_path=ROOT/f'data_and_results/alphagenome branch/data/earlier_window_models/2020_2026_{suffix}.cbm'
  assert sha(model_path)==prior['models'][name]
  model=CatBoostClassifier();model.load_model(model_path)
  scores=model.predict_proba(Pool(frame[features],cat_features=[c for c in schema['categorical_features'] if c in features]))[:,1]
  assert np.isfinite(scores).all() and np.all((scores>=0)&(scores<=1))
  models[name]={'model_sha256':sha(model_path),'score_vector_sha256':hashlib.sha256(scores.tobytes()).hexdigest()}
  for value in [.1,.5,.9]:boundaries.append({'model':name,'boundary':value,'records_exactly_equal':int(np.sum(scores==value))})
  policies=[('existing_0.5',np.where(scores>=.5,'high','low')),
            ('fixed_0.1_0.9_abstention',np.where(scores>.9,'high',np.where(scores<.1,'low','deferred')))]
  for policy,group in policies:
   assert np.isin(group,['high','low','deferred']).all()
   for zone in ['low','deferred','high']:
    mask=group==zone;zone_n=int(mask.sum())
    for category in CATEGORIES:
     count=int(np.sum(mask&(outcome==category)))
     cross.append({'model':name,'policy':policy,'score_group':zone,'observed_2026_class':category,
       'count':count,'group_n':zone_n,'queue_n':len(frame),'observed_class_total':totals[category],
       'fraction_of_group':ratio(count,zone_n),'fraction_of_observed_class':count/totals[category]})
     if policy=='existing_0.5' and zone!='deferred':
      side='score_at_or_above_cutoff' if zone=='high' else 'score_below_cutoff'
      old=baseline[(baseline.model==name)&(baseline.operating_point=='existing_0.5')&(baseline.score_side==side)&(baseline.observed_2026_class==category)]
      assert len(old)==1 and int(old['count'].iloc[0])==count
   tp=int(np.sum((group=='high')&(outcome=='later_plp')))
   fp=int(np.sum((group=='high')&(outcome=='later_blb')))
   tn=int(np.sum((group=='low')&(outcome=='later_blb')))
   fn=int(np.sum((group=='low')&(outcome=='later_plp')))
   dp=int(np.sum((group=='deferred')&(outcome=='later_plp')))
   db=int(np.sum((group=='deferred')&(outcome=='later_blb')))
   assigned=tp+fp+tn+fn;deferred=dp+db
   assert tp+fn+dp==170 and tn+fp+db==279 and assigned+deferred==449
   accepted_sensitivity=ratio(tp,tp+fn);accepted_specificity=ratio(tn,tn+fp)
   metrics.append({'model':name,'policy':policy,'queue_n':len(frame),
    'assigned_queue_n':int(np.sum(group!='deferred')),'deferred_queue_n':int(np.sum(group=='deferred')),
    'queue_assignment_coverage':float(np.mean(group!='deferred')),'resolved_n':449,
    'assigned_resolved_n':assigned,'deferred_resolved_n':deferred,'resolved_assignment_coverage':assigned/449,
    'high_later_plp_tp':tp,'high_later_blb_fp':fp,'low_later_blb_tn':tn,'low_later_plp_fn':fn,
    'deferred_later_plp':dp,'deferred_later_blb':db,
    'accepted_only_sensitivity':accepted_sensitivity,'accepted_only_specificity':accepted_specificity,
    'resolved_high_ppv':ratio(tp,tp+fp),'resolved_low_npv':ratio(tn,tn+fn),
    'accepted_only_accuracy':ratio(tp+tn,assigned),
    'accepted_only_balanced_accuracy':(accepted_sensitivity+accepted_specificity)/2 if accepted_sensitivity is not None and accepted_specificity is not None else None,
    'accepted_only_f1':ratio(2*tp,2*tp+fp+fn),
    'correct_directed_resolved_n':tp+tn,'wrong_directed_resolved_n':fp+fn,
    'correct_directed_fraction_all_resolved':(tp+tn)/449,'wrong_directed_fraction_all_resolved':(fp+fn)/449,
    'high_capture_of_all_later_plp':tp/170,'low_capture_of_all_later_blb':tn/279,
    'still_vus_deferred_n':int(np.sum((group=='deferred')&(outcome=='still_vus'))),
    'still_vus_outside_defer_n':int(np.sum((group!='deferred')&(outcome=='still_vus'))),
    'still_vus_deferral_fraction':float(np.mean(group[outcome=='still_vus']=='deferred')),
    'continuous_auroc_all_resolved':roc_auc_score(outcome[known]=='later_plp',scores[known]),
    'continuous_average_precision_all_resolved':average_precision_score(outcome[known]=='later_plp',scores[known])})
 outputs={
  'Table_observed_outcomes_by_score_group.tsv':pd.DataFrame(cross),
  'Table_resolved_policy_metrics.tsv':pd.DataFrame(metrics),
  'Table_score_boundary_audit.tsv':pd.DataFrame(boundaries)}
 for filename,data in outputs.items():data.to_csv(OUT/filename,sep='\t',index=False)
 (OUT/'manifest.json').write_text(json.dumps({'protocol_sha256':sha(OUT/'protocol.json'),
  'baseline_manifest_sha256':sha(PACKAGE/'analysis/full_queue_score_sides_manifest_20261115.json'),
  'source_hashes':{k:prior[k] for k in ['schema_sha256','source_sha256','labels_sha256','alphagenome_sha256']},
  'models':models,'refitted':False,'rows_written':'aggregate only',
  'output_sha256':{n:sha(OUT/n) for n in outputs},
  'notes':'Secondary side analysis. Accepted-only metrics condition on both binary resolution and score-based nondeferral; no three-class biological accuracy.'},indent=2)+'\n')
 print(pd.DataFrame(cross).query("model=='CardioQueue 226' and policy=='fixed_0.1_0.9_abstention'")[['score_group','observed_2026_class','count','group_n']].to_string(index=False))
 print(pd.DataFrame(metrics).query("model=='CardioQueue 226'").to_string(index=False))

if __name__=='__main__':main()
