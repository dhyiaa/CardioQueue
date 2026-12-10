"""Describe observed outcomes on binary score sides, including unresolved VUS.

Frozen models are scored without refitting. No unresolved record is converted to
a negative biological reference, and no three-class diagnostic metric is made.
"""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
from catboost import CatBoostClassifier,Pool

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'main_cardioqueue/analysis'

def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
 schema_path=OUT/'feature_schema.json';schema=json.loads(schema_path.read_text());cols=schema['features']
 source=ROOT/'data_and_results/datasets/modeling/ready/modeling_table_temporal_clinvar_2024.tsv'
 labels_path=ROOT/'data_and_results/alphagenome branch/data/earlier_window_labels.tsv'
 ag_path=ROOT/'data_and_results/alphagenome branch/data/alphagenome_features.tsv'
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
 categories=['later_plp','later_blb','still_vus','other_or_unavailable']
 assert [int(np.sum(outcome==c)) for c in categories]==[170,279,6934,316]
 results=[];model_hashes={}
 opt=pd.read_csv(ROOT/'main_cardioqueue/tables/Table_S22_resolved_threshold_operating_points.tsv',sep='\t')
 for model_name,suffix,features in [('CardioQueue 226','226',cols),('No-AlphaGenome 210','210',nonag)]:
  path=ROOT/f'data_and_results/alphagenome branch/data/earlier_window_models/2020_2026_{suffix}.cbm';model_hashes[model_name]=digest(path)
  model=CatBoostClassifier();model.load_model(path)
  scores=model.predict_proba(Pool(frame[features],cat_features=[x for x in schema['categorical_features'] if x in features]))[:,1]
  if suffix=='226':
   assert int(np.sum((outcome=='later_plp')&(scores>=.5)))==168
   assert int(np.sum((outcome=='later_blb')&(scores<.5)))==247
  method='CardioQueue 226' if suffix=='226' else 'No-AlphaGenome 210'
  thresholds=[('existing_0.5',.5),('apparent_balanced_accuracy_optimum',float(opt[(opt.method==method)&opt.criterion.str.startswith('Maximum balanced')].threshold.iloc[0]))]
  for label,threshold in thresholds:
   for side,mask in [('score_below_cutoff',scores<threshold),('score_at_or_above_cutoff',scores>=threshold)]:
    n=int(mask.sum())
    for category in categories:
     found=int(np.sum(mask&(outcome==category)));total=int(np.sum(outcome==category))
     results.append({'model':model_name,'operating_point':label,'cutoff':threshold,'score_side':side,
       'side_n':n,'queue_n':len(frame),'side_fraction_of_queue':n/len(frame),
       'observed_2026_class':category,'count':found,'class_total':total,
       'fraction_of_score_side':found/n,'fraction_of_observed_class':found/total,
       'interpretation':'Observed label composition; still-VUS outcomes are biologically unresolved, not false or true binary predictions'})
 table=pd.DataFrame(results)
 target=OUT/'Table_2020_2026_full_queue_score_sides.tsv';table.to_csv(target,sep='\t',index=False)
 table.to_csv(ROOT/'main_cardioqueue/tables/Table_S30_full_queue_score_sides.tsv',sep='\t',index=False)
 (OUT/'full_queue_score_sides_manifest_20261115.json').write_text(json.dumps({
   'queue_n':7699,'models':model_hashes,'schema_sha256':digest(schema_path),
   'source_sha256':digest(source),'labels_sha256':digest(labels_path),'alphagenome_sha256':digest(ag_path),
   'refitted':False,'thresholds':'existing 0.5 and already selected apparent balanced-accuracy optima; no new tuning',
   'output_sha256':digest(target),'scope':'descriptive composition only; no three-class or unresolved-negative diagnostic metrics'},indent=2)+'\n')
 main=table[(table.model=='CardioQueue 226')&(table.operating_point=='existing_0.5')]
 print(main[['score_side','side_n','observed_2026_class','count','fraction_of_score_side']].to_string(index=False))

if __name__=='__main__':main()
