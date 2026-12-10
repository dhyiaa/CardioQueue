"""Aggregate-only percentage-budget comparisons and one baseline-weight sensitivity."""
from pathlib import Path
import json, math
import numpy as np
import pandas as pd
from catboost import CatBoostClassifier,Pool
from sklearn.model_selection import train_test_split
from sklearn.metrics import roc_auc_score
import compare_issue_01_baselines as core
from complete_issue_01_analyses import load_2024
from extract_issues_02_03_metadata import keys,stars
P=core.PKG; A=P/'analysis/issues_08_09'; REPS=2000;SEED=20261231
COMPS=['logistic_consequence_frequency','logistic_gene_consequence_frequency'];FRACS=[.01,.05,.1,.2]

def fit_scores(tr,q,w):
 s,audit=core.baseline_scores(core.annotate(tr.assign(y=tr.y)),core.annotate(q),w)
 return {'CardioQueue':q.cq.to_numpy(),**{c:s[c] for c in COMPS}}

def band(point,boot):
 good=np.isfinite(boot).all(axis=1); b=boot[good];sd=b.std(axis=0,ddof=1)
 z=np.divide(b-point,sd,out=np.zeros_like(b),where=sd>0)
 crit=np.quantile(np.max(np.abs(z),axis=1),.95)
 return point-crit*sd,point+crit*sd,int(good.sum())

def main():
 A.mkdir(exist_ok=True);schema=json.loads((P/'analysis/feature_schema.json').read_text());feat=schema['features'];ag=[c for c in feat if c.startswith('ag_')]
 path=core.DATA/'datasets/modeling/ready/modeling_table_temporal_clinvar_2024.tsv'
 needed=set(feat+core.ANN+core.SPLICE+['primary_model_inclusion','clinvar_current_class'])-set(ag)
 f=core.read(path,lambda c:c in needed).merge(core.read(core.BRANCH/'data/earlier_window_labels.tsv'),on='variant_id',validate='one_to_one')
 f=f[f.primary_model_inclusion.eq('include')].copy()
 f=f.merge(core.read(core.BRANCH/'data/alphagenome_features.tsv',['variant_id','primary_gene']+ag),on=['variant_id','primary_gene'],how='left',validate='one_to_one')
 for c in ag:
  if c.startswith('ag_available_'):f[c]=f[c].fillna(0).astype(int)
 for c in schema['categorical_features']:f[c]=f[c].astype('string').fillna('__MISSING__').astype(str)
 for c in schema['numeric_features']:f[c]=pd.to_numeric(f[c],errors='coerce')
 frozen=json.loads((P/'analysis/earlier_window_exploratory_manifest.json').read_text());cohorts=[];parts={}
 for start,end in [(2020,2022),(2022,2024),(2024,2026),(2020,2026)]:
  binary=f[f[f'class_{start}'].isin(['Benign','Pathogenic'])];ti,vi=train_test_split(binary.index,test_size=.15,random_state=20260702,stratify=binary[f'class_{start}'])
  tr=f.loc[ti].copy();tr['y']=tr[f'class_{start}'].eq('Pathogenic').astype(int);q=f[f[f'class_{start}'].eq('VUS')].copy()
  modelpath=core.BRANCH/f'data/earlier_window_models/{start}_{end}_226.cbm';core.SOURCES.add(modelpath)
  expected=next(x['model_sha256'] for x in frozen['models'] if x['window']==f'{start}-{end}' and x['model']=='CardioQueue 226');assert core.sha(modelpath)==expected
  m=CatBoostClassifier();m.load_model(modelpath);q['cq']=m.predict_proba(Pool(q[feat],cat_features=schema['categorical_features']))[:,1]
  q['outcome']=q[f'class_{end}' if end!=2026 else 'clinvar_current_class'].map({'Pathogenic':'P','Benign':'B','VUS':'V'}).fillna('O');q=core.annotate(q)
  scores=fit_scores(tr,q,np.ones(len(tr)));cohorts.append((f'{start}-{end}_equal',q,scores))
  parts[start]=(ti,vi)
  print('Loaded',start,end,len(q),int(q.outcome.eq('P').sum()),flush=True)
 tr24,q24,w24,_=load_2024();cohorts.append(('2024-2026_original_weighted',q24,fit_scores(tr24,q24,w24)))
 # Only baseline review status, connected by the pre-existing archive bridge.
 ti,vi=parts[2020];allowed=set(f.loc[np.r_[ti,vi],'variant_id']);bridge=[]
 a24=core.DATA/'datasets/clinvar/archive/variant_summary_2024-01.txt.gz';a20=core.DATA/'datasets/clinvar/archive/variant_summary_2020-01.txt.gz'
 for ch in pd.read_csv(a24,sep='\t',usecols=['#AlleleID','Assembly','Chromosome','PositionVCF','ReferenceAlleleVCF','AlternateAlleleVCF'],chunksize=250000,low_memory=False):
  ch=ch[ch.Assembly.eq('GRCh38')].copy();ch['variant_id']=keys(ch);bridge.append(ch.loc[ch.variant_id.isin(allowed),['#AlleleID','variant_id']])
 bridge=pd.concat(bridge).drop_duplicates();bridge=bridge[~bridge['#AlleleID'].duplicated(keep=False)];bridge=bridge[~bridge.variant_id.duplicated(keep=False)];assert len(bridge)==len(allowed)
 meta=[]
 for ch in pd.read_csv(a20,sep='\t',usecols=['#AlleleID','Assembly','ReviewStatus'],chunksize=250000,low_memory=False):meta.append(ch[ch.Assembly.eq('GRCh38')&ch['#AlleleID'].isin(bridge['#AlleleID'])])
 meta=pd.concat(meta).merge(bridge,on='#AlleleID',validate='many_to_one');meta['stars']=meta.ReviewStatus.map(stars)
 st=meta.groupby('variant_id').stars.max();assert set(st.index)==allowed
 weighted=f.loc[ti].copy();weighted['y']=weighted.class_2020.eq('Pathogenic').astype(int);val=f.loc[vi];weightmap={0:.5,1:.7,2:1.,3:1.2,4:1.2}
 tw=weighted.variant_id.map(st).map(weightmap).to_numpy();vw=val.variant_id.map(st).map(weightmap).to_numpy();assert np.isfinite(tw).all() and np.isfinite(vw).all()
 audit=[]
 for name,frame,ww in [('train',weighted,tw),('validation',val,vw)]:
  for s in range(5):audit.append(dict(partition=name,review_stars=s,n=int(frame.variant_id.map(st).eq(s).sum()),weight=weightmap[s],total_n=len(frame),metadata_covered=len(frame)))
 pd.DataFrame(audit).to_csv(A/'weight_audit.tsv',sep='\t',index=False)
 modelpath=core.BRANCH/'data/earlier_window_models/issues89_2020_review_weighted_226.cbm'
 m=CatBoostClassifier(iterations=1500,learning_rate=.035,depth=6,l2_leaf_reg=6,loss_function='Logloss',eval_metric='PRAUC',random_seed=20260702,od_type='Iter',od_wait=80,thread_count=4,allow_writing_files=False,verbose=False)
 m.fit(Pool(weighted[feat],weighted.y,weight=tw,cat_features=schema['categorical_features']),eval_set=Pool(val[feat],val.class_2020.eq('Pathogenic').astype(int),weight=vw,cat_features=schema['categorical_features']),use_best_model=True);m.save_model(modelpath)
 q=cohorts[3][1].copy();q['cq']=m.predict_proba(Pool(q[feat],cat_features=schema['categorical_features']))[:,1];cohorts.append(('2020-2026_review_weighted_sensitivity',q,fit_scores(weighted,q,tw)))
 core.SOURCES.update([a20,a24,modelpath,P/'analysis/earlier_window_exploratory_manifest.json',P/'analysis/feature_schema.json'])
 genes=sorted(set().union(*(set(q.gene) for _,q,_ in cohorts)));rng=np.random.default_rng(SEED);multipliers=rng.multinomial(len(genes),np.ones(len(genes))/len(genes),size=REPS);gmap={g:i for i,g in enumerate(genes)}
 points=[];contrasts=[];bootall=[];pointall=[];ratio_rows=[];ratio_diffs=[];rb=[];rp=[];metrics=[]
 for key,q,scores in cohorts:
  y=q.outcome.eq('P').to_numpy();resolved=q.outcome.isin(['P','B']).to_numpy();unit=np.ones(len(q));codes=q.gene.map(gmap).to_numpy();ranks={name:core.Ranking(sc,y,'high') for name,sc in scores.items()}
  def values(w,fracs):
   size=w.sum();total=w@y;v=[]
   for r in ranks.values():
    nn,tt=r.blocks(w);v.append(np.interp(np.ceil(np.array(fracs)*size),np.r_[0,np.cumsum(nn)],np.r_[0,np.cumsum(tt)])/total if total else np.full(len(fracs),np.nan))
   return np.array(v)
  point=values(unit,FRACS);boot=np.array([values(mul[codes],FRACS) for mul in multipliers]);delta=point[0]-point[1:];bd=boot[:,0,None,:]-boot[:,1:,:];pointall.extend(delta.ravel());bootall.append(bd.reshape(REPS,-1))
  for j,c in enumerate(COMPS):
   for k,frac in enumerate(FRACS):
    b=bd[:,j,k];finite=b[np.isfinite(b)];lo,hi=np.quantile(finite,[.025,.975]);contrasts.append(dict(cohort=key,comparator=c,queue_fraction=frac,budget=math.ceil(frac*len(q)),n=len(q),plp=int(y.sum()),cq_recovery=point[0,k],baseline_recovery=point[j+1,k],difference=delta[j,k],ci95_low=lo,ci95_high=hi,valid_replicates=len(finite)))
  for frac in np.linspace(0,1,101):
   vals=values(unit,[frac])[:,0]
   for name,v in zip(scores,vals):points.append(dict(cohort=key,method=name,n=len(q),plp=int(y.sum()),fraction_specified=frac,budget=math.ceil(frac*len(q)),queue_fraction=math.ceil(frac*len(q))/len(q),recovery=v,found=v*y.sum()))
  for name,sc in scores.items():metrics.append(dict(cohort=key,method=name,n=len(q),resolved_n=int(resolved.sum()),plp=int(y.sum()),blb=int(q.outcome.eq('B').sum()),resolved_AUROC=roc_auc_score(y[resolved],sc[resolved]),plp_at500=ranks[name].at(unit,500)[0],plp_at5000=ranks[name].at(unit,5000)[0]))
  if key=='2020-2026_equal':
   def ratios(w):
    return np.array([[budget/r.at(w,budget)[0] if w.sum()>=budget and r.at(w,budget)[0]>0 else np.nan for budget in [500,5000]] for r in ranks.values()])
   v=ratios(unit);bb=np.array([ratios(mul[codes]) for mul in multipliers]);diff=v[0]-v[1:];db=bb[:,0,None,:]-bb[:,1:,:];rp=diff.ravel();rb=db.reshape(REPS,-1)
   for j,name in enumerate(scores):
    for k,budget in enumerate([500,5000]):
     b=bb[:,j,k];finite=b[np.isfinite(b)];lo,hi=np.quantile(finite,[.025,.975]);ratio_rows.append(dict(method=name,budget=budget,queue_n=len(q),queue_fraction=budget/len(q),plp_total=int(y.sum()),found=ranks[name].at(unit,budget)[0],records_per_plp=v[j,k],ci95_low=lo,ci95_high=hi,valid_replicates=len(finite)))
   for j,c in enumerate(COMPS):
    for k,budget in enumerate([500,5000]):
     b=db[:,j,k];finite=b[np.isfinite(b)];lo,hi=np.quantile(finite,[.025,.975]);ratio_diffs.append(dict(comparator=c,budget=budget,difference=diff[j,k],ci95_low=lo,ci95_high=hi,valid_replicates=len(finite)))
  print('Summarized',key,flush=True)
 lo,hi,valid=band(np.array(pointall),np.concatenate(bootall,axis=1))
 for i,row in enumerate(contrasts):row.update(joint95_low=lo[i],joint95_high=hi[i],joint_valid_replicates=valid,family_size=len(contrasts))
 lo,hi,valid=band(np.array(rp),np.array(rb))
 for i,row in enumerate(ratio_diffs):row.update(joint95_low=lo[i],joint95_high=hi[i],joint_valid_replicates=valid,family_size=len(ratio_diffs))
 for name,data in [('budget_yield',ratio_rows),('yield_contrasts',ratio_diffs),('window_curves',points),('window_contrasts',contrasts),('fit_metrics',metrics)]:pd.DataFrame(data).to_csv(A/(name+'.tsv'),sep='\t',index=False)
 manifest=dict(status='exploratory; no model selection; conditional intervals',seed=SEED,replicates=REPS,union_genes=len(genes),weighted_best_iteration=m.get_best_iteration(),weighted_model_sha256=core.sha(modelpath),training_ids_sha256=core.digest_ids(weighted.variant_id),validation_ids_sha256=core.digest_ids(val.variant_id),review_metadata_coverage=len(st),sources={str(p.relative_to(core.ROOT)):core.sha(p) for p in sorted(core.SOURCES)},code_sha256=core.sha(Path(__file__)),protocol_sha256=core.sha(A/'PROTOCOL.md'),outputs={p.name:core.sha(p) for p in A.glob('*.tsv')})
 (A/'MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
 print('Complete',flush=True)
if __name__=='__main__':main()
