import sys,json,math
from pathlib import Path
import numpy as np,pandas as pd
from sklearn.model_selection import StratifiedGroupKFold,cross_val_predict
from sklearn.pipeline import make_pipeline
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import OneHotEncoder,StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
sys.path.insert(0,str(Path('main_cardioqueue/code').resolve()))
import compare_issue_01_baselines as c
out=c.PKG/'analysis/issues_06_07';out.mkdir(exist_ok=True)
tr,f,w,_=c.load_historical();scores,_=c.baseline_scores(tr,f,w);r=f.outcome.isin(['P','B']).to_numpy();y=f.outcome.eq('P').to_numpy();rng=np.random.default_rng(20261230)
obs=roc_auc_score(y[r],f.cq.to_numpy()[r]);null=np.array([roc_auc_score(rng.permutation(y[r]),f.cq.to_numpy()[r]) for _ in range(5000)])
negative=dict(observed_auc=obs,permutations=5000,null_mean=float(null.mean()),null95=np.quantile(null,[.025,.975]).tolist(),one_sided_p=float((1+(null>=obs).sum())/5001),scope='fixed-score evaluation-label shuffle; does not test training leakage or circularity')
base=[]
for name,s in [('gene_prior',scores['gene_prior']),('AF_only_known',-f.af.to_numpy()),('consequence_frequency',scores['logistic_consequence_frequency']),('gene_consequence_frequency',scores['logistic_gene_consequence_frequency'])]:
 mask=r&np.isfinite(s);base.append(dict(method=name,n=int(mask.sum()),plp=int(y[mask].sum()),blb=int((~y[mask]).sum()),auc=roc_auc_score(y[mask],s[mask])))
# Missing AF is kept explicitly for a same-449 reference, after training-only imputation.
af=tr.af.to_numpy();median=np.nanmedian(np.log10(np.maximum(af,1e-8)));s=-np.where(f.af.notna(),np.log10(np.maximum(f.af,1e-8)),median)
base.append(dict(method='AF_only_training_imputed_449',n=int(r.sum()),plp=int(y[r].sum()),blb=int((~y[r]).sum()),auc=roc_auc_score(y[r],s[r])))
pd.DataFrame(base).to_csv(out/'resolved_baselines.tsv',sep='\t',index=False)
# Predict resolution status using annotation context, excluding other/unavailable.
a=f[f.outcome.isin(['P','B','V'])].copy();target=a.outcome.ne('V').astype(int)
X=a[['gene','consequence','logaf','af_missing']];groups=a.gene
cv=list(StratifiedGroupKFold(5,shuffle=True,random_state=20261230).split(X,target,groups))
prep=ColumnTransformer([('cat',OneHotEncoder(handle_unknown='ignore'),['gene','consequence']),('num',make_pipeline(SimpleImputer(strategy='median'),StandardScaler()),['logaf','af_missing'])])
pipe=make_pipeline(prep,LogisticRegression(C=1,max_iter=3000))
pred=cross_val_predict(pipe,X,target,cv=cv,method='predict_proba')[:,1]
adversarial=dict(n=len(a),resolved=int(target.sum()),still_vus=int((1-target).sum()),excluded_other=316,oof_auc=roc_auc_score(target,pred),folds=5,group='gene',inputs=list(X.columns),scope='resolution ascertainment separability; not pathogenicity performance')
composition=[]
for label,g in [('resolved',f[r]),('still_VUS',f[f.outcome.eq('V')]),('other',f[f.outcome.eq('O')])]:
 for term,n in g.consequence.value_counts().items():composition.append(dict(group=label,consequence=term,n=int(n),denominator=len(g),fraction=n/len(g)))
pd.DataFrame(composition).to_csv(out/'consequence_composition.tsv',sep='\t',index=False)
afrows=[]
for label,g in [('resolved',f[r]),('still_VUS',f[f.outcome.eq('V')]),('other',f[f.outcome.eq('O')])]:
 afrows.append(dict(group=label,n=len(g),known=int(g.af.notna().sum()),unknown=int(g.af.isna().sum()),median_known=float(g.af.median()),known_at_least001=int(g.af.ge(.001).sum())))
pd.DataFrame(afrows).to_csv(out/'af_composition.tsv',sep='\t',index=False)
codes,genes=pd.factorize(f.gene,sort=True);ranks={t:c.Ranking(f.cq,f.outcome.eq(t),'high' if t=='P' else 'low') for t in ['P','B']};samples={};unit=np.ones(len(f))
def metrics(ww):
 vals={}
 for t in ['P','B']:
  total=float(np.dot(ww,f.outcome.eq(t)))
  for k in [500,5000]:
   if ww.sum()<k:continue
   found=ranks[t].at(ww,k)[0];vals[f'{t}_found_{k}']=found;vals[f'{t}_recovery_{k}']=found/total if total else np.nan;vals[f'{t}_fold_random_{k}']=found/(k*total/ww.sum()) if total else np.nan
 high=(f.cq.to_numpy()>=.5)&r;den=np.dot(ww,high);vals['resolved_PPV_at_05']=np.dot(ww,high&y)/den if den else np.nan
 return vals
points=metrics(unit)
for _ in range(5000):
 ww=np.bincount(rng.integers(len(genes),size=len(genes)),minlength=len(genes))[codes]
 for key,val in metrics(ww).items():samples.setdefault(key,[]).append(val)
rows=[]
for key,point in points.items():
 ar=np.array(samples[key]);ar=ar[np.isfinite(ar)];lo,hi=np.quantile(ar,[.025,.975]);rows.append(dict(endpoint=key,estimate=point,ci95_low=lo,ci95_high=hi,valid_replicates=len(ar),genes=len(genes)))
pd.DataFrame(rows).to_csv(out/'headline_intervals.tsv',sep='\t',index=False)
(out/'REPORT.json').write_text(json.dumps(dict(status='exploratory; fixed selected scores; conditional intervals; no clinical validation',negative_control=negative,adversarial_validation=adversarial,seed=20261230,source_code_sha256=c.sha(Path(__file__)),model_sha256=c.sha(c.BRANCH/'data/earlier_window_models/2020_2026_226.cbm')),indent=2)+'\n')
print(json.dumps(dict(negative=negative,adversarial=adversarial),indent=2));print(pd.DataFrame(rows).to_string(index=False))
