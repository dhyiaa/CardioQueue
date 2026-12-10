"""Frozen-score calibration diagnostics and full-queue observed yield; aggregates only."""
from pathlib import Path
import json, importlib.metadata
import numpy as np
import pandas as pd
from scipy.special import logit
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
import compare_issue_01_baselines as core
from analyze_issues_10_12 import wilson
A=core.PKG/'analysis/issues_13_14';CACHE=core.BRANCH/'data/issues_13_14';REPS=2000

def crossfit(y,score,genes,ids):
 y=np.asarray(y,int);score=np.asarray(score,float);genes=np.asarray(genes);x=logit(np.clip(score,1e-6,1-1e-6))[:,None]
 assert np.isfinite(score).all() and ((score>=0)&(score<=1)).all()
 oof=np.full(len(y),np.nan);constant=oof.copy();folds=np.full(len(y),-1);rows=[]
 cv=StratifiedGroupKFold(5,shuffle=True,random_state=20261113)
 for fold,(train,test) in enumerate(cv.split(x,y,genes)):
  assert not set(genes[train])&set(genes[test]);assert len(np.unique(y[train]))==len(np.unique(y[test]))==2
  model=LogisticRegression(penalty=None,solver='lbfgs',max_iter=2000,tol=1e-9).fit(x[train],y[train]);assert model.n_iter_[0]<2000
  oof[test]=model.predict_proba(x[test])[:,1];constant[test]=y[train].mean();folds[test]=fold
  rows.append(dict(fold=fold,train_n=len(train),test_n=len(test),train_plp=int(y[train].sum()),test_plp=int(y[test].sum()),train_genes=len(set(genes[train])),test_genes=len(set(genes[test])),gene_overlap=0,intercept=model.intercept_[0],slope=model.coef_[0,0],train_id_sha256=core.digest_ids(np.asarray(ids)[train]),test_id_sha256=core.digest_ids(np.asarray(ids)[test])))
 assert np.isfinite(oof).all() and (folds>=0).all()
 return oof,constant,folds,rows

def bins(y,p):
 index=np.minimum((p*10).astype(int),9);rows=[]
 for b in range(10):
  mask=index==b;n=int(mask.sum());k=int(y[mask].sum());lo,hi=wilson(k,n)
  rows.append(dict(bin=b,left=b/10,right=(b+1)/10,n=n,plp=k,blb=n-k,mean_prediction=float(p[mask].mean()) if n else np.nan,observed_fraction=k/n if n else np.nan,wilson95_low=lo,wilson95_high=hi,small_n=n<10))
 return rows

def calibration(f,cohort):
 y=f.outcome.eq('P').to_numpy(int);score=f.cq.to_numpy();genes=f.gene.to_numpy();cal,const,fold,foldrows=crossfit(y,score,genes,f.variant_id.to_numpy());methods={'raw':score,'crossfit_sigmoid':cal,'crossfit_constant':const};loss=np.array([(y-p)**2 for p in methods.values()]);u,inv=np.unique(genes,return_inverse=True);gn=np.bincount(inv);gl=np.array([np.bincount(inv,weights=l,minlength=len(u)) for l in loss]);rng=np.random.default_rng(2026111313);m=rng.multinomial(len(u),np.full(len(u),1/len(u)),size=REPS);boot=(m@gl.T)/(m@gn)[:,None];metrics=[];curves=[];mix=[]
 for i,(name,p) in enumerate(methods.items()):
  lo,hi=np.quantile(boot[:,i],[.025,.975]);diff=boot[:,i]-boot[:,0];dl,dh=np.quantile(diff,[.025,.975]);pos=float(loss[i,y==1].mean());neg=float(loss[i,y==0].mean())
  metrics.append(dict(cohort=cohort,method=name,n=len(y),plp=int(y.sum()),blb=int((1-y).sum()),genes=len(u),observed_plp_fraction=y.mean(),mean_prediction=p.mean(),brier=loss[i].mean(),brier95_low=lo,brier95_high=hi,brier_difference_vs_raw=loss[i].mean()-loss[0].mean(),difference95_low=dl,difference95_high=dh,plp_mse=pos,blb_mse=neg,bootstrap_valid=REPS))
  if name!='crossfit_constant':curves.extend(dict(cohort=cohort,method=name,**r) for r in bins(y,p))
  for pi in [.01,170/7699,.05,.1,.25,.5]:mix.append(dict(cohort=cohort,method=name,hypothetical_plp_fraction=pi,standardized_brier=pi*pos+(1-pi)*neg,constant_at_hypothetical_prevalence_brier=pi*(1-pi),queue_prevalence_estimated=False))
 private=f[['variant_id','gene','outcome','cq']].copy();private['fold']=fold;private['crossfit_sigmoid']=cal;private['crossfit_constant']=const;private.to_csv(CACHE/f'{cohort}_calibration_records.tsv',sep='\t',index=False)
 return metrics,curves,[dict(cohort=cohort,**r) for r in foldrows],mix

def queue(f):
 n=len(f);weights=np.ones(n);rank={c:core.Ranking(f.cq,f.outcome.eq(c)) for c in ['P','B','V','O']};ks=sorted(set(list(range(100,n,100))+[5000,n]+[int(np.ceil(v*n)) for v in [.01,.05,.1,.2]]));out=[]
 for k in ks:
  vals={c:rank[c].at(weights,k) for c in rank};p,b,v,o=[vals[c][0] for c in ['P','B','V','O']];assert abs(p+b+v+o-k)<1e-7
  out.append(dict(k=k,queue_n=n,queue_fraction=k/n,plp=p,blb=b,still_vus=v,other_unavailable=o,plp_tie_min=vals['P'][1],plp_tie_max=vals['P'][2],observed_plp_yield=p/k,resolved_ppv=p/(p+b) if p+b else np.nan,known_binary_fraction=(p+b)/k,missing_label_lower=p/k,missing_label_upper=(k-b)/k,random_observed_plp_yield=170/n))
 assert next(r for r in out if r['k']==500)['plp']==62;assert next(r for r in out if r['k']==5000)['plp']==166
 return out

def main():
 A.mkdir(exist_ok=True);CACHE.mkdir(parents=True,exist_ok=True);_,h,_,_=core.load_historical();_,b,_,_=core.load_benchmark();col=[[],[],[],[]]
 for cohort,f in [('benchmark',b),('resolved_2020',h[h.outcome.isin(['P','B'])].copy())]:
  for dest,rows in zip(col,calibration(f,cohort)):dest.extend(rows)
 for name,rows in zip(['calibration_metrics','calibration_bins','calibration_folds','prevalence_sensitivity'],col):pd.DataFrame(rows).to_csv(A/f'{name}.tsv',sep='\t',index=False)
 pd.DataFrame(queue(h)).to_csv(A/'queue_precision.tsv',sep='\t',index=False)
 m=dict(status='exploratory conditional calibration; not clinical probability calibration',seed_folds=20261113,seed_bootstrap=2026111313,bootstrap_reps=REPS,source_sha256={str(p.relative_to(core.ROOT)):core.sha(p) for p in sorted(core.SOURCES)},code_sha256=core.sha(Path(__file__)),protocol_sha256=core.sha(A/'PROTOCOL.md'),output_sha256={p.name:core.sha(p) for p in A.glob('*.tsv')},versions={k:importlib.metadata.version(k) for k in ['numpy','pandas','scipy','scikit-learn','catboost']})
 (A/'MANIFEST.json').write_text(json.dumps(m,indent=2)+'\n');print(pd.DataFrame(col[0])[['cohort','method','brier','brier_difference_vs_raw','difference95_low','difference95_high']].to_string(index=False))
if __name__=='__main__':main()
