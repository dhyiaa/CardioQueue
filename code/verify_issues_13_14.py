"""Independent numerical, calibration-fold, missing-label and citation checks."""
from pathlib import Path
import json,hashlib
import numpy as np
import pandas as pd
from scipy.special import expit,logit
from sklearn.metrics import brier_score_loss
from sklearn.linear_model import LogisticRegression
import compare_issue_01_baselines as core
P=Path(__file__).resolve().parents[1];A=P/'analysis/issues_13_14';cache=core.BRANCH/'data/issues_13_14'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(name):return pd.read_csv(A/(name+'.tsv'),sep='\t')
m=json.loads((A/'MANIFEST.json').read_text())
for path,h in m['source_sha256'].items():assert sha(P.parent/path)==h,path
assert sha(P/'code/analyze_issues_13_14.py')==m['code_sha256'];assert sha(A/'PROTOCOL.md')==m['protocol_sha256']
for f,h in m['output_sha256'].items():assert sha(A/f)==h,f
metrics=read('calibration_metrics');curves=read('calibration_bins');folds=read('calibration_folds');mix=read('prevalence_sensitivity')
for cohort,n,pos,gn in [('benchmark',775,436,40),('resolved_2020',449,170,50)]:
 z=pd.read_csv(cache/f'{cohort}_calibration_records.tsv',sep='\t');y=z.outcome.eq('P').to_numpy(int);assert len(z)==n and y.sum()==pos and z.gene.nunique()==gn;assert z.variant_id.is_unique
 ff=folds[folds.cohort.eq(cohort)];assert len(ff)==5 and ff.test_n.sum()==n and ff.test_plp.sum()==pos and ff.test_genes.sum()==gn
 for row in ff.itertuples():
  tr=z[z.fold.ne(row.fold)];te=z[z.fold.eq(row.fold)];assert not set(tr.gene)&set(te.gene);assert len(tr)==row.train_n and len(te)==row.test_n
  assert set(tr.outcome)==set(te.outcome)=={'P','B'}
  assert core.digest_ids(tr.variant_id)==row.train_id_sha256 and core.digest_ids(te.variant_id)==row.test_id_sha256
  yt=tr.outcome.eq('P').to_numpy(int);fit=LogisticRegression(C=np.inf,solver='lbfgs',max_iter=2000,tol=1e-9).fit(logit(np.clip(tr.cq.to_numpy(),1e-6,1-1e-6))[:,None],yt)
  pred=fit.predict_proba(logit(np.clip(te.cq.to_numpy(),1e-6,1-1e-6))[:,None])[:,1];assert np.allclose(pred,te.crossfit_sigmoid,rtol=1e-10,atol=1e-12)
  assert np.allclose(te.crossfit_constant,yt.mean());assert np.allclose([row.intercept,row.slope],[fit.intercept_[0],fit.coef_[0,0]])
 for method,col in [('raw','cq'),('crossfit_sigmoid','crossfit_sigmoid'),('crossfit_constant','crossfit_constant')]:
  row=metrics[metrics.cohort.eq(cohort)&metrics.method.eq(method)].iloc[0];pr=z[col].to_numpy();assert np.allclose(brier_score_loss(y,pr),row.brier);assert np.allclose(row.brier,row.observed_plp_fraction*row.plp_mse+(1-row.observed_plp_fraction)*row.blb_mse)
  assert np.allclose(row.mean_prediction,pr.mean());assert row.bootstrap_valid==2000
  zz=mix[mix.cohort.eq(cohort)&mix.method.eq(method)];assert len(zz)==6;assert not zz.queue_prevalence_estimated.any();assert np.allclose(zz.standardized_brier,zz.hypothetical_plp_fraction*row.plp_mse+(1-zz.hypothetical_plp_fraction)*row.blb_mse)
  if method!='crossfit_constant':
   c=curves[curves.cohort.eq(cohort)&curves.method.eq(method)];assert len(c)==10 and c.n.sum()==n and c.plp.sum()==pos
   for b in c.itertuples():
    mask=(pr>=b.left)&((pr<b.right) if b.bin<9 else (pr<=b.right));assert mask.sum()==b.n
    if b.n:assert np.allclose([pr[mask].mean(),y[mask].mean()],[b.mean_prediction,b.observed_fraction])
    else:assert np.isnan(b.mean_prediction) and np.isnan(b.observed_fraction)
q=read('queue_precision');assert len(q)==81 and q.k.is_unique and q.k.is_monotonic_increasing
assert np.allclose(q[['plp','blb','still_vus','other_unavailable']].sum(axis=1),q.k)
assert np.allclose(q.observed_plp_yield,q.plp/q.k);assert np.allclose(q.resolved_ppv,q.plp/(q.plp+q.blb),equal_nan=True)
assert np.allclose(q.missing_label_lower,q.plp/q.k);assert np.allclose(q.missing_label_upper,1-q.blb/q.k)
assert np.allclose(q.queue_fraction,q.k/7699);assert np.allclose(q.random_observed_plp_yield,170/7699)
assert np.allclose(q.iloc[-1][['plp','blb','still_vus','other_unavailable']].astype(float),[170,279,6934,316])
assert np.allclose(q[q.k.eq(500)][['plp','blb','still_vus','other_unavailable']].to_numpy(),[[62,0,436,2]])
assert np.isclose(q[q.k.eq(5000)].observed_plp_yield.iloc[0],166/5000)
from package_issues_13_14 import MAPPING
for number,name in MAPPING.items():assert (A/(name+'.tsv')).read_bytes()==(P/f'tables/Table_S{number}_{name}.tsv').read_bytes()
refs=json.loads((P/'references/cardioqueue.csl.json').read_text());r={x['id']:x for x in refs};art=read('prior_art_evidence');assert len(art)==10
for row in art.itertuples():
 assert row.citation_key in r
 if pd.notna(row.doi):assert r[row.citation_key]['DOI'].lower()==row.doi.lower()
for key in ['li2026evidence','tao2026','harrizi2026']:assert r[key]['genre']=='Preprint'
assert r['bonetti2024']['DOI']=='10.1186/s12967-024-05508-w';assert '79.36%' in (P/'SI.md').read_text() and '82.6%' in (P/'SI.md').read_text()
assert 'A complete reassessment queue poses a distinct measurement problem.' not in (P/'MS.md').read_text()
print('Issues 13/14 verified: frozen hashes, 10 gene-disjoint calibration folds, independent held-out recalculation/Brier identities, complete bins, hypothetical mixtures, 81 queue budgets and six lossless tables; verified prior-art identities/status')
