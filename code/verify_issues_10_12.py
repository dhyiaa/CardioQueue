"""Check frozen-source hashes, eligibility accounting and complete error marginals."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from analyze_issues_10_12 import wilson
P=Path(__file__).resolve().parents[1];R=P.parent;A=P/'analysis/issues_10_12'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(n):return pd.read_csv(A/(n+'.tsv'),sep='\t')
m=json.loads((A/'MANIFEST.json').read_text())
for path,digest in m['source_sha256'].items():assert sha(R/path)==digest,path
assert sha(P/'code/analyze_issues_10_12.py')==m['code_sha256']
assert sha(A/'PROTOCOL.md')==m['protocol_sha256']
for name,digest in m['output_sha256'].items():assert sha(A/name)==digest,name
for n,name in {76:'eligibility_flow',77:'resolution_by_eligibility',78:'other_unavailable_reasons',79:'errors_by_gene',80:'errors_by_consequence',81:'errors_by_source',82:'outcome_reconciliation',83:'other_raw_statuses'}.items():assert (A/(name+'.tsv')).read_bytes()==(P/f'tables/Table_S{n}_{name}.tsv').read_bytes()
f=read('eligibility_flow');assert list(f.remaining)==[18687,18687,18400,7885,7885,7699];assert np.array_equal(-np.diff(f.remaining),f.excluded.iloc[1:]);assert f.excluded.sum()==10988
assert f.excluded_absent_2024_archive.sum()+f.excluded_invalid_2024_coordinate.sum()==287
assert sum(json.loads(f.excluded_modeling_scope_counts.dropna().iloc[0]).values())==186
r=read('resolution_by_eligibility').set_index('group');cols=['n','plp','blb','still_vus','other_unavailable']
assert list(r.loc['included_baseline_panel',cols])==[7699,170,279,6934,316]
assert list(r.loc['excluded_baseline_panel',cols])==[10988,120,129,6123,4616]
assert np.array_equal(r.loc['all_baseline_panel_vus',cols],r.loc['included_baseline_panel',cols]+r.loc['excluded_baseline_panel',cols])
assert np.array_equal(r[['plp','blb','still_vus','other_unavailable']].sum(axis=1),r.n)
for k in ['plp','blb','still_vus','other_unavailable']:assert np.allclose(r[k+'_fraction'],r[k]/r.n,equal_nan=True)
assert np.allclose(r.binary_resolution_fraction,(r.plp+r.blb)/r.n,equal_nan=True)
o=read('other_unavailable_reasons').groupby('group').n.sum();assert np.array_equal(o.sort_index(),r.loc[o.index,'other_unavailable'].sort_index())
c=read('outcome_reconciliation');assert c.n.sum()==7699;assert (c.original_exact_key_outcome==c.stable_alleleid_outcome).all()
for dimension in ['gene','consequence','source']:
 d=read('errors_by_'+dimension)
 for cohort,counts in [('historical_2020',[449,170,279,32,2]),('benchmark',[775,436,339,30,9])]:
  z=d[d.cohort.eq(cohort)]
  if dimension!='source' or cohort=='historical_2020':assert list(z[['n','plp','blb','false_positive','false_negative']].sum())==counts
  if dimension=='gene':assert len(z)==(52 if cohort=='historical_2020' else 40)
  if dimension=='consequence':assert len(z)==(16 if cohort=='historical_2020' else 15)
  assert (z.n==z.plp+z.blb).all();assert (z.eligible_n>=z.n).all()
  assert (z.true_positive+z.false_negative==z.plp).all();assert (z.true_negative+z.false_positive==z.blb).all()
  for n,k,rate,low,high,flag in [('blb','false_positive','false_positive_rate','fpr95_low','fpr95_high','small_blb_n'),('plp','false_negative','false_negative_rate','fnr95_low','fnr95_high','small_plp_n')]:
   assert (z[flag]==z[n].lt(10)).all()
   for row in z.to_dict('records'):
    if not row[n]:assert all(pd.isna(row[x]) for x in [rate,low,high])
    else:
     ci=binomtest(row[k],row[n]).proportion_ci(method='wilson');assert np.allclose([row[low],row[high]],[ci.low,ci.high]);assert row[low]-1e-14<=row[rate]<=row[high]+1e-14
 assert not any('variant_id' in x or 'alleleid'==x for x in d.columns)
# Independent boundary checks for the interval helper used to generate all rows.
for n in [1,2,10,100]:
 for k in range(n+1):
  ci=binomtest(k,n).proportion_ci(method='wilson');assert np.allclose(wilson(k,n),(ci.low,ci.high))
assert np.isnan(wilson(0,0)).all()
s=read('errors_by_source');assert s[s.cohort.eq('benchmark')].n.sum()==843
print('Issues 10/12: source hashes, eight lossless tables, all flow/outcome accounting, complete subgroup error partitions and independent Wilson checks passed')
