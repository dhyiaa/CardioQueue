"""Independent aggregate/provenance checks for issues 8–9 integration."""
from pathlib import Path
import json,math,hashlib
import pandas as pd
import numpy as np
P=Path(__file__).resolve().parents[1];A=P/'analysis/issues_08_09';R=P.parent
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
m=json.loads((A/'MANIFEST.json').read_text());assert m['code_sha256']==sha(P/'code/analyze_issues_08_09.py');assert m['protocol_sha256']==sha(A/'PROTOCOL.md')
for p,h in m['sources'].items():assert sha(R/p)==h,p
for p,h in m['outputs'].items():assert sha(A/p)==h,p
assert m['review_metadata_coverage']==11247 and m['union_genes']==53
curves=pd.read_csv(A/'window_curves.tsv',sep='\t');assert len(curves)==6*3*101
for _,g in curves.groupby(['cohort','method']):
 assert len(g)==101 and g.budget.iloc[-1]==g.n.iloc[0]
 assert np.allclose(g.found,g.recovery*g.plp)
 assert g.recovery.between(0,1).all() and (g.recovery.diff().dropna()>=-1e-12).all()
 assert all(int(z.budget)==math.ceil(z.fraction_specified*z.n) for z in g.itertuples())
c=pd.read_csv(A/'window_contrasts.tsv',sep='\t');assert len(c)==48 and set(c.family_size)=={48} and set(c.joint_valid_replicates)=={2000}
assert set(c.queue_fraction)=={.01,.05,.1,.2};assert np.allclose(c.difference,c.cq_recovery-c.baseline_recovery)
positive=c[c.joint95_low.gt(0)];assert len(positive)==1 and positive.iloc[0].cohort=='2020-2022_equal' and positive.iloc[0].queue_fraction==.1
v=pd.read_csv(A/'budget_yield.tsv',sep='\t');assert np.allclose(v.records_per_plp,v.budget/v.found)
assert set(v[v.budget.eq(500)].valid_replicates)=={2000};assert set(v[v.budget.eq(5000)].valid_replicates)=={1992}
d=pd.read_csv(A/'yield_contrasts.tsv',sep='\t');assert len(d)==4 and d.joint95_low.lt(0).all() and d.joint95_high.gt(0).all()
w=pd.read_csv(A/'weight_audit.tsv',sep='\t');assert w.groupby('partition').n.sum().to_dict()=={'train':9559,'validation':1688}
a=pd.read_csv(A/'review_encoding_audit.tsv',sep='\t');assert a.groupby('partition').n.sum().to_dict()=={'train':9559,'validation':1688};assert a[a.ReviewStatus.eq('no assertion criteria provided')].n.sum()==450
metrics=pd.read_csv(A/'fit_metrics.tsv',sep='\t');x=metrics[metrics.method.eq('CardioQueue')].set_index('cohort');assert x.loc['2020-2026_equal','plp_at500']==62 and x.loc['2024-2026_original_weighted','plp_at500']==22
assert x.loc['2020-2026_review_weighted_sensitivity','plp_at500']==62 and x.loc['2020-2026_review_weighted_sensitivity','plp_at5000']==167
for i,name in enumerate(['budget_yield','yield_contrasts','window_curves','window_contrasts','weight_audit','fit_metrics'],70):
 raw=pd.read_csv(A/(name+'.tsv'),sep='\t');pack=pd.read_csv(P/f'tables/Table_S{i}_{name}.tsv',sep='\t')
 if i==70:pack=pack[~pack.method.eq('random_expected_yield')]
 if i==74:pack=pack[raw.columns]
 pd.testing.assert_frame_equal(raw.reset_index(drop=True),pack.reset_index(drop=True),check_dtype=False,rtol=1e-12,atol=1e-12)
print('Issues 8–9 verified: frozen source hashes, six cohorts, paired families, ratios, weighting coverage/encoding, packaged aggregates')
