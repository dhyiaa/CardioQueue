"""Verify frozen issue 6–7 aggregates and submission-table fidelity."""
from pathlib import Path
import csv,json,hashlib,math
p=Path(__file__).resolve().parents[1];a=p/'analysis/issues_06_07'
r=json.loads((a/'REPORT.json').read_text())
assert hashlib.sha256((p/'code/analyze_issues_06_07.py').read_bytes()).hexdigest()==r['source_code_sha256']
for fn,h in r['output_hashes'].items():assert hashlib.sha256((a/fn).read_bytes()).hexdigest()==h
rows=lambda f:list(csv.DictReader(f.open(),delimiter='\t'))
h=rows(a/'headline_intervals.tsv');assert len(h)==13
for z in h:
 assert int(z['genes'])==52
 assert int(z['valid_replicates'])==(4987 if z['endpoint'].endswith('_5000') else 5000)
 assert float(z['ci95_low'])<=float(z['estimate'])<=float(z['ci95_high'])
for i,n in [(65,'resolved_baselines'),(66,'consequence_composition'),(67,'af_composition'),(68,'headline_intervals')]:
 x=rows(a/(n+'.tsv'));y=rows(p/'tables'/f'Table_S{i}_{n}.tsv');assert len(x)==len(y)
 for left,right in zip(x,y):
  assert left.keys()==right.keys()
  for k in left:
   if left[k]!=right[k]:assert math.isclose(float(left[k]),float(right[k]),rel_tol=1e-12,abs_tol=1e-12)
assert r['adversarial_validation']['n']==449+6934
assert r['negative_control']['one_sided_p']==1/5001
print('Issues 6–7 source hashes, packaged aggregates, denominators, intervals and valid counts verified')
