"""Verify the separate abstention bundle and its scientific denominators."""
from pathlib import Path
import csv,hashlib,json
import math
import pymupdf

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'analysis/secondary_abstention_20261115'

def rows(name):
 with (OUT/name).open(newline='') as stream:return list(csv.DictReader(stream,delimiter='\t'))

def close(a,b):assert math.isclose(float(a),float(b),rel_tol=1e-12,abs_tol=1e-12),(a,b)

def main():
 data=rows('Table_observed_outcomes_by_score_group.tsv');metrics=rows('Table_resolved_policy_metrics.tsv')
 assert len(data)==48 and len(metrics)==4
 categories=['later_plp','later_blb','still_vus','other_or_unavailable']
 totals={'later_plp':170,'later_blb':279,'still_vus':6934,'other_or_unavailable':316}
 for model in ['CardioQueue 226','No-AlphaGenome 210']:
  for policy in ['existing_0.5','fixed_0.1_0.9_abstention']:
   group=[r for r in data if r['model']==model and r['policy']==policy]
   assert sum(int(r['count']) for r in group)==7699
   count={(r['score_group'],r['observed_2026_class']):int(r['count']) for r in group}
   for category in categories:assert sum(count[(z,category)] for z in ['low','deferred','high'])==totals[category]
   for zone in ['low','deferred','high']:
    zone_rows=[r for r in group if r['score_group']==zone];n=sum(int(r['count']) for r in zone_rows)
    assert all(int(r['group_n'])==n for r in zone_rows)
    if n:close(sum(float(r['fraction_of_group']) for r in zone_rows),1)
   m=next(r for r in metrics if r['model']==model and r['policy']==policy)
   tp=count['high','later_plp'];fp=count['high','later_blb'];tn=count['low','later_blb'];fn=count['low','later_plp']
   dp=count['deferred','later_plp'];db=count['deferred','later_blb']
   assert tp+fn+dp==170 and tn+fp+db==279
   assert int(m['assigned_resolved_n'])+int(m['deferred_resolved_n'])==449
   close(m['accepted_only_accuracy'],(tp+tn)/(tp+fp+tn+fn))
   close(m['accepted_only_sensitivity'],tp/(tp+fn));close(m['accepted_only_specificity'],tn/(tn+fp))
   close(m['high_capture_of_all_later_plp'],tp/170);close(m['low_capture_of_all_later_blb'],tn/279)
   close(m['resolved_high_ppv'],tp/(tp+fp));close(m['resolved_low_npv'],tn/(tn+fn))
   assert int(m['deferred_later_plp'])==dp and int(m['deferred_later_blb'])==db
 for zone,counts in [('low',[2,232,668,32]),('deferred',[8,30,2252,221]),('high',[160,17,4014,63])]:
  selected=[r for r in data if r['model']=='CardioQueue 226' and r['policy']=='fixed_0.1_0.9_abstention' and r['score_group']==zone]
  assert [int(r['count']) for r in selected]==counts
 for name in ['CardioQueue 226','No-AlphaGenome 210']:
  pair=[r for r in metrics if r['model']==name]
  close(pair[0]['continuous_auroc_all_resolved'],pair[1]['continuous_auroc_all_resolved'])
  close(pair[0]['continuous_average_precision_all_resolved'],pair[1]['continuous_average_precision_all_resolved'])
 assert all(int(r['records_exactly_equal'])==0 for r in rows('Table_score_boundary_audit.tsv'))
 manifest=json.loads((OUT/'manifest.json').read_text())
 assert manifest['refitted'] is False
 assert hashlib.sha256((OUT/'protocol.json').read_bytes()).hexdigest()==manifest['protocol_sha256']
 for name,digest in manifest['output_sha256'].items():assert hashlib.sha256((OUT/name).read_bytes()).hexdigest()==digest
 for name,digest in json.loads((OUT/'artifact_manifest.json').read_text()).items():assert hashlib.sha256((OUT/name).read_bytes()).hexdigest()==digest
 for name in ['Figure_A_observed_outcome_groups.pdf','Figure_B_coverage_tradeoff.pdf']:
  doc=pymupdf.open(OUT/name);assert len(doc)==1
 print('Secondary abstention verified: all 7699 outcomes, coverage/deferral denominators, original baseline counts, frozen hashes and both figure PDFs')

if __name__=='__main__':main()
