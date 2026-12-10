"""Reconstruct historical eligibility and audit fixed-score errors; aggregates only."""
from pathlib import Path
import json,re,math
import numpy as np
import pandas as pd
from statistics import NormalDist
import compare_issue_01_baselines as core
from extract_issues_02_03_metadata import broad_class,keys
A=core.PKG/'analysis/issues_10_12';CACHE=core.BRANCH/'data/issues_10_12';Z=NormalDist().inv_cdf(.975)
def wilson(k,n):
 if not n:return (np.nan,np.nan)
 p=k/n;den=1+Z*Z/n;center=(p+Z*Z/(2*n))/den;half=Z*math.sqrt(p*(1-p)/n+Z*Z/(4*n*n))/den
 return (0. if k==0 else max(0,center-half)),(1. if k==n else min(1,center+half))
def collapsed(series):
 values=set(series.dropna());return next(iter(values)) if len(values)==1 else None

def errors():
 frames=[];private=[];groups=[]
 for cohort,loader in [('historical_2020',core.load_historical),('benchmark',core.load_benchmark)]:
  _,f,_,_=loader();full=f.copy();f=f[f.outcome.isin(['P','B'])].copy();f['error_type']=np.select([f.outcome.eq('B')&f.cq.ge(.5),f.outcome.eq('P')&f.cq.lt(.5)],['B_above_05','P_below_05'],default='correct')
  expected={'historical_2020':{'B_above_05':32,'P_below_05':2},'benchmark':{'B_above_05':30,'P_below_05':9}}[cohort]
  assert f[f.error_type.ne('correct')].error_type.value_counts().to_dict()==expected
  pf=f[f.error_type.ne('correct')].copy();pf['cohort']=cohort;private.append(pf[['cohort','variant_id','gene','consequence','outcome','cq','error_type']+(['external_sources'] if 'external_sources' in pf else [])])
  dimensions={'gene':{name:f.index[f.gene.eq(name)] for name in sorted(full.gene.unique())},'consequence':{name:f.index[f.consequence.eq(name)] for name in sorted(full.consequence.unique())}}
  if cohort=='historical_2020':dimensions['source']={'ClinVar historical reference':f.index}
  else:
   dimensions['source']={name:f.index[f.external_sources.fillna('').str.contains(key,regex=False)] for name,key in [('HiRO','legacy_hiro'),('eMERGE-III','legacy_emerge'),('CardioBoost source','legacy_cardioboost'),('SHaRe HCM','SHaRe_HCM_2026Q1'),('Fernandez-Falgueras cohort','Fernandez_Falgueras_PLOS_2024')]}
   assert set().union(*(set(v) for v in dimensions['source'].values()))==set(f.index)
  for dimension,levels in dimensions.items():
   for name,index in levels.items():
    g=f.loc[index];eligible_n=int(full[dimension].eq(name).sum()) if dimension in ['gene','consequence'] else len(full) if cohort=='historical_2020' else len(g);bn=int(g.outcome.eq('B').sum());pn=int(g.outcome.eq('P').sum());fp=int(g.error_type.eq('B_above_05').sum());fn=int(g.error_type.eq('P_below_05').sum());flo,fhi=wilson(fp,bn);nlo,nhi=wilson(fn,pn)
    groups.append(dict(cohort=cohort,dimension=dimension,group=name,n=len(g),eligible_n=eligible_n,plp=pn,blb=bn,false_positive=fp,false_negative=fn,true_positive=pn-fn,true_negative=bn-fp,false_positive_rate=fp/bn if bn else np.nan,fpr95_low=flo,fpr95_high=fhi,false_negative_rate=fn/pn if pn else np.nan,fnr95_low=nlo,fnr95_high=nhi,small_blb_n=bn<10,small_plp_n=pn<10,source_memberships_overlap=cohort=='benchmark' and dimension=='source'))
  frames.append(f)
 pd.concat(private,ignore_index=True).to_csv(CACHE/'private_error_records.tsv',sep='\t',index=False)
 d=pd.DataFrame(groups)
 for dimension in ['gene','consequence','source']:d[d.dimension.eq(dimension)].to_csv(A/f'errors_by_{dimension}.tsv',sep='\t',index=False)
 return frames[0]

def eligibility(q):
 panel=set(core.read(next((core.PKG/'tables').glob('Table_S13_*.tsv'))).gene.str.upper());assert len(panel)==60
 archive=core.DATA/'datasets/clinvar/archive';oldpath=archive/'variant_summary_2020-01.txt.gz';bridgepath=archive/'variant_summary_2024-01.txt.gz';current=core.DATA/'datasets/clinvar/variant_summary.txt.gz'
 summarypath=core.DATA/'results/model_performance/temporal_clinvar_2024/temporal_cohort_summary.json';summary=json.loads(summarypath.read_text());assert core.sha(current)==summary['current_file_sha256'],'Current archive differs from original evaluation snapshot'
 old=[]
 for ch in pd.read_csv(oldpath,sep='\t',usecols=['#AlleleID','Assembly','GeneSymbol','ClinicalSignificance'],dtype=str,chunksize=250000):old.append(ch[ch.Assembly.eq('GRCh38')])
 old=pd.concat(old,ignore_index=True);old['broad']=old.ClinicalSignificance.map(broad_class);old['panel']=old.GeneSymbol.fillna('').map(lambda x:bool(set(re.split(r'[;,|\s]+',x.upper()))&panel));baseclass=old.groupby('#AlleleID').broad.agg(collapsed)
 candidates=set(old.loc[old.panel&old.broad.eq('VUS'),'#AlleleID']);universe={a for a in candidates if baseclass.get(a)=='VUS'}
 matrixpath=core.DATA/'datasets/modeling/ready/modeling_table_temporal_clinvar_2024.tsv';matrix=core.read(matrixpath,['variant_id','primary_model_inclusion','clinvar_current_class','modeling_scope']);assert matrix.variant_id.is_unique;matrix=matrix.set_index('variant_id');allowed=set(matrix.index)
 pairs=[];valid24=set();present24=set()
 for ch in pd.read_csv(bridgepath,sep='\t',usecols=['#AlleleID','Assembly','Chromosome','PositionVCF','ReferenceAlleleVCF','AlternateAlleleVCF'],dtype=str,chunksize=250000):
  ch=ch[ch.Assembly.eq('GRCh38')].copy();present24.update(set(ch['#AlleleID'])&universe);ch['variant_id']=keys(ch);ch=ch[ch.variant_id.ne('')];valid24.update(set(ch['#AlleleID'])&universe);pairs.append(ch.loc[ch.variant_id.isin(allowed),['#AlleleID','variant_id']])
 pairs=pd.concat(pairs).drop_duplicates();inmatrix=set(pairs['#AlleleID']);bridge=pairs[~pairs['#AlleleID'].duplicated(False)];bridge=bridge[~bridge.variant_id.duplicated(False)];bridge=bridge.set_index('#AlleleID').variant_id
 # Reproduce all saved eligible records before restriction to baseline gene scope.
 savedlabels=core.read(core.BRANCH/'data/earlier_window_labels.tsv',['variant_id','class_2020']);savedq=set(savedlabels.loc[savedlabels.class_2020.eq('VUS'),'variant_id'])&set(matrix.index[matrix.primary_model_inclusion.eq('include')])
 selected=bridge[bridge.isin(savedq)];assert len(selected)==7699 and set(selected)==savedq
 assert all(baseclass.get(a)=='VUS' for a in selected.index)
 stages=[];sets={};remaining=candidates.copy();stages.append(dict(step=0,label='Panel alleles with a mapped VUS assertion',remaining=len(remaining),excluded=0));sets['baseline_class_ambiguity']=remaining-universe;remaining=universe.copy();stages.append(dict(step=1,label='Unambiguous baseline VUS class',remaining=len(remaining),excluded=len(sets['baseline_class_ambiguity'])))
 for i,(reason,label,keep) in enumerate([('no_valid_2024_coordinate','Valid 2024 coordinate link',valid24),('absent_later_matrix','Linked key in later modeling matrix',inmatrix),('ambiguous_bridge','Unambiguous matrix-conditional bridge',set(bridge.index)),('primary_model_exclusion','Primary-model inclusion',set(bridge.index[bridge.map(matrix.primary_model_inclusion).eq('include')]))],2):
  excluded=remaining-set(keep);sets[reason]=excluded;remaining-=excluded;stages.append(dict(step=i,label=label,remaining=len(remaining),excluded=len(excluded)))
 stages[2]['excluded_absent_2024_archive']=len(sets['no_valid_2024_coordinate']-present24)
 stages[2]['excluded_invalid_2024_coordinate']=len(sets['no_valid_2024_coordinate']&present24)
 scopekeys=bridge.reindex(sorted(sets['primary_model_exclusion'])).dropna()
 stages[5]['excluded_modeling_scope_counts']=json.dumps(matrix.loc[scopekeys,'modeling_scope'].fillna('__MISSING__').value_counts().to_dict())
 assert remaining==universe&set(selected.index)
 included=remaining;excluded=universe-included;outside=set(selected.index)-universe;assert len(included)+len(outside)==7699
 groups={'included_baseline_panel':included,'excluded_baseline_panel':excluded,'all_baseline_panel_vus':universe,'included_outside_baseline_panel':outside,'original_selected_queue':set(selected.index)}
 groups.update({reason:ids for reason,ids in sets.items() if reason!='baseline_class_ambiguity'})
 follow=universe|set(selected.index);parts=[]
 for ch in pd.read_csv(current,sep='\t',usecols=['#AlleleID','Assembly','ClinicalSignificance'],dtype=str,chunksize=250000):parts.append(ch[ch.Assembly.eq('GRCh38')&ch['#AlleleID'].isin(follow)])
 raw=pd.concat(parts);raw['broad']=raw.ClinicalSignificance.map(broad_class);states={};reasons={}
 for aid,g in raw.groupby('#AlleleID'):
  classes=set(g.broad.dropna());states[aid]=next(iter(classes)) if len(classes)==1 else 'other/unavailable';reasons[aid]='mixed_broad_classes' if len(classes)>1 else 'unmapped_current_class' if not classes else 'mapped'
 for aid in follow-set(states):states[aid]='other/unavailable';reasons[aid]='absent_current_archive'
 rates=[];other=[]
 for name,ids in groups.items():
  n=len(ids);counts=pd.Series([states[a] for a in ids],dtype='object').value_counts()
  row=dict(group=name,n=n,plp=int(counts.get('Pathogenic',0)),blb=int(counts.get('Benign',0)),still_vus=int(counts.get('VUS',0)),other_unavailable=int(counts.get('other/unavailable',0)))
  for c in ['plp','blb','still_vus','other_unavailable']:row[c+'_fraction']=row[c]/n if n else np.nan
  row['binary_resolution_fraction']=(row['plp']+row['blb'])/n if n else np.nan;rates.append(row)
  for reason in ['mixed_broad_classes','unmapped_current_class','absent_current_archive']:other.append(dict(group=name,reason=reason,n=sum(reasons[a]==reason for a in ids)))
 # Original matrix labels remain authoritative for paper anchors; record stable-ID discrepancies.
 reconciliation=[]
 for aid,key in selected.items():
  original=matrix.loc[key,'clinvar_current_class'];original=original if original in ['Pathogenic','Benign','VUS'] else 'other/unavailable';reconciliation.append((original,states[aid]))
 rec=pd.DataFrame(reconciliation,columns=['original_exact_key_outcome','stable_alleleid_outcome']).value_counts().rename('n').reset_index();assert rec.n.sum()==7699
 rawother=raw[raw['#AlleleID'].map(states).eq('other/unavailable')].copy();rawother['scope']=np.where(rawother['#AlleleID'].isin(included),'included_panel',np.where(rawother['#AlleleID'].isin(excluded),'excluded_panel','included_outside_panel'))
 status=rawother.drop_duplicates(['#AlleleID','ClinicalSignificance']).groupby(['scope','ClinicalSignificance'],dropna=False).size().reset_index(name='allele_status_memberships')
 for name,data in [('eligibility_flow',pd.DataFrame(stages)),('resolution_by_eligibility',pd.DataFrame(rates)),('other_unavailable_reasons',pd.DataFrame(other)),('outcome_reconciliation',rec),('other_raw_statuses',status)]:data.to_csv(A/(name+'.tsv'),sep='\t',index=False)
 local=pd.DataFrame({'alleleid':list(follow)});local['group']=local.alleleid.map(lambda a:'included_panel' if a in included else 'excluded_panel' if a in excluded else 'included_outside_panel');local['stable_id_outcome']=local.alleleid.map(states);local['exclusion_reason']=local.alleleid.map({a:r for r,ids in sets.items() for a in ids});local.to_csv(CACHE/'private_eligibility_audit.tsv',sep='\t',index=False)
 core.SOURCES.update([oldpath,bridgepath,current,summarypath]);return dict(panel_genes=60,baseline_vus=len(universe),included_panel=len(included),excluded_panel=len(excluded),included_outside_panel=len(outside),selected_total=7699)

def main():
 A.mkdir(exist_ok=True);CACHE.mkdir(parents=True,exist_ok=True);h=errors();counts=eligibility(h)
 manifest=dict(status='descriptive retrospective audits; frozen models unchanged',counts=counts,source_sha256={str(p.relative_to(core.ROOT)):core.sha(p) for p in sorted(core.SOURCES)},code_sha256=core.sha(Path(__file__)),protocol_sha256=core.sha(A/'PROTOCOL.md'),output_sha256={p.name:core.sha(p) for p in A.glob('*.tsv')})
 (A/'MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n');print(json.dumps(counts),flush=True)
if __name__=='__main__':main()
