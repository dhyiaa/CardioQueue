"""Audit legacy review-status substring encoding without exposing variant rows."""
import pandas as pd
import numpy as np
from sklearn.model_selection import train_test_split
from compare_issue_01_baselines import DATA,BRANCH,PKG,sha
from extract_issues_02_03_metadata import keys,stars

def main():
 f=pd.read_csv(DATA/'datasets/modeling/ready/modeling_table_temporal_clinvar_2024.tsv',sep='\t',usecols=['variant_id','primary_model_inclusion']).merge(pd.read_csv(BRANCH/'data/earlier_window_labels.tsv',sep='\t'),on='variant_id',validate='one_to_one')
 f=f[f.primary_model_inclusion.eq('include')&f.class_2020.isin(['Benign','Pathogenic'])]
 ti,vi=train_test_split(f.index,test_size=.15,random_state=20260702,stratify=f.class_2020);allowed=set(f.variant_id);parts=[]
 for c in pd.read_csv(DATA/'datasets/clinvar/archive/variant_summary_2024-01.txt.gz',sep='\t',usecols=['#AlleleID','Assembly','Chromosome','PositionVCF','ReferenceAlleleVCF','AlternateAlleleVCF'],chunksize=250000,low_memory=False):
  c=c[c.Assembly.eq('GRCh38')].copy();c['variant_id']=keys(c);parts.append(c.loc[c.variant_id.isin(allowed),['#AlleleID','variant_id']])
 bridge=pd.concat(parts).drop_duplicates();bridge=bridge[~bridge['#AlleleID'].duplicated(keep=False)];bridge=bridge[~bridge.variant_id.duplicated(keep=False)];assert len(bridge)==len(f)
 parts=[]
 for c in pd.read_csv(DATA/'datasets/clinvar/archive/variant_summary_2020-01.txt.gz',sep='\t',usecols=['#AlleleID','Assembly','ReviewStatus'],chunksize=250000,low_memory=False):parts.append(c[c.Assembly.eq('GRCh38')&c['#AlleleID'].isin(bridge['#AlleleID'])])
 m=pd.concat(parts).merge(bridge,on='#AlleleID',validate='many_to_one').drop_duplicates(['variant_id','ReviewStatus']);m['partition']=np.where(m.variant_id.isin(f.loc[ti,'variant_id']),'train','validation');m['legacy_code']=m.ReviewStatus.map(stars)
 out=m.groupby(['partition','ReviewStatus','legacy_code'],dropna=False).size().reset_index(name='n')
 out.to_csv(PKG/'analysis/issues_08_09/review_encoding_audit.tsv',sep='\t',index=False)
 print(out.to_string(index=False))
if __name__=='__main__':main()
