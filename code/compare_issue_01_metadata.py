"""Baseline-dated metadata policies; aggregate-only separate issue-1 amendment."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from compare_issue_01_baselines import ROOT,DATA,BRANCH,OUT,Ranking,sha,digest_ids


def main():
    matrix=DATA/'datasets/modeling/ready/modeling_table_temporal_clinvar_2024.tsv'
    labels=BRANCH/'data/earlier_window_labels.tsv'
    a20=DATA/'datasets/clinvar/archive/variant_summary_2020-01.txt.gz'
    a24=DATA/'datasets/clinvar/archive/variant_summary_2024-01.txt.gz'
    f=pd.read_csv(matrix,sep='\t',usecols=['variant_id','primary_model_inclusion','clinvar_current_class'])
    f=f.merge(pd.read_csv(labels,sep='\t',usecols=['variant_id','class_2020']),on='variant_id',validate='one_to_one')
    f=f[f.primary_model_inclusion.eq('include')&f.class_2020.eq('VUS')].reset_index(drop=True)
    assert len(f)==7699
    allowed=set(f.variant_id);parts=[]
    cols=['#AlleleID','Assembly','Chromosome','PositionVCF','ReferenceAlleleVCF','AlternateAlleleVCF']
    for chunk in pd.read_csv(a24,sep='\t',usecols=cols,chunksize=250000,low_memory=False):
        chunk=chunk[chunk.Assembly.eq('GRCh38')].copy()
        pos=pd.to_numeric(chunk.PositionVCF,errors='coerce')
        chunk=chunk[pos.notna()&chunk.ReferenceAlleleVCF.notna()&chunk.AlternateAlleleVCF.notna()].copy()
        chunk['variant_id']=chunk.Chromosome.astype(str)+'-'+pos.loc[chunk.index].astype(int).astype(str)+'-'+chunk.ReferenceAlleleVCF.astype(str)+'-'+chunk.AlternateAlleleVCF.astype(str)
        parts.append(chunk.loc[chunk.variant_id.isin(allowed),['#AlleleID','variant_id']])
    bridge=pd.concat(parts).drop_duplicates()
    bridge=bridge[~bridge['#AlleleID'].duplicated(keep=False)]
    bridge=bridge[~bridge.variant_id.duplicated(keep=False)]
    assert len(bridge)==7699
    parts=[]
    cols=['#AlleleID','Assembly','ReviewStatus','NumberSubmitters','ClinicalSignificance']
    for chunk in pd.read_csv(a20,sep='\t',usecols=cols,chunksize=250000,low_memory=False):
        parts.append(chunk[chunk.Assembly.eq('GRCh38')&chunk['#AlleleID'].isin(bridge['#AlleleID'])])
    metadata=pd.concat(parts).merge(bridge,on='#AlleleID',validate='many_to_one')
    review=metadata.ReviewStatus.fillna('').str.lower()
    def stars(v):
        if 'practice guideline' in v:return 4
        if 'expert panel' in v:return 3
        if 'multiple submitters' in v and 'no conflicts' in v:return 2
        if 'criteria provided' in v and 'no assertion criteria' not in v:return 1
        if v:return 0
        return np.nan
    metadata['stars']=review.map(stars)
    metadata['submitters']=pd.to_numeric(metadata.NumberSubmitters,errors='coerce').where(lambda x:x.ge(0))
    metadata['conflict']=metadata.ClinicalSignificance.fillna('').str.lower().str.contains('conflict').astype(float)
    reduced=metadata.groupby('variant_id',as_index=False).agg(stars=('stars','max'),submitters=('submitters','max'),conflict=('conflict','max'))
    f=f.merge(reduced,on='variant_id',how='left',validate='one_to_one');assert f.stars.notna().sum()==7699
    rows=[]
    for name,score in [('Fewest_submitters_first',-f.submitters),('Most_submitters_first',f.submitters),('Lowest_review_status_first',-f.stars),('Baseline_conflict_first',f.conflict)]:
        for target,label in [('P','Pathogenic'),('B','Benign')]:
            y=f.clinvar_current_class.eq(label).to_numpy()
            rank=Ranking(score,y,'high',True)
            for k in [100,500,1000,2500,5000]:
                est,lo,hi=rank.at(np.ones(len(f)),k)
                rows.append(dict(policy=name,target=target,n=len(f),metadata_available=int(np.isfinite(score).sum()),budget=k,
                    found_expected=est,tie_min=lo,tie_max=hi,target_total=int(y.sum()),recovery=est/y.sum(),
                    random_expected=k*y.mean()))
    pd.DataFrame(rows).to_csv(OUT/'metadata_policies.tsv',sep='\t',index=False)
    status=metadata.groupby('ReviewStatus',dropna=False).size().to_dict()
    manifest={'status':'post hoc baseline-date operational policies; identical ordering for both outcomes; not actual usual care',
        'queue_n':len(f),'membership_sha256':digest_ids(f.variant_id),'available_counts':f[['stars','submitters','conflict']].notna().sum().to_dict(),
        'baseline_conflict_records':int(f.conflict.sum()),'raw_review_status_rows':status,
        'sources':{str(p.relative_to(ROOT)):sha(p) for p in [matrix,labels,a20,a24,Path(__file__)]},
        'output_sha256':sha(OUT/'metadata_policies.tsv'),'protocol_sha256':sha(OUT/'PROTOCOL.md')}
    (OUT/'METADATA_MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(pd.DataFrame(rows).query('budget==500')[['policy','target','found_expected','tie_min','tie_max']].to_string(index=False))


if __name__=='__main__':main()
