"""Extract frozen ClinVar metadata; row-level caches stay local and ignored."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import compare_issue_01_baselines as core

OUT=core.PKG/'analysis/issues_02_03'
CACHE=core.BRANCH/'data/issues_02_03'
BASE=['#AlleleID','Assembly','ClinicalSignificance','ReviewStatus','NumberSubmitters','LastEvaluated','VariationID']
COORD=['Chromosome','PositionVCF','ReferenceAlleleVCF','AlternateAlleleVCF']


def broad_class(value):
    text=str(value).strip().lower().replace('_',' ')
    if not text or text=='nan' or 'conflict' in text:return None
    u,p,b='uncertain significance' in text,'pathogenic' in text,'benign' in text
    if u and not p and not b:return 'VUS'
    if p and not b and not u:return 'Pathogenic'
    if b and not p and not u:return 'Benign'
    return None


def stars(value):
    text=str(value).lower().replace('_',' ')
    if 'practice guideline' in text:return 4
    if 'expert panel' in text:return 3
    if 'multiple submitters' in text and 'no conflicts' in text:return 2
    if 'single submitter' in text or 'criteria provided' in text:return 1
    return 0


def parsed_dates(values):
    # No inference of first classification date from evaluation date.
    dates=pd.to_datetime(values,format='%b %d, %Y',errors='coerce')
    iso=pd.to_datetime(values,format='%Y-%m-%d',errors='coerce')
    return dates.fillna(iso)


def keys(chunk):
    pos=pd.to_numeric(chunk.PositionVCF,errors='coerce')
    valid=pos.notna() & pos.gt(0) & chunk.ReferenceAlleleVCF.notna() & chunk.AlternateAlleleVCF.notna()
    result=pd.Series('',index=chunk.index,dtype='object')
    result.loc[valid]=chunk.loc[valid,'Chromosome'].astype(str)+'-'+pos.loc[valid].astype(int).astype(str)+'-'+chunk.loc[valid,'ReferenceAlleleVCF'].astype(str)+'-'+chunk.loc[valid,'AlternateAlleleVCF'].astype(str)
    return result


def extract(path,allowed,bridge=None,current=False):
    columns=BASE+([] if bridge is not None else COORD)
    if current:columns+=['SCVsForAggregateGermlineClassification']
    parts=[]
    for chunk in pd.read_csv(path,sep='\t',usecols=columns,dtype=str,chunksize=250000):
        chunk=chunk[chunk.Assembly.eq('GRCh38')].copy()
        if bridge is not None:
            chunk['variant_id']=chunk['#AlleleID'].map(bridge)
        else:chunk['variant_id']=keys(chunk)
        sub=chunk[chunk.variant_id.isin(allowed)].copy()
        if len(sub):parts.append(sub)
    assert parts,path
    return pd.concat(parts,ignore_index=True).drop_duplicates()


def reduce_metadata(raw,allowed,year):
    data=raw.copy();data['broad']=data.ClinicalSignificance.map(broad_class)
    data['date']=parsed_dates(data.LastEvaluated)
    data['stars']=data.ReviewStatus.map(stars)
    data['submitters']=pd.to_numeric(data.NumberSubmitters,errors='coerce').where(lambda x:x.ge(1))
    rows=[]
    for key,g in data.groupby('variant_id',sort=False):
        classes=sorted(set(g.broad.dropna()))
        label=classes[0] if len(classes)==1 else None
        support=g[g.broad.eq(label)] if label is not None else g
        dates=support.date
        scvs=set()
        if 'SCVsForAggregateGermlineClassification' in support:
            for v in support.SCVsForAggregateGermlineClassification.dropna():
                scvs.update(str(v).replace(';',',').replace('|',',').split(','))
        rows.append(dict(variant_id=key,year=year,release_class=label,class_count=len(classes),raw_rows=len(g),support_rows=len(support),
            review_stars=int(support.stars.max()),number_submitters=support.submitters.max(),
            last_evaluated_min=dates.min(),last_evaluated_max=dates.max(),dated_support_rows=int(dates.notna().sum()),
            unknown_support_dates=int(dates.isna().sum()),distinct_support_dates=int(dates.nunique()),
            any_raw_conflict=bool(g.ClinicalSignificance.fillna('').str.lower().str.contains('conflict').any()),
            excluded_unmapped_class_rows=int(g.broad.isna().sum()),scv_ids=';'.join(sorted(v.strip() for v in scvs if v.strip()))))
    result=pd.DataFrame(rows)
    missing=sorted(allowed-set(result.variant_id))
    if missing:result=pd.concat([result,pd.DataFrame({'variant_id':missing,'year':year})],ignore_index=True)
    assert len(result)==len(allowed) and result.variant_id.is_unique
    return result


def main():
    CACHE.mkdir(parents=True,exist_ok=True);OUT.mkdir(exist_ok=True)
    _,q,_,_=core.load_historical();allowed=set(q.variant_id)
    archive=core.DATA/'datasets/clinvar/archive'
    path24=archive/'variant_summary_2024-01.txt.gz'
    raw24=extract(path24,allowed)
    bridge=raw24[['#AlleleID','variant_id']].drop_duplicates()
    bridge=bridge[~bridge['#AlleleID'].duplicated(False)&~bridge.variant_id.duplicated(False)]
    assert len(bridge)==7699
    bridge=bridge.set_index('#AlleleID').variant_id.to_dict()
    labels=core.read(core.BRANCH/'data/earlier_window_labels.tsv',['variant_id','class_2020','class_2022','class_2024']).set_index('variant_id')
    paths={2020:archive/'variant_summary_2020-01.txt.gz',2022:archive/'variant_summary_2022-01.txt.gz',2024:path24,2026:core.DATA/'datasets/clinvar/variant_summary.txt.gz'}
    results=[];coverage=[];reviews=[]
    for year in [2024,2020,2022,2026]:
        raw=raw24 if year==2024 else extract(paths[year],allowed,bridge if year==2020 else None,year==2026)
        metadata=reduce_metadata(raw,allowed,year)
        expected=q.set_index('variant_id').clinvar_current_class if year==2026 else labels[f'class_{year}']
        observed=metadata.set_index('variant_id').release_class.reindex(q.variant_id)
        reference=expected.reindex(q.variant_id)
        assert observed.fillna('__NONE__').eq(reference.fillna('__NONE__')).all(),f'Frozen label mismatch in {year}'
        metadata.to_csv(CACHE/f'metadata_{year}.tsv',sep='\t',index=False)
        results.append(metadata)
        coverage.append(dict(year=year,n=7699,source_matched=int(metadata.raw_rows.notna().sum()),binary=int(metadata.release_class.isin(['Pathogenic','Benign']).sum()),
            review_metadata=int(metadata.review_stars.notna().sum()),submitter_count_metadata=int(metadata.number_submitters.notna().sum()),
            dated=int(metadata.last_evaluated_max.notna().sum()),any_missing_support_date=int(metadata.unknown_support_dates.gt(0).sum()),
            distinct_support_dates=int(metadata.distinct_support_dates.gt(1).sum()),any_conflict_row=int(metadata.any_raw_conflict.fillna(False).sum()),
            scv_accessions_available=int(metadata.scv_ids.fillna('').ne('').sum()),submitter_identities_available=False))
        for status,g in raw.groupby('ReviewStatus',dropna=False):reviews.append(dict(year=year,raw_review_status=status,rows=len(g)))
        print(f'{year}: all7699 frozen labels reproduced; metadata cached locally',flush=True)
    pd.DataFrame(coverage).to_csv(OUT/'metadata_coverage.tsv',sep='\t',index=False)
    pd.DataFrame(reviews).to_csv(OUT/'raw_review_status_counts.tsv',sep='\t',index=False)
    manifest=dict(status='local ignored row caches; aggregate metadata coverage only',queue_n=7699,membership_sha256=core.digest_ids(q.variant_id),
        protocol_sha256=core.sha(OUT/'PROTOCOL.md'),code_sha256=core.sha(Path(__file__)),
        sources={str(p.relative_to(core.ROOT)):core.sha(p) for p in [*paths.values(),core.BRANCH/'data/earlier_window_labels.tsv']},
        caches={str(p.relative_to(core.ROOT)):core.sha(p) for p in CACHE.glob('metadata_*.tsv')},
        outputs={p.name:core.sha(p) for p in [OUT/'metadata_coverage.tsv',OUT/'raw_review_status_counts.tsv']})
    (OUT/'METADATA_MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')


if __name__=='__main__':main()
