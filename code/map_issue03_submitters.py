"""Project public SCV accession owners onto frozen outcomes; never import new labels."""
import datetime,json,re,subprocess,time,urllib.parse
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
import pandas as pd
import compare_issue_01_baselines as core
from extract_issues_02_03_metadata import CACHE
from analyze_issues_02_03 import auc,bands,COMPS,OUT,REPS


def owner_rows(xml_path,allowed_scvs):
    root=ET.parse(xml_path).getroot();rows=[]
    for assertion in root.findall('.//ClinicalAssertion'):
        acc=assertion.find('ClinVarAccession')
        if acc is None or acc.get('Accession') not in allowed_scvs:continue
        # Accession/organization linkage only. No assertion labels/text imported.
        rows.append(dict(scv=acc.get('Accession'),org_id=acc.get('OrgID'),org_name=acc.get('SubmitterName')))
    return rows


def main():
    cache=CACHE/'vcv_owners';cache.mkdir(exist_ok=True)
    metadata=pd.read_csv(CACHE/'metadata_2026.tsv',sep='\t');metadata=metadata[metadata.release_class.isin(['Pathogenic','Benign'])]
    assert len(metadata)==449
    source=core.DATA/'datasets/clinvar/interim/clinvar_cardiogenetics_modeling_slice.tsv'
    public=pd.read_csv(source,sep='\t',usecols=['variant_id','variation_id'],dtype=str).drop_duplicates()
    ids=metadata[['variant_id']].merge(public,on='variant_id',validate='one_to_one');assert len(ids)==449
    links=[]
    for _,r in metadata.iterrows():
        tokens=re.findall(r'\bSCV\d+(?:\.\d+)?\b',str(r.scv_ids));assert tokens and all('.' not in t for t in tokens)
        links.extend(dict(variant_id=r.variant_id,scv=t) for t in tokens)
    links=pd.DataFrame(links).drop_duplicates();scvs=set(links.scv);records=[]
    keys=sorted(set(ids.variation_id),key=int);retrieval=[]
    for start in range(0,len(keys),25):
        path=cache/f'batch_{start//25:03}.xml'
        query={'db':'clinvar','rettype':'vcv','id':','.join(keys[start:start+25]),'is_variationid':'true'}
        if not path.exists():
            url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?'+urllib.parse.urlencode(query)
            response=subprocess.run(['curl','-sSL','--fail','--retry','2','--max-time','60',url,'-o',str(path)],capture_output=True,text=True)
            assert response.returncode==0,f'Public VCV retrieval failed for batch{start//25}: {response.stderr[:100]}'
            ET.parse(path);time.sleep(.4)
        records.extend(owner_rows(path,scvs));retrieval.append(dict(batch=start//25,records_requested=len(keys[start:start+25]),sha256=core.sha(path)))
        print(f'Public owner mapping batch{start//25+1}/{(len(keys)+24)//25}',flush=True)
    mapping=pd.DataFrame(records).drop_duplicates();assert len(mapping)>0
    ambiguous=mapping.groupby('scv').org_id.nunique();bad=set(ambiguous[ambiguous>1].index)
    mapping=mapping[~mapping.scv.isin(bad)].dropna(subset=['org_id','org_name']).drop_duplicates('scv')
    matched=links.merge(mapping,on='scv',how='left',validate='many_to_one')
    matched.to_csv(cache/'local_accession_owner_mapping.tsv',sep='\t',index=False)
    members=matched.dropna(subset=['org_id'])[['variant_id','org_id','org_name']].drop_duplicates(['variant_id','org_id'])
    _,f,w,_=core.load_historical();tr,f,w,_=core.load_historical();scores,_=core.baseline_scores(tr,f,w)
    methods={'CardioQueue':f.cq.to_numpy(),**{c:scores[c] for c in COMPS}}
    labels=f.clinvar_current_class.fillna('Other').to_numpy();codes,genes=pd.factorize(f.gene,sort=True);rng=np.random.default_rng(20261221)
    weights=np.array([np.bincount(rng.integers(len(genes),size=len(genes)),minlength=len(genes))[codes] for _ in range(REPS)],dtype=np.int16)
    sizes=members.groupby('org_id').variant_id.nunique().sort_index().sort_values(ascending=False,kind='stable')
    top=set(sizes.head(5).index);rows=[];contrasts=[];samples=[]
    for org in sizes.index:
        owned=members[members.org_id.eq(org)];mask=f.variant_id.isin(owned.variant_id).to_numpy();sub=f.loc[mask];p=int(sub.outcome.eq('P').sum());b=int(sub.outcome.eq('B').sum())
        eligible=org in top and min(p,b)>=10 and sub.gene.nunique()>=5;values={};points={}
        for method,score in methods.items():
            points[method]=auc(score[mask],labels[mask],np.ones(mask.sum()))
            if eligible:values[method]=np.array([auc(score[mask],labels[mask],ww) for ww in weights[:,mask]])
            low,high=np.nanquantile(values[method],[.025,.975]) if eligible else (np.nan,np.nan)
            rows.append(dict(org_id=org,org_name=owned.org_name.iloc[0],method=method,n=int(mask.sum()),genes=sub.gene.nunique(),plp=p,blb=b,
                top_five_by_membership=org in top,inference_eligible=eligible,resolved_auroc=points[method],ci95_low=low,ci95_high=high,
                valid_replicates=int(np.isfinite(values[method]).sum()) if eligible else 0))
        if eligible:
            for comp in COMPS:
                dif=values['CardioQueue']-values[comp];lo,hi=np.nanquantile(dif,[.025,.975]);r=dict(org_id=org,org_name=owned.org_name.iloc[0],comparator=comp,n=int(mask.sum()),plp=p,blb=b,
                    difference=points['CardioQueue']-points[comp],ci95_low=lo,ci95_high=hi,valid_replicates=int(np.isfinite(dif).sum()))
                contrasts.append(r);samples.append(dif)
    audit=bands(contrasts,samples)
    pd.DataFrame(rows).to_csv(OUT/'submitter_owner_metrics.tsv',sep='\t',index=False)
    pd.DataFrame(contrasts).to_csv(OUT/'submitter_owner_comparisons.tsv',sep='\t',index=False)
    coverage=dict(resolved_reference_n=449,frozen_scv_accessions=len(scvs),versioned_frozen_accessions=0,
        matched_accessions=int(mapping.scv.nunique()),matched_resolved_alleles=int(members.variant_id.nunique()),
        completely_mapped_resolved_alleles=int(matched.groupby('variant_id').org_id.apply(lambda s:s.notna().all()).sum()),
        ambiguous_accessions_excluded=len(bad),organizations=len(sizes),memberships=len(members),
        assertion_evidence_reconstruction_possible=False,scope='Contemporary organization identities linked by frozen unversioned SCV accession; frozen reference labels retained.')
    (OUT/'SUBMITTER_MANIFEST.json').write_text(json.dumps(dict(retrieved_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),coverage=coverage,
        comparator_family=audit,protocol_sha256=core.sha(OUT/'SUBMITTER_PROTOCOL.md'),code_sha256=core.sha(Path(__file__)),batches=retrieval,
        sources={str(p.relative_to(core.ROOT)):core.sha(p) for p in [source,CACHE/'metadata_2026.tsv',Path(__file__).with_name('analyze_issues_02_03.py')]},
        outputs={name:core.sha(OUT/name) for name in ['submitter_owner_metrics.tsv','submitter_owner_comparisons.tsv']}),indent=2)+'\n')
    print('Submitter identities assessed without importing contemporary labels',flush=True)


if __name__=='__main__':main()
