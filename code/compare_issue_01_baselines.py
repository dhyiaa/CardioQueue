#!/usr/bin/env python3
"""Issue 1, frozen CardioQueue versus prespecified exploratory baselines.

Writes aggregates only. See analysis/issue_01_baselines/PROTOCOL.md.
"""
import hashlib
import importlib.metadata
import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
from catboost import CatBoostClassifier, Pool
from sklearn.compose import ColumnTransformer
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import train_test_split
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler
from sklearn.metrics import roc_auc_score, average_precision_score

ROOT = Path(__file__).resolve().parents[2]
PKG = ROOT / 'main_cardioqueue'
OUT = PKG / 'analysis/issue_01_baselines'
DATA = ROOT / 'data_and_results'
BRANCH = DATA / 'alphagenome branch'
SEED = 20261130
REPS = 2000
SOURCES = set()
HIGH = {'frameshift_variant','stop_gained','splice_donor_variant','splice_acceptor_variant','start_lost','stop_lost'}
MODERATE = {'missense_variant','inframe_deletion','inframe_insertion','protein_altering_variant'}
LOW = {'synonymous_variant','splice_region_variant'}
ANN = ['variant_id','primary_gene','vep_worst_consequence','vep_any_missense','gnomad_final_status',
       'gnomad_final_popmax_af','revel_score','cadd_phred','alphamissense_direct_score',
       'alphamissense_dbnsfp_score','vep_hgvsc','vep_hgvsp']
SPLICE = ['vep_SpliceAI_pred_DS_'+x for x in ['AG','AL','DG','DL']]


def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''): h.update(block)
    return h.hexdigest()


def read(p, cols=None):
    SOURCES.add(Path(p))
    return pd.read_csv(p,sep='\t',usecols=cols,low_memory=False)


def digest_ids(ids): return hashlib.sha256('\n'.join(sorted(map(str,ids))).encode()).hexdigest()


def number(value):
    """Maximum finite numeric transcript value; no extraction from embedded text."""
    if pd.isna(value): return np.nan
    vals=[]
    for part in re.split(r'[;,|&]',str(value)):
        try:
            v=float(part)
            if np.isfinite(v): vals.append(v)
        except ValueError: pass
    return max(vals) if vals else np.nan


def bounded(s, upper=1):
    v=s.map(number).astype(float)
    return v.where(v.ge(0) & v.le(upper))


def annotate(frame):
    f=frame.copy()
    f['gene']=f.primary_gene.fillna('__UNKNOWN__').str.upper()
    f['consequence']=f.vep_worst_consequence.fillna('__MISSING__')
    f['severity']=f.consequence.map(lambda x:3 if x in HIGH else 2 if x in MODERATE else 1 if x in LOW else 0)
    f['af']=bounded(f.gnomad_final_popmax_af).where(f.gnomad_final_status.eq('observed'))
    f.loc[f.gnomad_final_status.eq('confirmed_absent'),'af']=0.0
    f['af_missing']=f.af.isna().astype(float)
    f['logaf']=np.log10(f.af.clip(lower=1e-8))
    f['revel']=bounded(f.revel_score)
    f['cadd']=bounded(f.cadd_phred,upper=np.inf)
    f['am_direct']=bounded(f.alphamissense_direct_score)
    f['am_fallback']=f.am_direct.fillna(bounded(f.alphamissense_dbnsfp_score))
    delta=pd.concat([bounded(f[c]) for c in SPLICE],axis=1)
    f['spliceai']=delta.max(axis=1).where(delta.notna().all(axis=1))
    snv=f.variant_id.str.split('-').map(lambda x:len(x)==4 and len(x[2])==1 and len(x[3])==1)
    f['missense_snv']=f.vep_any_missense.astype(str).str.lower().eq('true') & snv
    f['splice_related']=f.consequence.str.contains('splice',regex=False)
    return f


def baseline_scores(train, test, weights):
    assert len(train)==len(weights) and not set(train.variant_id)&set(test.variant_id)
    tr=train.assign(w=weights,wy=np.asarray(weights)*train.y.to_numpy())
    global_prior=(tr.wy.sum()+1)/(tr.w.sum()+2)
    gp=tr.groupby('gene')[['w','wy']].sum()
    gp['p']=(gp.wy+1)/(gp.w+2)
    gene=test.gene.map(gp.p).fillna(global_prior).to_numpy()
    cells=tr.groupby(['gene','consequence'])[['w','wy']].sum()
    cells['p']=(cells.wy+10*cells.index.get_level_values(0).map(gp.p))/(cells.w+10)
    cell=np.array([cells.p.get((g,c),p) for g,c,p in zip(test.gene,test.consequence,gene)])
    scores={'gene_prior':gene,'gene_consequence_prior':cell,'consequence_rule':test.severity.to_numpy(float),
            'frequency':-test.af.to_numpy(float)}
    # Lexicographic consequence then rarity. Equal AF within a tier stays tied.
    known=test.af.notna()
    tuples=list(zip(test.severity,-test.af.fillna(np.inf)))
    keys={key:i for i,key in enumerate(sorted(set(tuples)))}
    scores['consequence_frequency']=np.array([keys[k] for k in tuples],float)
    # For complete cases, use the same rule; missingness policy is separate.
    scores['consequence_frequency_complete']=np.where(known,scores['consequence_frequency'],np.nan)
    for cats,name in [(['consequence'],'logistic_consequence_frequency'),(['gene','consequence'],'logistic_gene_consequence_frequency')]:
        transformer=ColumnTransformer([
            ('categories',OneHotEncoder(handle_unknown='ignore'),cats),
            ('logaf',make_pipeline(SimpleImputer(strategy='median'),StandardScaler()),['logaf']),
            ('missing','passthrough',['af_missing'])])
        model=make_pipeline(transformer,LogisticRegression(C=1,max_iter=2000,solver='lbfgs'))
        model.fit(train,train.y,logisticregression__sample_weight=weights)
        scores[name]=model.predict_proba(test)[:,1]
    return scores,{'training_n':len(tr),'training_positive':int(tr.y.sum()),'weight_sum':float(tr.w.sum()),
        'training_id_sha256':digest_ids(tr.variant_id),'test_id_sha256':digest_ids(test.variant_id),
        'unseen_gene_records':int((~test.gene.isin(gp.index)).sum()),
        'raw_evaluation_gene_groups':int(test.primary_gene.nunique()),'case_normalized_evaluation_gene_groups':int(test.gene.nunique())}


class Ranking:
    """Weighted tie blocks permit exact expected yields with cluster multiplicities."""
    def __init__(self, score, target, direction='high', missing_last=False, severity=None):
        s=np.asarray(score,float)
        missing=~np.isfinite(s)
        if not missing_last: assert not missing.any()
        value=np.where(missing,0,s)
        signed=-value if direction=='high' else value
        if severity is None:
            keys=list(zip(missing.astype(int),signed))
        else:
            sev=np.asarray(severity)
            keys=list(zip(-sev if direction=='high' else sev,missing.astype(int),signed))
        self.order=np.array(sorted(range(len(s)),key=keys.__getitem__))
        ordered=[keys[i] for i in self.order]
        self.starts=np.array([i for i,k in enumerate(ordered) if i==0 or k!=ordered[i-1]])
        self.target=np.asarray(target,float)[self.order]

    def blocks(self,weights):
        w=np.asarray(weights)[self.order]
        n=np.add.reduceat(w,self.starts)
        t=np.add.reduceat(w*self.target,self.starts)
        keep=n>0
        return n[keep],t[keep]

    def at(self,weights,k):
        n,t=self.blocks(weights)
        if k<=0 or k>n.sum(): return (np.nan,)*3
        end=np.cumsum(n); j=int(np.searchsorted(end,k,side='left'))
        before=end[j]-n[j]; taken=k-before; prior=t[:j].sum()
        expected=prior+taken*t[j]/n[j]
        return expected,prior+max(0,taken-(n[j]-t[j])),prior+min(taken,t[j])

    def auc(self,weights):
        # descending score; positive versus lower-scoring negatives plus half ties
        n,p=self.blocks(weights); neg=n-p
        if p.sum()==0 or neg.sum()==0: return np.nan
        lower=neg.sum()-np.cumsum(neg)
        return float(np.sum(p*(lower+.5*neg))/(p.sum()*neg.sum()))


def self_checks():
    r=Ranking([1,1,0],[1,0,0]); assert r.at(np.ones(3),1)==(.5,0,1)
    assert r.at([2,1,1],1)[0]==2/3
    assert abs(r.auc(np.ones(3))-.75)<1e-12
    assert number('0.1;.;0.8')==.8 and np.isnan(number('.'))
    # Unknown AF is last in both directions.
    for d in ['high','low']:
        assert Ranking([np.nan,-.1,-.2],[0,0,1],d,True).order[-1]==0


def load_historical():
    schema_path=PKG/'analysis/feature_schema.json'; SOURCES.add(schema_path)
    schema=json.loads(schema_path.read_text()); ag=[c for c in schema['features'] if c.startswith('ag_')]
    cols=set(ANN+SPLICE+schema['features']+['primary_model_inclusion','clinvar_current_class'])-set(ag)
    f=read(DATA/'datasets/modeling/ready/modeling_table_temporal_clinvar_2024.tsv',lambda c:c in cols)
    f=f.merge(read(BRANCH/'data/earlier_window_labels.tsv'),on='variant_id',validate='one_to_one')
    f=f[f.primary_model_inclusion.eq('include')].copy()
    binary=f.class_2020.isin(['Benign','Pathogenic'])
    train,val=train_test_split(f.index[binary],test_size=.15,random_state=20260702,
                              stratify=f.loc[binary,'class_2020'])
    assert len(train)==9559 and len(val)==1688
    tr=annotate(f.loc[train].copy()); tr['y']=tr.class_2020.eq('Pathogenic').astype(int)
    q=f[f.class_2020.eq('VUS')].copy().reset_index(drop=True)
    assert len(q)==7699 and q.variant_id.is_unique
    extras=read(BRANCH/'data/alphagenome_features.tsv',['variant_id','primary_gene']+ag)
    q=q.merge(extras,on=['variant_id','primary_gene'],how='left',validate='one_to_one')
    for c in ag:
        if c.startswith('ag_available_'): q[c]=q[c].fillna(0).astype(int)
    for c in schema['categorical_features']: q[c]=q[c].astype('string').fillna('__MISSING__').astype(str)
    for c in schema['numeric_features']: q[c]=pd.to_numeric(q[c],errors='coerce')
    path=BRANCH/'data/earlier_window_models/2020_2026_226.cbm'; SOURCES.add(path)
    frozen_path=PKG/'analysis/earlier_window_exploratory_manifest.json'; SOURCES.add(frozen_path)
    frozen=json.loads(frozen_path.read_text())
    expected=next(x['model_sha256'] for x in frozen['models'] if x['window']=='2020-2026' and x['model']=='CardioQueue 226')
    assert sha(path)==expected
    m=CatBoostClassifier();m.load_model(path)
    q['cq']=m.predict_proba(Pool(q[schema['features']],cat_features=schema['categorical_features']))[:,1]
    q['outcome']=q.clinvar_current_class.map({'Pathogenic':'P','Benign':'B','VUS':'V'}).fillna('O')
    q=annotate(q)
    assert q.outcome.value_counts().to_dict()=={'V':6934,'O':316,'B':279,'P':170}
    tie=np.random.default_rng(42).random(len(q))
    for sign,target,expected in [(-1,'P',62),(1,'B',177)]:
        assert (q.outcome.to_numpy()[np.lexsort((tie,sign*q.cq))[:500]]==target).sum()==expected
    resolved=q.outcome.isin(['P','B']); y=q.loc[resolved,'outcome'].eq('P');pred=q.loc[resolved,'cq'].ge(.5)
    assert (int((y&pred).sum()),int((y&~pred).sum()),int((~y&pred).sum()),int((~y&~pred).sum()))==(168,2,32,247)
    return tr,q,np.ones(len(tr)),{'validation_n':len(val),'validation_id_sha256':digest_ids(f.loc[val,'variant_id'])}


def load_benchmark():
    ev=read(BRANCH/'predictions/category_ablation_v1/predictions_ordinary.tsv')
    ann=read(DATA/'datasets/external_validation_candidates/expanded_external_2026/modeling_table_expanded_external_annotated.tsv',ANN+SPLICE)
    assert ann.variant_id.is_unique
    f=ev[['variant_id','outcome','score_c4_plus_context_with_ag','external_sources']].merge(ann,on='variant_id',validate='one_to_one')
    assert len(f)==775 and f.outcome.eq('later_pathogenic').sum()==436
    f['outcome']=f.outcome.map({'later_pathogenic':'P','later_benign':'B'})
    assert f.outcome.notna().all()
    f['cq']=f.score_c4_plus_context_with_ag
    assert abs(roc_auc_score(f.outcome.eq('P'),f.cq)-.9868203837514546)<1e-12
    y=f.outcome.eq('P');p=f.cq.ge(.5)
    assert (int((y&p).sum()),int((y&~p).sum()),int((~y&p).sum()),int((~y&~p).sum()))==(427,9,30,309)
    saved=read(DATA/'results/models/cardioqueue_v1_expanded_external_2026_public300/primary_binary_predictions_split_source_heldout.tsv')
    quarantine=saved[~saved.split_source_heldout.isin(['train','validation'])]
    assert len(quarantine)==1233 and not set(f.variant_id)-set(quarantine.variant_id)
    assert saved.split_source_heldout.eq('validation').sum()==6317
    saved=saved[saved.split_source_heldout.eq('train')].copy()
    assert len(saved)==35796 and saved.variant_id.is_unique
    tr=saved[['variant_id','y_true','sample_weight']].merge(ann,on='variant_id',validate='one_to_one')
    assert len(tr)==35796
    tr['y']=tr.y_true.astype(int)
    return annotate(tr),annotate(f),tr.sample_weight.to_numpy(),{}


def cardioboost(f):
    path=DATA/'results/model_performance/cardioboost_matched_benchmark/tables/hgvs_cdot_pdot_cardioBoost_matched_benchmark.tsv'
    d=read(path)
    d=d[d.split_source_heldout.str.startswith('external_') & d.protein_concordant.eq(True)].copy()
    # Retained mapping is deliberately limited to the prior strict mapping inventory.
    d=d.merge(f[['variant_id','gene','vep_hgvsc','vep_hgvsp','missense_snv','af']],on='variant_id',validate='many_to_one',suffixes=('_old','_now'))
    if len(d)==0: return pd.DataFrame(columns=['variant_id','score','training_match','hiro_linked','panels'])
    for field in ['vep_hgvsc','vep_hgvsp']:
        assert d[field+'_old'].fillna('').eq(d[field+'_now'].fillna('')).all()
    assert d.primary_gene.str.upper().eq(d.gene).all()
    d=d[d.missense_snv & d.af.lt(.001)].copy()
    keypath=BRANCH/'data/issue_01/cardioboost_training_keys.txt'; SOURCES.add(keypath)
    keys=set(keypath.read_text().splitlines())
    for disease in ['cardiomyopathy','arrhythmia']:
        SOURCES.add(DATA/f'datasets/cardioboost/public_dataset/raw_public_cardioBoost_repo/data/{disease}/train_scaled.RData')
    SOURCES.add(PKG/'code/extract_issue_01_cardioboost_keys.R')
    norm=lambda x:str(x).split(':')[-1]
    d['training_match']=[ '|'.join([str(p),str(g),norm(c),norm(h)]) in keys for p,g,c,h in
                        zip(d.cardioboost_panel,d.primary_gene,d.cardioboost_hgvsc,d.cardioboost_hgvsp)]
    d['hiro_linked']=d.in_hiro.astype(str).str.lower().eq('true') | d.split_source_heldout.eq('external_hiro')
    assert not d.duplicated(['variant_id','cardioboost_panel']).any()
    return d.groupby('variant_id',as_index=False).agg(score=('cardioboost_score','mean'),training_match=('training_match','any'),hiro_linked=('hiro_linked','any'),panels=('cardioboost_panel','nunique'))


def compare(cohort,f,base,name,mask,coverage,points,boots,composition,missing_last=False,severity=None):
    score=np.asarray(base,float)
    valid=np.array(mask,dtype=bool,copy=True)
    if not missing_last: valid &= np.isfinite(score)
    sub=f.loc[valid].copy().reset_index(drop=True);s=score[valid]
    n=len(sub); resolved=sub.outcome.isin(['P','B']).to_numpy()
    y=sub.outcome.eq('P').to_numpy(); b=sub.outcome.eq('B').to_numpy()
    coverage.append(dict(cohort=cohort,comparator=name,n_total=len(f),n_matched=n,
        plp=int(y.sum()),blb=int(b.sum()),still_vus=int(sub.outcome.eq('V').sum()),other=int(sub.outcome.eq('O').sum()),
        genes=sub.gene.nunique(),scored_in_parent=int(np.isfinite(score).sum()),
        membership_sha256=digest_ids(sub.variant_id),missing_last_policy=missing_last))
    for c,count in sub.consequence.value_counts().items():
        composition.append(dict(cohort=cohort,comparator=name,consequence=c,n=int(count)))
    if n==0: return
    if not missing_last and len(set(y[resolved]))==2:
        for method,p in [('CardioQueue',sub.cq.to_numpy()),(name,s)]:
            points.append(dict(cohort=cohort,comparator=name,method=method,endpoint='resolved_AUROC',budget_kind='none',budget=np.nan,
                n=n,binary_n=int(resolved.sum()),target_total=int(y.sum()),estimate=roc_auc_score(y[resolved],p[resolved]),
                tie_min=np.nan,tie_max=np.nan))
            points.append(dict(cohort=cohort,comparator=name,method=method,endpoint='resolved_average_precision',budget_kind='none',budget=np.nan,
                n=n,binary_n=int(resolved.sum()),target_total=int(y.sum()),estimate=average_precision_score(y[resolved],p[resolved]),tie_min=np.nan,tie_max=np.nan))
    budgets=[('fraction',frac,math.ceil(frac*n)) for frac in [.05,.1,.2,.3,.5]]
    if cohort=='historical_2020': budgets += [('fixed',k,k) for k in [100,500,1000,2500,5000] if k<=n]
    unit=np.ones(n)
    rankings={}
    sev=None if severity is None else np.asarray(severity)[valid]
    for target,targetarr,direction in [('P',y,'high'),('B',b,'low')]:
        if cohort=='benchmark' and target=='B':continue
        for method,p in [('CardioQueue',sub.cq.to_numpy()),(name,s)]:
            rankings[(method,target)]=Ranking(p,targetarr,direction,missing_last if method==name else False,sev if method==name else None)
            for kind,value,k in budgets:
                est,lo,hi=rankings[(method,target)].at(unit,k)
                total=int(targetarr.sum())
                points.append(dict(cohort=cohort,comparator=name,method=method,endpoint=f'{target}_found',budget_kind=kind,
                    budget=k,budget_spec=value,n=n,queue_fraction=k/n,target_total=total,estimate=est,tie_min=lo,tie_max=hi,
                    recovery=est/total if total else np.nan,selected_fraction=est/k,random_expected=k*total/n))
    # Paired conditional uncertainty for the two primary budget conventions and resolved AUROC.
    gene_codes,genes=pd.factorize(sub.gene,sort=True)
    rng=np.random.default_rng(SEED)
    hist=cohort=='historical_2020'
    specs=[('fraction',.2)] + ([('fixed',500)] if hist and n>=500 else [])
    values={}
    aucbase=None
    if not missing_last and len(set(y[resolved]))==2:
        aucbase=Ranking(s[resolved],y[resolved]); auccq=Ranking(sub.cq.to_numpy()[resolved],y[resolved])
        values[('resolved_AUROC','none',0)]=[]
    for target in ['P','B'] if hist else ['P']:
        for kind,v in specs:
            values[(target+'_found',kind,v)]=[]
            values[(target+'_recovery',kind,v)]=[]
    for rep in range(REPS):
        multiplicity=np.bincount(rng.integers(len(genes),size=len(genes)),minlength=len(genes))
        w=multiplicity[gene_codes]; size=int(w.sum())
        if aucbase is not None:
            dif=auccq.auc(w[resolved])-aucbase.auc(w[resolved])
            if np.isfinite(dif):values[('resolved_AUROC','none',0)].append(dif)
        for target in ['P','B'] if hist else ['P']:
            for kind,v in specs:
                k=math.ceil(v*size) if kind=='fraction' else v
                if size<k:continue
                a=rankings[('CardioQueue',target)].at(w,k)[0]; z=rankings[(name,target)].at(w,k)[0]
                values[(target+'_found',kind,v)].append(a-z)
                total=float(np.sum(w*(y if target=='P' else b)))
                if total: values[(target+'_recovery',kind,v)].append((a-z)/total)
    for (endpoint,kind,v),samples in values.items():
        if not samples:continue
        if endpoint=='resolved_AUROC':estimate=auccq.auc(unit[resolved])-aucbase.auc(unit[resolved]);k=np.nan
        else:
            target=endpoint[0];k=math.ceil(v*n) if kind=='fraction' else v
            estimate=rankings[('CardioQueue',target)].at(unit,k)[0]-rankings[(name,target)].at(unit,k)[0]
            if endpoint.endswith('_recovery'):
                total=int((y if target=='P' else b).sum())
                estimate=estimate/total if total else np.nan
        low,high=np.quantile(samples,[.025,.975])
        boots.append(dict(cohort=cohort,comparator=name,endpoint=endpoint,budget_kind=kind,budget_spec=v,budget=k,
            n=n,paired_difference_cq_minus_baseline=estimate,ci95_low=low,ci95_high=high,replicates=len(samples),genes=len(genes)))
    print(cohort,name,'matched',n,flush=True)


def main():
    self_checks();OUT.mkdir(exist_ok=True)
    coverage=[];points=[];boots=[];composition=[];audits={}
    for cohort,loader in [('historical_2020',load_historical),('benchmark',load_benchmark)]:
        train,f,w,extra=loader();scores,audit=baseline_scores(train,f,w);audit.update(extra);audits[cohort]=audit
        allrows=np.ones(len(f),bool)
        for name,s in scores.items():
            if name=='consequence_frequency':
                # Separate high/low policies: unknown AF last inside consequence tiers.
                compare(cohort,f,-f.af.to_numpy(),name+'_missing_last',allrows,coverage,points,boots,composition,True,f.severity.to_numpy())
            else: compare(cohort,f,s,name,allrows,coverage,points,boots,composition)
        compare(cohort,f,-f.af.to_numpy(),'frequency_missing_last',allrows,coverage,points,boots,composition,True)
        for name,field,eligible in [('REVEL','revel',f.missense_snv),('AlphaMissense_direct','am_direct',f.missense_snv),
            ('AlphaMissense_fallback','am_fallback',f.missense_snv),('CADD_PHRED','cadd',allrows),
            ('SpliceAI_all_scored','spliceai',allrows),('SpliceAI_splice_consequence','spliceai',f.splice_related)]:
            compare(cohort,f,f[field].to_numpy(),name,eligible,coverage,points,boots,composition)
        common=f.missense_snv & f[['revel','am_direct','cadd']].notna().all(axis=1)
        for name,field in [('REVEL','revel'),('AlphaMissense','am_direct'),('CADD','cadd')]:
            compare(cohort,f,f[field].to_numpy(),name+'_common_missense',common,coverage,points,boots,composition)
        cb=cardioboost(f); joined=f[['variant_id']].merge(cb,on='variant_id',how='left',validate='one_to_one')
        for name,mask in [('CardioBoost_strict_rare',joined.score.notna()),
            ('CardioBoost_no_training_or_HiRO',joined.score.notna() & ~joined.training_match.fillna(False).astype(bool) & ~joined.hiro_linked.fillna(False).astype(bool)),
            ('CardioBoost_single_panel',joined.panels.eq(1))]:
            compare(cohort,f,joined.score.to_numpy(),name,mask,coverage,points,boots,composition)
        audits[cohort]['cardioboost_mapping']={'strict_rare_scored':len(cb),'training_matches':int(cb.training_match.sum()),'hiro_linked':int(cb.hiro_linked.sum())}
    for name,rows in [('coverage',coverage),('metrics',points),('paired_intervals',boots),('consequence_coverage',composition)]:
        pd.DataFrame(rows).to_csv(OUT/(name+'.tsv'),sep='\t',index=False)
    manifest={'protocol_sha256':sha(OUT/'PROTOCOL.md'),'code_sha256':sha(Path(__file__)),
        'seed':SEED,'bootstrap_replicates':REPS,'cohort_audits':audits,
        'sources':{str(p.relative_to(ROOT)):sha(p) for p in sorted(SOURCES)},
        'packages':{p:importlib.metadata.version(p) for p in ['numpy','pandas','scikit-learn','scipy','catboost']},
        'outputs':{p.name:sha(p) for p in sorted(OUT.glob('*.tsv'))},
        'status':'exploratory issue-1 comparison; no clinical superiority or independent model selection claim; manuscript unchanged'}
    (OUT/'MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')


if __name__=='__main__':main()
