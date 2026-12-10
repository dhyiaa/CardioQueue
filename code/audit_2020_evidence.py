"""Audit existing evidence and strengthen multiplicity reporting, without tuning."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import compare_issue_01_baselines as core
from analyze_issue_01_followup import curve, target_budget, COMPS, METHODS, TARGETS

OUT = core.OUT/'significance_audit'
REPS = 2000


def simultaneous(points, samples):
    points, samples = np.asarray(points), np.asarray(samples)
    sd = np.nanstd(samples, axis=0, ddof=1)
    valid = np.isfinite(samples).all(axis=1)
    assert valid.sum() >= .9*len(samples)
    variable = sd > 1e-12
    critical = float(np.quantile(np.max(np.abs((samples[valid][:,variable]-points[variable])/sd[variable]),axis=1),.95)) if variable.any() else 0.
    return points-critical*sd, points+critical*sd, critical, int(valid.sum())


def joint_analyses():
    tr,f,weights,_=core.load_historical();scores,audit=core.baseline_scores(tr,f,weights)
    score={'CardioQueue':f.cq.to_numpy(),**{c:scores[c] for c in COMPS}}
    code,genes=pd.factorize(f.gene,sort=True);resolved=f.outcome.isin(['P','B']).to_numpy()
    y=f.outcome.eq('P').to_numpy();unit=np.ones(len(f))
    aucranks={m:core.Ranking(s[resolved],y[resolved]) for m,s in score.items()}
    point_auc=np.array([aucranks['CardioQueue'].auc(unit[resolved])-aucranks[c].auc(unit[resolved]) for c in COMPS])
    boot_auc=[];rng=np.random.default_rng(20261130)
    for _ in range(REPS):
        w=np.bincount(rng.integers(len(genes),size=len(genes)),minlength=len(genes))[code]
        boot_auc.append([aucranks['CardioQueue'].auc(w[resolved])-aucranks[c].auc(w[resolved]) for c in COMPS])
    ranks={(m,t):core.Ranking(score[m],f.outcome.eq(t),'high' if t=='P' else 'low') for m in METHODS for t in TARGETS}
    grid=np.linspace(0,.2,1001)
    def summary(w):
        area=np.empty((3,2));budget=np.empty((3,2,3))
        for i,m in enumerate(METHODS):
            for j,t in enumerate(TARGETS):
                total=float(np.dot(w,f.outcome.eq(t)))
                area[i,j]=np.trapezoid(curve(ranks[(m,t)],w,grid)/total,grid)/.2 if total else np.nan
                budget[i,j]=[target_budget(ranks[(m,t)],w,x) for x in [.25,.5,.8]]
        return (area[0]-area[1:]).ravel(),(budget[0]-budget[1:]).ravel()
    pa,pb=summary(unit);ba=[];bb=[];rng=np.random.default_rng(20261201)
    for _ in range(REPS):
        w=np.bincount(rng.integers(len(genes),size=len(genes)),minlength=len(genes))[code]
        a,b=summary(w);ba.append(a);bb.append(b)
    records=[];families={}
    labels_auc=[(c,'resolved','resolved_AUROC') for c in COMPS]
    labels_area=[(c,t,'mean_recovery_0_to_20') for c in COMPS for t in TARGETS]
    labels_budget=[(c,t,f'records_to_{int(x*100)}pct') for c in COMPS for t in TARGETS for x in [.25,.5,.8]]
    for family,point,samples,labels,direction in [('AUROC_two',point_auc,np.array(boot_auc),labels_auc,'higher'),
        ('mean_recovery_four',pa,np.array(ba),labels_area,'higher'),('required_records_twelve',pb,np.array(bb),labels_budget,'lower')]:
        low,high,critical,valid=simultaneous(point,samples)
        families[family]=dict(contrasts=len(point),critical=critical,joint_valid_replicates=valid)
        for i,(comp,target,endpoint) in enumerate(labels):
            lo,hi=np.nanquantile(samples[:,i],[.025,.975])
            records.append(dict(cohort='historical_2020',family=family,comparator=comp,target=target,endpoint=endpoint,
                n=449 if family=='AUROC_two' else 7699,genes=52,difference=point[i],ci95_low=lo,ci95_high=hi,
                joint95_low=low[i],joint95_high=high[i],favorable_direction=direction,valid_replicates=int(np.isfinite(samples[:,i]).sum())))
    d=pd.DataFrame(records)
    # Independent anchors against saved original reports; this must not change their results.
    original=pd.read_csv(core.OUT/'paired_intervals.tsv',sep='\t')
    for c in COMPS:
        a=original[original.cohort.eq('historical_2020')&original.comparator.eq(c)&original.endpoint.eq('resolved_AUROC')].iloc[0]
        b=d[d.comparator.eq(c)&d.family.eq('AUROC_two')].iloc[0]
        assert np.allclose([a.paired_difference_cq_minus_baseline,a.ci95_low,a.ci95_high],[b.difference,b.ci95_low,b.ci95_high],atol=1e-12)
    for source,family in [('range_summaries','mean_recovery_four'),('recovery_budgets','required_records_twelve')]:
        original=pd.read_csv(core.OUT/'followup'/f'{source}.tsv',sep='\t')
        for _,a in original.iterrows():
            match=d.comparator.eq(a.comparator)&d.target.eq(a.target)&d.family.eq(family)
            if family=='required_records_twelve':match &= d.endpoint.eq(f'records_to_{int(a.recovery_target*100)}pct')
            b=d[match].iloc[0]
            assert np.allclose([a.ci95_low,a.ci95_high],[b.ci95_low,b.ci95_high],atol=1e-12)
    d.to_csv(OUT/'simultaneous_families.tsv',sep='\t',index=False)
    return families,audit


def audit_existing():
    records=[]
    def add(source,cohort,family,endpoint,comparison,estimate,low,high,adjustment,direction='higher',scope='',n=np.nan):
        status='uncertain_or_boundary'
        if direction=='higher':
            if low>0:status='favors_CardioQueue'
            elif high<0:status='favors_comparator'
        else:
            if high<0:status='favors_CardioQueue'
            elif low>0:status='favors_comparator'
        records.append(dict(source=source,cohort=cohort,family=family,endpoint=endpoint,comparison=comparison,
            estimate=estimate,low=low,high=high,adjustment=adjustment,favorable_direction=direction,status=status,scope=scope,n=n))
    p=core.OUT
    for filename in ['paired_intervals.tsv','extension/paired_intervals_2024.tsv']:
        cov=pd.read_csv(p/('coverage.tsv' if filename=='paired_intervals.tsv' else 'extension/coverage_2024.tsv'),sep='\t')
        for _,r in pd.read_csv(p/filename,sep='\t').iterrows():
            c=cov[cov.cohort.eq(r.cohort)&cov.comparator.eq(r.comparator)].iloc[0]
            scope='whole_eligible_queue' if c.n_matched==c.n_total else 'matched_available_subset'
            if r.comparator.startswith('SpliceAI'):scope+='; splice_effect_proxy_not_general_pathogenicity'
            n=int(c.plp+c.blb) if r.endpoint=='resolved_AUROC' else int(c.n_matched)
            add(filename,r.cohort,'core_pairwise',str(r.endpoint)+'|'+str(r.budget_kind)+'|'+str(r.budget_spec),r.comparator,
                r.paired_difference_cq_minus_baseline,r.ci95_low,r.ci95_high,'unadjusted_percentile',scope=scope,n=n)
    for _,r in pd.read_csv(p/'followup/range_contrasts.tsv',sep='\t').iterrows():
        for label,lo,hi in [('pointwise',r.pointwise_low,r.pointwise_high),('joint24',r.simultaneous_low,r.simultaneous_high)]:
            add('followup/range_contrasts.tsv','historical_2020','workload_grid',f'{r.target}_recovery_at_{int(r.budget)}',r.comparator,r.recovery_difference,lo,hi,label,n=7699)
    for source,endpoint,direction in [('range_summaries','mean_recovery_0_to_20','higher'),('recovery_budgets','required_records','lower')]:
        for _,r in pd.read_csv(p/f'followup/{source}.tsv',sep='\t').iterrows():
            ep=f'{endpoint}_{r.target}'+(f'_{r.recovery_target}' if source=='recovery_budgets' else '')
            estimate=r.difference if source=='range_summaries' else r.difference_cq_minus_baseline
            add(f'followup/{source}.tsv','historical_2020','followup_unadjusted',ep,r.comparator,estimate,r.ci95_low,r.ci95_high,'unadjusted_percentile',direction,n=7699)
    for source,cohort in [('extension/subgroup_intervals.tsv','historical_2020'),('broad_scope/subgroup_intervals.tsv',None)]:
        for _,r in pd.read_csv(p/source,sep='\t').iterrows():
            co=cohort or r.cohort;group=r.stratum if cohort else str(r.partition)+'|'+str(r.group)
            ep=r.endpoint if cohort else str(r.target)+'_recovery'
            add(source,co,'subgroup',group+'|'+ep,r.comparator,r.difference,r.ci95_low,r.ci95_high,'unadjusted_percentile',n=r.n)
            if pd.notna(r.get('joint95_low',np.nan)):
                add(source,co,'subgroup',group+'|'+ep,r.comparator,r.difference,r.joint95_low,r.joint95_high,'joint16' if cohort else 'joint48',n=r.n)
    for _,r in pd.read_csv(p/'broad_scope/long_budget_intervals.tsv',sep='\t').iterrows():
        add('broad_scope/long_budget_intervals.tsv',r.cohort,'long_budget',str(r.target)+'_'+str(r.endpoint),r.comparator,r.difference,r.ci95_low,r.ci95_high,'unadjusted_percentile',n=r.n)
        if pd.notna(r.joint95_low):add('broad_scope/long_budget_intervals.tsv',r.cohort,'long_budget',str(r.target)+'_'+str(r.endpoint),r.comparator,r.difference,r.joint95_low,r.joint95_high,'joint8',n=r.n)
    for _,r in pd.read_csv(OUT/'simultaneous_families.tsv',sep='\t').iterrows():
        add('simultaneous_families.tsv',r.cohort,r.family,str(r.target)+'|'+str(r.endpoint),r.comparator,r.difference,r.joint95_low,r.joint95_high,'family_simultaneous',r.favorable_direction,n=r.n)
    pd.DataFrame(records).to_csv(OUT/'interval_inventory.tsv',sep='\t',index=False)
    # Permutation ranges are null-ordering ranges, not confidence intervals on a model difference.
    pd.read_csv(p/'extension/conditional_nulls.tsv',sep='\t').to_csv(OUT/'conditional_tests.tsv',sep='\t',index=False)


def main():
    OUT.mkdir(exist_ok=True)
    families,audit=joint_analyses();audit_existing()
    sources={p for p in core.SOURCES}
    sources.update([Path(__file__),Path(__file__).with_name('analyze_issue_01_followup.py'),Path(__file__).with_name('compare_issue_01_baselines.py')])
    for folder in [core.OUT,core.OUT/'followup',core.OUT/'extension',core.OUT/'broad_scope']:
        sources.update(folder.glob('*.tsv'))
    manifest=dict(status='exploratory audit; 2020 lead; separate family error control only',replicates=REPS,
        protocol_sha256=core.sha(OUT/'PROTOCOL.md'),families=families,training_audit=audit,
        sources={str(p.relative_to(core.ROOT)):core.sha(p) for p in sorted(sources)},outputs={p.name:core.sha(p) for p in OUT.glob('*.tsv')})
    (OUT/'MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Audit and three full simultaneous families saved',flush=True)


if __name__=='__main__':main()
