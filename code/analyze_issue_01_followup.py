"""Post hoc range and composition checks; preserve all issue-1 comparisons."""
import json,math
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from compare_issue_01_baselines import load_historical,baseline_scores,Ranking,sha,digest_ids,SOURCES
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from figure_style import save_publication_figure

PKG=Path(__file__).resolve().parents[1]
OUT=PKG/'analysis/issue_01_baselines/followup'
REPS=2000;SEED=20261201
FRACS=np.array([.01,.02,.05,500/7699,.1,.2])
COMPS=['logistic_consequence_frequency','logistic_gene_consequence_frequency']
METHODS=['CardioQueue',*COMPS]
TARGETS=['P','B']


def curve(r,w,x):
    n,t=r.blocks(w)
    return np.interp(np.asarray(x)*n.sum(),np.r_[0,np.cumsum(n)],np.r_[0,np.cumsum(t)])


def target_budget(r,w,frac):
    n,t=r.blocks(w); total=t.sum()
    if total==0:return np.nan
    required=math.ceil(frac*total)
    cum=np.cumsum(t);j=np.searchsorted(cum,required)
    before=t[:j].sum();before_n=n[:j].sum()
    return float(before_n+math.ceil((required-before)*n[j]/t[j]-1e-10))


def main():
    tr,f,weights,_=load_historical();scores,audit=baseline_scores(tr,f,weights)
    p=PKG/'analysis/issue_01_baselines/MANIFEST.json';core=json.loads(p.read_text());SOURCES.add(p)
    assert audit['training_id_sha256']==core['cohort_audits']['historical_2020']['training_id_sha256']
    score={'CardioQueue':f.cq.to_numpy(),**{c:scores[c] for c in COMPS}}
    ranks={(m,t):Ranking(score[m],f.outcome.eq(t), 'high' if t=='P' else 'low') for m in METHODS for t in TARGETS}
    unit=np.ones(len(f));groups,genes=pd.factorize(f.gene,sort=True)
    grid=np.linspace(0,.2,1001)
    def summarize(w):
        size=int(w.sum()); counts=np.empty((3,2,6));recovery=counts.copy();area=np.empty((3,2));budgets=np.empty((3,2,3))
        for i,m in enumerate(METHODS):
            for j,t in enumerate(TARGETS):
                r=ranks[(m,t)];total=np.sum(w*f.outcome.eq(t).to_numpy())
                counts[i,j]=[r.at(w,math.ceil(x*size))[0] for x in FRACS]
                recovery[i,j]=counts[i,j]/total if total else np.nan
                area[i,j]=np.trapezoid(curve(r,w,grid)/total,grid)/.2 if total else np.nan
                budgets[i,j]=[target_budget(r,w,x) for x in [.25,.5,.8]]
        return counts,recovery,area,budgets
    counts,recovery,area,budgets=summarize(unit)
    boot_recovery=[];boot_area=[];boot_budgets=[]
    rng=np.random.default_rng(SEED)
    for b in range(REPS):
        mult=np.bincount(rng.integers(len(genes),size=len(genes)),minlength=len(genes));w=mult[groups]
        _,rec,ar,bu=summarize(w)
        boot_recovery.append(rec[0]-rec[1:]);boot_area.append(ar[0]-ar[1:]);boot_budgets.append(bu[0]-bu[1:])
    br=np.asarray(boot_recovery);ba=np.asarray(boot_area);bb=np.asarray(boot_budgets)
    point=recovery[0]-recovery[1:];sd=np.nanstd(br,axis=0,ddof=1)
    maxima=np.nanmax(np.abs((br-point)/np.where(sd>0,sd,np.nan)),axis=(1,2,3));critical=float(np.nanquantile(maxima,.95))
    rows=[];areas=[];needed=[]
    for i,c in enumerate(COMPS):
        for j,t in enumerate(TARGETS):
            for k,x in enumerate(FRACS):
                lo,hi=np.nanquantile(br[:,i,j,k],[.025,.975]);half=critical*sd[i,j,k]
                rows.append(dict(comparator=c,target=t,queue_fraction_spec=x,budget=math.ceil(x*len(f)),
                    cq_found=counts[0,j,k],baseline_found=counts[i+1,j,k],cq_recovery=recovery[0,j,k],baseline_recovery=recovery[i+1,j,k],
                    recovery_difference=point[i,j,k],pointwise_low=lo,pointwise_high=hi,simultaneous_low=point[i,j,k]-half,simultaneous_high=point[i,j,k]+half))
            lo,hi=np.nanquantile(ba[:,i,j],[.025,.975])
            areas.append(dict(comparator=c,target=t,range_start=0,range_end=.2,cq_mean_recovery=area[0,j],baseline_mean_recovery=area[i+1,j],difference=area[0,j]-area[i+1,j],ci95_low=lo,ci95_high=hi))
            for k,frac in enumerate([.25,.5,.8]):
                lo,hi=np.nanquantile(bb[:,i,j,k],[.025,.975])
                needed.append(dict(comparator=c,target=t,recovery_target=frac,cq_budget=budgets[0,j,k],baseline_budget=budgets[i+1,j,k],difference_cq_minus_baseline=budgets[0,j,k]-budgets[i+1,j,k],ci95_low=lo,ci95_high=hi))
    subgroups={'AF_known':f.af.notna(),'AF_unknown':f.af.isna(),'missense_SNV':f.missense_snv,
               'other_consequence_or_type':~f.missense_snv,'rare_known_AF_missense_SNV':f.missense_snv & f.af.lt(.001),
               'known_AF_at_least_0.001':f.af.ge(.001)}
    subrows=[]
    for group,mask in subgroups.items():
        sub=f.loc[mask];y=sub.outcome.eq('P');binary=sub.outcome.isin(['P','B']); k=math.ceil(.1*len(sub))
        counts_out=sub.outcome.value_counts().to_dict()
        for m in METHODS:
            s=score[m][mask]
            auc=roc_auc_score(y[binary],s[binary]) if y[binary].nunique()==2 else np.nan
            row=dict(stratum=group,method=m,n=len(sub),plp=counts_out.get('P',0),blb=counts_out.get('B',0),
                vus=counts_out.get('V',0),other=counts_out.get('O',0),resolved_AUROC=auc,budget=k,small_binary_class=min(counts_out.get('P',0),counts_out.get('B',0))<10)
            for t,direction in [('P','high'),('B','low')]:
                r=Ranking(s,sub.outcome.eq(t),direction);found=r.at(np.ones(len(sub)),k)[0];total=counts_out.get(t,0)
                row[t+'_found']=found;row[t+'_recovery']=found/total if total else np.nan
            subrows.append(row)
    # Full curve used only for visualization; no outcome-based budget selection.
    full=[]
    xs=np.linspace(0,.5,501)
    for m in METHODS:
        for t in TARGETS:
            total=f.outcome.eq(t).sum()
            for x,val in zip(xs,curve(ranks[(m,t)],unit,xs)/total):full.append(dict(method=m,target=t,queue_fraction=x,recovery=val))
    for name,data in [('range_contrasts',rows),('range_summaries',areas),('recovery_budgets',needed),('strata',subrows),('full_curves',full)]:pd.DataFrame(data).to_csv(OUT/(name+'.tsv'),sep='\t',index=False)
    fig,axes=plt.subplots(1,2,figsize=(11,4.5))
    colors=['#176b90','#c46e21','#18a999'];labels=['CardioQueue','Consequence + frequency','Gene + consequence + frequency']
    for ax,t,ylabel in zip(axes,TARGETS,['Later P/LP recovered (%)','Later B/LB recovered (%)']):
        for m,color,label in zip(METHODS,colors,labels):ax.plot(100*xs,100*curve(ranks[(m,t)],unit,xs)/f.outcome.eq(t).sum(),color=color,label=label,lw=2)
        ax.plot(100*xs,100*xs,color='0.6',ls='--',label='Random expectation')
        ax.set(xlabel='Queue examined (%)',ylabel=ylabel,xlim=(0,50),ylim=(0,100));ax.grid(alpha=.2);ax.legend(fontsize=8,loc='lower right')
    for ext in ['png','pdf']:save_publication_figure(fig,OUT/f'comparison_profiles.{ext}')
    plt.close(fig)
    manifest={'status':'post hoc range/composition assessment; original endpoints retained; no new primary claim',
        'seed':SEED,'replicates':REPS,'joint_band_contrasts':24,'joint_band_critical':critical,'normalized_gene_groups':len(genes),
        'code_sha256':sha(Path(__file__)),'protocol_sha256':sha(OUT/'PROTOCOL.md'),'membership_sha256':digest_ids(f.variant_id),
        'sources':{str(p.relative_to(PKG.parents[0])):sha(p) for p in sorted(SOURCES)},
        'outputs':{p.name:sha(p) for p in sorted(OUT.iterdir()) if p.suffix in ['.tsv','.pdf','.png']}}
    (OUT/'MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(pd.DataFrame(areas).to_string(index=False))


if __name__=='__main__':main()
