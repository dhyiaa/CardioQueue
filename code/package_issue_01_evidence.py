"""Integrate aggregate comparator evidence and draw current publication displays."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from compare_issue_01_baselines import load_historical,baseline_scores,Ranking
from complete_issue_01_analyses import load_2024
from analyze_issue_01_followup import curve
from figure_style import save_publication_figure

PKG=Path(__file__).resolve().parents[1];A=PKG/'analysis/issue_01_baselines';E=A/'extension';F=A/'followup';T=PKG/'tables';FIG=PKG/'figures'
COMP=['logistic_consequence_frequency','logistic_gene_consequence_frequency']


def main():
    mappings={31:('coverage','coverage_2024','comparator_coverage'),32:('metrics','metrics_2024','comparator_metrics'),33:('paired_intervals','paired_intervals_2024','paired_comparator_intervals')}
    for n,(a,b,name) in mappings.items():pd.concat([pd.read_csv(A/(a+'.tsv'),sep='\t'),pd.read_csv(E/(b+'.tsv'),sep='\t')],ignore_index=True).to_csv(T/f'Table_S{n}_{name}.tsv',sep='\t',index=False)
    for n,folder,source,name in [(34,A,'metadata_policies','metadata_policies'),(35,F,'range_contrasts','budget_range_contrasts'),(36,F,'range_summaries','budget_range_summaries'),
        (37,F,'recovery_budgets','recovery_budgets'),(38,E,'subgroup_intervals','subgroup_uncertainty'),(39,E,'conditional_nulls','conditional_nulls'),
        (40,E,'gene_consequence_yields','gene_consequence_yields'),(41,F,'strata','subgroup_point_estimates')]:
        pd.read_csv(folder/(source+'.tsv'),sep='\t').to_csv(T/f'Table_S{n}_{name}.tsv',sep='\t',index=False)
    broad=A/'broad_scope'
    for n,source in [(43,'long_budget_intervals'),(44,'subgroup_metrics'),(45,'subgroup_intervals'),(46,'gene_metrics'),(47,'gene_omission_sensitivity'),(48,'consequence_mapping')]:
        pd.read_csv(broad/(source+'.tsv'),sep='\t').to_csv(T/f'Table_S{n}_{source}.tsv',sep='\t',index=False)
    for n,source in [(49,'interval_inventory'),(50,'simultaneous_families')]:
        pd.read_csv(A/'significance_audit'/(source+'.tsv'),sep='\t').to_csv(T/f'Table_S{n}_{source}.tsv',sep='\t',index=False)
    long=pd.read_csv(broad/'long_budget_intervals.tsv',sep='\t');rows=[]
    for co in ['historical_2020','historical_2024_original']:
        for c in COMP:
            r=dict(cohort=co,comparator=c)
            for target in ['P','B']:
                z=long[long.cohort.eq(co)&long.comparator.eq(c)&long.target.eq(target)&long.endpoint.eq('count')].iloc[0]
                r.update({target+'_cq':z.cq,target+'_baseline':z.baseline,target+'_difference':z.difference,target+'_low':z.ci95_low,target+'_high':z.ci95_high})
            rows.append(r)
    pd.DataFrame([r for r in rows if r['cohort']=='historical_2020']).to_csv(T/'Table_5_original_budget_comparisons.tsv',sep='\t',index=False)
    # Refit only the unchanged simple comparator specifications on the original partitions.
    allcurves=[]
    xs=np.linspace(0,1,1001);colors=['#176b90','#c46e21','#18a999'];labels=['CardioQueue','Consequence + frequency','Gene + consequence + frequency']
    for row,(co,loader) in enumerate([('historical_2020',load_historical),('historical_2024_original',load_2024)]):
        figure,axes=plt.subplots(1,2,figsize=(11,4.5))
        tr,f,w,_=loader();scores,_=baseline_scores(tr,f,w);methods={'CardioQueue':f.cq.to_numpy(),**{c:scores[c] for c in COMP}}
        for col,target in enumerate(['P','B']):
            ax=axes[col];total=int(f.outcome.eq(target).sum());unit=np.ones(len(f))
            for (method,s),color,label in zip(methods.items(),colors,labels):
                rank=Ranking(s,f.outcome.eq(target),'high' if target=='P' else 'low');ys=curve(rank,unit,xs)/total
                ax.plot(xs*100,ys*100,color=color,label=label,lw=1.8)
                ax.scatter([5000/len(f)*100],[rank.at(unit,5000)[0]/total*100],color=color,s=18,zorder=4)
                allcurves.extend(dict(cohort=co,method=method,target=target,queue_fraction=x,recovery=y,n=len(f),target_total=total) for x,y in zip(xs,ys))
            ax.plot(xs*100,xs*100,ls='--',color='0.6',label='Random expectation');ax.set(xlabel='Queue examined (%)',ylabel=f'Later {"P/LP" if target=="P" else "B/LB"} recovered (%)',xlim=(0,100),ylim=(0,100));ax.grid(alpha=.2)
            ax.legend(fontsize=6.6,loc='lower right')
        filename='Figure_4_2020_bidirectional_recovery' if co=='historical_2020' else 'Figure_S12_2024_comparator_curves'
        for ext in ['png','pdf']:save_publication_figure(figure,FIG/f'{filename}.{ext}')
        plt.close(figure)
    pd.DataFrame(allcurves).to_csv(T/'Table_S42_complete_comparator_curves.tsv',sep='\t',index=False)
    # Simultaneous subgroup intervals for all nonsparse strata.
    s=pd.read_csv(E/'subgroup_intervals.tsv',sep='\t');fig,axes=plt.subplots(1,2,figsize=(11,5))
    groups=['AF_known','missense_SNV','other_consequence_or_type','rare_known_AF_missense_SNV'];names=['Known frequency','Missense SNVs','Other types','Rare missense, known frequency']
    for ax,target in zip(axes,['P','B']):
        for i,c in enumerate(COMP):
            for j,g in enumerate(groups):
                z=s[s.stratum.eq(g)&s.comparator.eq(c)&s.endpoint.eq(target+'_recovery')].iloc[0];y=j+(i-.5)*.18
                ax.errorbar(100*z.difference,y,xerr=[[100*(z.difference-z.joint95_low)],[100*(z.joint95_high-z.difference)]],fmt='o',color=colors[i+1],capsize=3,label=labels[i+1] if j==0 else None)
        ax.axvline(0,color='0.5',ls='--');ax.set_yticks(range(4),names);ax.invert_yaxis();ax.set_xlabel('Recovery difference (percentage points)');ax.grid(axis='x',alpha=.2);ax.legend(fontsize=7,loc='center right')
    for ext in ['png','pdf']:save_publication_figure(fig,FIG/f'Figure_S10_subgroup_comparisons.{ext}')
    plt.close(fig)
    n=pd.read_csv(E/'conditional_nulls.tsv',sep='\t');fig,axes=plt.subplots(1,2,figsize=(10,4.5))
    for ax,target in zip(axes,['P','B']):
        d=n[n.target.eq(target)].reset_index(drop=True)
        for j,r in d.iterrows():
            ax.plot([r.null95_low,r.null95_high],[j,j],color='#77828d',lw=4,label='Conditional null 95% range' if j==0 else None)
            ax.scatter(r.exact_null_mean,j,color='#77828d',s=25);ax.scatter(r.observed,j,color='#176b90',marker='D',s=30,label='CardioQueue observed' if j==0 else None)
        ax.set_yticks(range(4),['2020: gene','2020: gene + consequence','2024: gene','2024: gene + consequence']);ax.invert_yaxis();ax.set_xlabel(f'Later {"P/LP" if target=="P" else "B/LB"} in 500 records');ax.grid(axis='x',alpha=.2);ax.legend(fontsize=7,loc='center right')
    for ext in ['png','pdf']:save_publication_figure(fig,FIG/f'Figure_S11_conditional_nulls.{ext}')
    plt.close(fig)
    print('Tables S31-S50, 2020 main Table5 and four comparison figures generated')


if __name__=='__main__':main()
