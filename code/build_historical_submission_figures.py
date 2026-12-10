#!/usr/bin/env python3
"""Build current 226-only main historical figures and supplemental comparisons."""
from figure_style import save_publication_figure
from pathlib import Path
import json
import shutil
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, FuncFormatter

ROOT=Path(__file__).resolve().parents[1]
A,T,F=ROOT/'analysis',ROOT/'tables',ROOT/'figures'

def save(fig,name):
    for ext in ('png','pdf'):
        save_publication_figure(fig, F / f'{name}.{ext}', dpi=400, bbox_inches='tight', facecolor='white')
    plt.close(fig)

def main():
    plt.rcParams.update({'font.size':11,'pdf.fonttype':42,
                         'axes.spines.top':False,'axes.spines.right':False})
    comp=pd.read_csv(A/'Table_2020_queue_composition_100step.tsv',sep='\t')
    resolved=pd.read_csv(A/'Table_2020_2026_resolved_label_test.tsv',sep='\t')
    resolved.to_csv(T/'Table_S17_resolved_vus_binary_test.tsv',sep='\t',index=False)
    comp.to_csv(T/'Table_S18_detailed_queue_composition.tsv',sep='\t',index=False)
    seg=pd.read_csv(A/'Table_2020_yield_change_segments.tsv',sep='\t')
    seg.to_csv(T/'Table_S19_yield_change_segments.tsv',sep='\t',index=False)
    change=json.loads((A/'2020_yield_change_analysis.json').read_text())
    rows=[]
    for target,fit in change['results'].items():
        for c in fit['candidates']:
            rows.append({'target':target,'minimum_segment':300,'breaks':c['breaks'],
                         'bic':c['bic'],'boundaries':','.join(map(str,c['break_budgets'])),
                         'analysis':'candidate comparison'})
    for r in json.loads((A/'2020_changepoint_minimum_segment_sensitivity.json').read_text()):
        rows.append({'target':r['target'],'minimum_segment':r['minimum_segment'],
                     'breaks':r['breaks'],'bic':r['bic'],'boundaries':','.join(map(str,r['locations'])),
                     'analysis':'minimum segment sensitivity'})
    pd.DataFrame(rows).to_csv(T/'Table_S20_yield_change_model_selection.tsv',sep='\t',index=False)
    curves=pd.read_csv(A/'Table_exploratory_2020_comparator_100step_curves.tsv',sep='\t')
    curves=curves[curves.method.isin(['CardioQueue 226','No-AlphaGenome 210','Oldest evaluated first'])]
    curves.to_csv(T/'Table_S21_detailed_target_recovery.tsv',sep='\t',index=False)

    for matched,name in ((False,'Figure_4_2020_bidirectional_recovery'),
                          (True,'Figure_S5_2020_matched_recovery')):
        fig,axes=plt.subplots(1,2,figsize=(15,7.5),sharey=True)
        for ax,target,title in zip(axes,('later_plp','later_blb'),('Later P/LP: high-score end','Later B/LB: low-score end')):
            g=curves[curves.method.eq('CardioQueue 226')&curves.target.eq(target)].sort_values('budget')
            total=int(g.total.iloc[0]); x=np.r_[0,g.budget.to_numpy()]
            lo=100*hypergeom.ppf(.025,7699,total,x)/total
            hi=100*hypergeom.ppf(.975,7699,total,x)/total
            ax.fill_between(x,lo,hi,color='#DCE1E6',label='Random-order 95% range')
            ax.plot(x,100*x/7699,'--',color='#737F89',lw=1.8,label='Random-order expectation')
            oldest=curves[curves.method.eq('Oldest evaluated first')&curves.target.eq(target)].sort_values('budget')
            ax.step(np.r_[0,oldest.budget],np.r_[0,100*oldest.found/oldest.total],
                    where='post',color='#927866',lw=2,label='Oldest evaluated first (2020 date)')
            models=[('CardioQueue 226','#176C91','-')]
            if matched:models.append(('No-AlphaGenome 210','#D88426','--'))
            for method,color,style in models:
                h=curves[curves.method.eq(method)&curves.target.eq(target)].sort_values('budget')
                display='CardioQueue' if method=='CardioQueue 226' else 'Ablation without AlphaGenome'
                ax.step(np.r_[0,h.budget],np.r_[0,100*h.found/h.total],where='post',color=color,ls=style,lw=2,label=display)
            for b in (500,1000,2500,5000):
                row=g[g.budget.eq(b)].iloc[0]
                ax.scatter(b,100*row.found/total,s=30,color='#176C91',zorder=5)
                ax.annotate(f'{int(row.found)}/{total}',(b,100*row.found/total),xytext=(8,-19 if b in (1000,5000) else 9),textcoords='offset points',fontsize=9,
                            bbox={'facecolor':'white','edgecolor':'none','alpha':.75,'pad':1})
            ax.set(xlim=(0, 7699), ylim=(0, 103), xlabel='Records examined (highest scores first)' if target=='later_plp' else 'Records examined (lowest scores first)')
            ax.set_ylabel('Later P/LP recovered (%)' if target=='later_plp' else 'Later B/LB recovered (%)')
            ax.xaxis.set_major_locator(MultipleLocator(500))
            ax.xaxis.set_minor_locator(MultipleLocator(100))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda value,_:f'{int(value):,}'))
            ax.yaxis.set_major_locator(MultipleLocator(10))
            ax.yaxis.set_minor_locator(MultipleLocator(5))
            ax.tick_params(axis='x',labelrotation=45,labelsize=9)
            for label in ax.get_xticklabels():label.set_ha('right')
            ax.grid(which='major',color='#E0E4E8',lw=.9)
            ax.grid(which='minor',color='#EEF0F2',lw=.45);ax.set_axisbelow(True)
            top=ax.secondary_xaxis('top',functions=(lambda count:100*count/7699,lambda pct:pct*7699/100))
            top.set_xticks([0,20,40,60,80,100])
            top.set_xlabel('Share of full queue examined (%)',fontsize=10)
            top.tick_params(labelsize=9)
        h,l=axes[0].get_legend_handles_labels();fig.legend(h,l,loc='lower center',ncol=3 if matched else 2,frameon=False,bbox_to_anchor=(.5,.05),fontsize=10)
        fig.tight_layout(rect=(0,.18,1,.94));save(fig,name)

    # Primary composition contains the 226 fit alone.
    for ext in ('png','pdf'):
        shutil.copyfile(F/f'Figure_review_2020_selected_outcome_composition.{ext}',F/f'Figure_5_2020_outcome_composition.{ext}')
    fig,ax=plt.subplots(figsize=(6,4.8))
    r=resolved[resolved.method.eq('CardioQueue 226')].iloc[0]
    cm=np.array([[r.tp,r.fn],[r.fp,r.tn]],dtype=int);pct=100*cm/cm.sum(axis=1)[:,None]
    ax.imshow(pct,cmap='Blues',vmin=0,vmax=100)
    for i in range(2):
        for j in range(2):
            ax.text(j,i,f'{cm[i,j]}\n{pct[i,j]:.1f}%',ha='center',va='center',fontsize=15,color='white' if pct[i,j]>55 else '#25323A')
    ax.set_xticks([0,1],['Score ≥0.5','Score <0.5']);ax.set_yticks([0,1],['2026 P/LP\n(n=170)','2026 B/LB\n(n=279)'])
    ax.set_xlabel('Binary score-side assignment')
    fig.tight_layout(rect=(0,.04,1,1));save(fig,'Figure_6_2020_resolved_vus_test')

    fig,axes=plt.subplots(1,2,figsize=(13,5.5))
    block=pd.read_csv(A/'Table_2020_target_yield_per_100.tsv',sep='\t')
    for ax,target,title,color in zip(axes,('later_plp','later_blb'),('P/LP from high-score end','B/LB from low-score end'),('#176C91','#24917C')):
        g=block[block.target.eq(target)]
        ax.bar(g.start,g.yield_per_100,width=g.n,align='edge',color=color,alpha=.65)
        for s in seg[seg.target.eq(target)].itertuples():
            ax.hlines(s.yield_per_100,s.start,s.end,color='#26313B',lw=2)
        for cut in change['results'][target]['selected']['break_budgets']:
            ax.axvline(cut,ls='--',color='#26313B',lw=1)
            ax.text(cut,ax.get_ylim()[1]*.96,f' {cut:,}',va='top',fontsize=10)
        ax.set(xlabel='Ranked records examined per direction', ylabel=('Later P/LP per 100 records' if target=='later_plp' else 'Later B/LB per 100 records'), xlim=(0, 7699))
        ax.grid(axis='y',alpha=.15)
    fig.tight_layout(rect=(0,.05,1,.92));save(fig,'Figure_S4_2020_yield_changes')
    for ext in ('png','pdf'):
        pass  # Matched matrices are rebuilt below from the frozen aggregate table.
        shutil.copyfile(F/f'Figure_exploratory_all_historical_windows.{ext}',F/f'Figure_S7_historical_windows.{ext}')
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 5.0), sharey=True)
    for ax, method in zip(axes, ('CardioQueue 226', 'No-AlphaGenome 210')):
        row = resolved[resolved.method.eq(method)].iloc[0]
        matrix = np.array([[row.tp, row.fn], [row.fp, row.tn]], dtype=int)
        percentages = 100 * matrix / matrix.sum(axis=1)[:, None]
        ax.imshow(percentages, cmap='Blues', vmin=0, vmax=100)
        for i in range(2):
            for j in range(2):
                ax.text(j, i, f'{matrix[i,j]}\n{percentages[i,j]:.1f}%', ha='center', va='center',
                        fontsize=14, color='white' if percentages[i,j]>55 else '#25323A')
        ax.set_xticks([0,1], ['Score ≥0.5', 'Score <0.5'])
        ax.set_yticks([0,1], ['2026 P/LP\n(n=170)', '2026 B/LB\n(n=279)'])
        ax.set_xlabel('Binary score-side assignment')
    save(fig, 'Figure_S6_2020_matched_resolved_test')
    # Redraw the original paired comparison with readable axes and the original
    # 2024 pathway explicitly named. All estimates remain frozen.
    benchmark=pd.read_csv(T/'Table_2_benchmark_and_ablation.tsv',sep='\t')
    ci=pd.read_csv(T/'Table_S2_gene_cluster_intervals.tsv',sep='\t')
    ci=ci[ci.metric.eq('paired_auroc')].iloc[0]
    temporal=pd.read_csv(T/'Table_S4_temporal_paired_intervals.tsv',sep='\t')
    delta=float(benchmark.auroc.iloc[0]-benchmark.auroc.iloc[1])
    fig,axes=plt.subplots(1,2,figsize=(12,4.3),gridspec_kw={'width_ratios':[1,1.4]})
    axes[0].errorbar(delta,0,xerr=[[delta-ci.ci95_low],[ci.ci95_high-delta]],
                     fmt='o',color='#176C91',capsize=4,ms=8,lw=2)
    axes[0].axvline(0,color='gray',ls=':')
    axes[0].set(xlim=(-0.002, 0.016), ylim=(-0.5, 0.7), yticks=[], xlabel='AUROC difference (CardioQueue − ablation)')
    axes[0].set_xticks([0,.005,.010,.015],['0.000','0.005','0.010','0.015'])
    axes[0].text(.001,.43,f'0.9868 vs 0.9806\nDifference {delta:+.4f}\n95% range: 0.0003 to 0.0118',fontsize=10)
    for i,r in enumerate(temporal.itertuples()):
        y=1-i
        axes[1].errorbar(r.effect,y,xerr=[[r.effect-r.ci95_low],[r.ci95_high-r.effect]],
                         fmt='o',color=['#D88426','#24917C'][i],capsize=4,ms=8,lw=2)
        axes[1].text(23,y,['22 vs 24','95 vs 89'][i],va='center',fontsize=10)
    axes[1].axvline(0,color='gray',ls=':')
    axes[1].set(xlim=(-14, 34), ylim=(-0.6, 1.6), yticks=[1, 0], yticklabels=['First 500', 'First 5,000'], xlabel='Difference in later P/LP found (CardioQueue − ablation)')
    axes[1].set_xticks([-10,0,10,20,30])
    fig.tight_layout(rect=(0,.06,1,1));save(fig,'Figure_S1_matched_ablation')
    print('Built main Figures 5–7, supplementary Figures S4–S7, and Tables S17–S21.')

if __name__=='__main__':main()
