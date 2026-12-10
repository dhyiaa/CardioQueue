"""Package only the new issue13 diagnostics and issue14 evidence map."""
from pathlib import Path
import shutil,sys
import pandas as pd
import numpy as np
from matplotlib.lines import Line2D
P=Path(__file__).resolve().parents[1];sys.path.insert(0,str(P/'figures_src'))
from cq_style import canvas,finish,PAL,legend
A=P/'analysis/issues_13_14'
MAPPING={84:'calibration_metrics',85:'calibration_bins',86:'calibration_folds',87:'prevalence_sensitivity',88:'queue_precision',89:'prior_art_evidence'}
STEMS=['Figure_S20_crossfit_calibration','Figure_S21_queue_observed_precision']
def calibration():
 d=pd.read_csv(A/'calibration_bins.tsv',sep='\t');fig,aa=canvas(1,2,height=90)
 for ax,cohort in zip(aa.flat,['benchmark','resolved_2020']):
  ax.plot([0,1],[0,1],color=PAL['random'],ls='--',lw=.8)
  for method,color,marker,ls in [('raw',PAL['cq'],'o','-'),('crossfit_sigmoid',PAL['variant'],'s','-.')]:
   z=d[d.cohort.eq(cohort)&d.method.eq(method)&d.n.gt(0)].sort_values('mean_prediction');ax.plot(z.mean_prediction,z.observed_fraction,color=color,ls=ls,lw=1.)
   for r in z.itertuples():ax.errorbar(r.mean_prediction,r.observed_fraction,yerr=[[max(0,r.observed_fraction-r.wilson95_low)],[max(0,r.wilson95_high-r.observed_fraction)]],fmt=marker,mfc='white' if r.small_n else color,mec=color,color=color,ms=3.5,capsize=2,elinewidth=.8,mew=.8)
  ax.set(xlabel='Mean predicted value',ylabel='Observed P/LP fraction',xlim=(-.02,1.02),ylim=(-.02,1.02));ax.set_xticks([0,.25,.5,.75,1]);ax.set_yticks([0,.25,.5,.75,1]);ax.set_box_aspect(1)
 legend(fig,[Line2D([],[],color=PAL['cq'],marker='o',lw=1),Line2D([],[],color=PAL['variant'],marker='s',ls='-.',lw=1),Line2D([],[],color=PAL['random'],ls='--',lw=.8)],['Raw score','Cross-fitted sigmoid','Identity'])
 finish(fig,STEMS[0],list(aa.flat),rect=(.015,.02,.99,.90))

def precision():
 d=pd.read_csv(A/'queue_precision.tsv',sep='\t');fig,aa=canvas(1,2,height=85)
 ax=aa[0,0];ax.plot(d.queue_fraction*100,d.observed_plp_yield*100,color=PAL['cq'],lw=1.4);ax.axhline(170/7699*100,color=PAL['random'],ls='--',lw=.8)
 for k in [500,5000]:
  r=d[d.k.eq(k)].iloc[0];ax.plot(r.queue_fraction*100,r.observed_plp_yield*100,'o',mfc='white',mec=PAL['cq'],ms=3.5,mew=.8);ax.annotate(f'{k:,}',(r.queue_fraction*100,r.observed_plp_yield*100),xytext=(4,5),textcoords='offset points',fontsize=6)
 ax.set(xlim=(0,100),ylim=(0,26),xlabel='Queue examined (%)',ylabel='Later P/LP / all selected (%)')
 ax=aa[0,1];ax.plot(d.queue_fraction*100,d.resolved_ppv*100,color=PAL['cq'],lw=1.4);ax.plot(d.queue_fraction*100,d.known_binary_fraction*100,color=PAL['mid'],ls=':',lw=1.)
 ax.set(xlim=(0,100),ylim=(0,103),xlabel='Queue examined (%)',ylabel='Selected-record fraction (%)')
 for ax in aa.flat:ax.set_xticks(range(0,101,20));ax.set_box_aspect(1)
 # Separate axis legends identify denominators; explanations remain in the caption.
 aa[0,0].legend([Line2D([],[],color=PAL['cq'],lw=1.4),Line2D([],[],color=PAL['random'],ls='--',lw=.8)],['Observed P/LP yield','Random expected yield'],fontsize=6,loc='upper right')
 aa[0,1].legend([Line2D([],[],color=PAL['cq'],lw=1.4),Line2D([],[],color=PAL['mid'],ls=':',lw=1)],['P/LP / binary-resolved','Binary-resolved / all selected'],fontsize=6,loc='center right')
 finish(fig,STEMS[1],list(aa.flat),rect=(.015,.02,.99,.94))

def main():
 for n,name in MAPPING.items():shutil.copyfile(A/(name+'.tsv'),P/f'tables/Table_S{n}_{name}.tsv')
 calibration();precision()
 for stem in STEMS:
  for ext in ['png','pdf','svg']:shutil.copyfile(P/'figures_final'/f'{stem}.{ext}',P/'figures'/f'{stem}.{ext}')
 print('Tables S84–S89 and Figures S20–S21 packaged; earlier figures untouched')
if __name__=='__main__':main()
