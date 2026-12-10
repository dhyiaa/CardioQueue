"""Package only the new eligibility and error-audit displays (no general redraw)."""
from pathlib import Path
import sys,shutil
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle,FancyArrowPatch,Patch
from matplotlib.lines import Line2D
P=Path(__file__).resolve().parents[1];sys.path.insert(0,str(P/'figures_src'))
from cq_style import canvas,finish,PAL,MM,plt,label,legend
A=P/'analysis/issues_10_12'
MAPPING={76:'eligibility_flow',77:'resolution_by_eligibility',78:'other_unavailable_reasons',79:'errors_by_gene',80:'errors_by_consequence',81:'errors_by_source',82:'outcome_reconciliation',83:'other_raw_statuses'}
STEMS=['Figure_S16_2020_eligibility_flow','Figure_S17_historical_gene_errors','Figure_S18_benchmark_gene_errors','Figure_S19_consequence_errors']
def flow():
 d=pd.read_csv(A/'eligibility_flow.tsv',sep='\t');rates=pd.read_csv(A/'resolution_by_eligibility.tsv',sep='\t').set_index('group');fig,aa=canvas(height=165);ax=aa[0,0];ax.set(xlim=(0,170),ylim=(0,165));ax.set_aspect('equal');ax.axis('off')
 centers=[151,128,105,82,59,36];titles=['January 2020 VUS in the 60-gene panel','Unambiguous baseline VUS','Valid January 2024 coordinate link','Present in later modeling matrix','Unambiguous archive-to-matrix link','Original eligible baseline queue'];exclusions=['','Ambiguous baseline class','No valid 2024 coordinate link','Absent from later modeling matrix','Ambiguous mapping','Outside primary model scope']
 for i,r in enumerate(d.itertuples()):
  y=centers[i];patch=Rectangle((2,y-7),100,14,fc='white',ec=PAL['axis'],lw=.6);ax.add_patch(patch);text=f'{titles[i]}\nn = {r.remaining:,}'
  t=ax.text(4,y,text,fontsize=6.5,va='center');t._cq_box=patch
  if i:
   ax.add_patch(FancyArrowPatch((52,centers[i-1]-7),(52,y+7),arrowstyle='-|>',mutation_scale=6,shrinkA=0,shrinkB=0,lw=.8,color=PAL['axis']))
   branch=(centers[i-1]+y)/2;box=Rectangle((112,branch-8),56,16,fc='white',ec=PAL['axis'],lw=.6);ax.add_patch(box);txt=f'{exclusions[i]}\nExcluded: {r.excluded:,}'
   if i==2:txt+=f'\nAbsent: {int(r.excluded_absent_2024_archive):,}; invalid: {int(r.excluded_invalid_2024_coordinate):,}'
   t=ax.text(114,branch,txt,fontsize=6,va='center');t._cq_box=box;ax.add_patch(FancyArrowPatch((52,branch),(112,branch),arrowstyle='-|>',mutation_scale=6,shrinkA=0,shrinkB=0,lw=.7,color=PAL['axis']))
 # Terminal outcome boxes report the same stable-ID follow-up rules in both groups.
 for x,group,heading in [(2,'included_baseline_panel','Included'),(88,'excluded_baseline_panel','Excluded (all steps combined)')]:
  r=rates.loc[group];box=Rectangle((x,1),80,23,fc='white',ec=PAL['axis'],lw=.6);ax.add_patch(box)
  txt=f'{heading}: {int(r.n):,}\nVUS → P/LP: {int(r.plp):,} ({100*r.plp_fraction:.2f}%)\nVUS → B/LB: {int(r.blb):,} ({100*r.blb_fraction:.2f}%)\nStill VUS: {int(r.still_vus):,}; other/unavailable: {int(r.other_unavailable):,}'
  t=ax.text(x+2,12.5,txt,fontsize=6.2,va='center');t._cq_box=box
 finish(fig,STEMS[0],rect=(.005,.005,.995,.995))

def draw_error_panel(ax,d,which,show_labels=True,consequences=False):
 denominator='blb' if which=='fp' else 'plp';rate='false_positive_rate' if which=='fp' else 'false_negative_rate';low='fpr95_low' if which=='fp' else 'fnr95_low';high='fpr95_high' if which=='fp' else 'fnr95_high';count='false_positive' if which=='fp' else 'false_negative';key='blb' if which=='fp' else 'plp';total=int(d[denominator].sum());overall=d[count].sum()/total if total else np.nan
 for i,r in enumerate(d.itertuples()):
  n=getattr(r,denominator);k=getattr(r,count)
  if n:
   point=getattr(r,rate)*100;lo=getattr(r,low)*100;hi=getattr(r,high)*100;ax.errorbar(point,i,xerr=[[max(0,point-lo)],[max(0,hi-point)]],fmt='o',color=PAL[key],ms=3,elinewidth=.8,capsize=2,capthick=.8)
   txt=f'{k}/{n}'+(' †' if n<10 else '')
  else:txt='NE (0) †'
  ax.text(1.035,i,txt,transform=ax.get_yaxis_transform(),fontsize=6,va='center')
 ax.axvline(overall*100,color=PAL['random'],ls='--',lw=.6);names=[label(x) if consequences else x for x in d.group]
 ax.set_yticks(range(len(d)),names);ax.tick_params(axis='y',labelsize=6.5,labelleft=show_labels);ax.invert_yaxis();ax.set_ylim(len(d)-.5,-.5);ax.set_xlim(-1.5,101.5);ax.set_xticks([0,25,50,75,100]);ax.set_xlabel('False-positive rate (%)' if which=='fp' else 'False-negative rate (%)');ax.text(1.035,1.02,'Errors / n',transform=ax.transAxes,fontsize=6)

def gene(cohort,stem,height):
 d=pd.read_csv(A/'errors_by_gene.tsv',sep='\t');d=d[d.cohort.eq(cohort)].sort_values('group').reset_index(drop=True);fig,aa=canvas(1,2,height=height);draw_error_panel(aa[0,0],d,'fp');draw_error_panel(aa[0,1],d,'fn',False)
 legend(fig,[Line2D([],[],marker='o',ls='',color=PAL['blb']),Line2D([],[],marker='o',ls='',color=PAL['plp']),Line2D([],[],ls='--',color=PAL['random'])],['B/LB above 0.5','P/LP below 0.5','Overall class error rate'])
 finish(fig,stem,list(aa.flat),rect=(.01,.05,.90,.95),wpad=4.)

def consequence():
 d=pd.read_csv(A/'errors_by_consequence.tsv',sep='\t');fig,aa=canvas(2,2,height=165)
 for i,cohort in enumerate(['historical_2020','benchmark']):
  z=d[d.cohort.eq(cohort)].sort_values('group').reset_index(drop=True)
  draw_error_panel(aa[i,0],z,'fp',consequences=True);draw_error_panel(aa[i,1],z,'fn',False,True)
 legend(fig,[Line2D([],[],marker='o',ls='',color=PAL['blb']),Line2D([],[],marker='o',ls='',color=PAL['plp']),Line2D([],[],ls='--',color=PAL['random'])],['B/LB above 0.5','P/LP below 0.5','Overall class error rate'])
 finish(fig,STEMS[3],list(aa.flat),rect=(.01,.05,.90,.94),wpad=4.)

def main():
 for n,name in MAPPING.items():shutil.copyfile(A/(name+'.tsv'),P/f'tables/Table_S{n}_{name}.tsv')
 flow();gene('historical_2020',STEMS[1],175);gene('benchmark',STEMS[2],165);consequence()
 for stem in STEMS:
  for ext in ['pdf','svg','png']:shutil.copy2(P/'figures_final'/f'{stem}.{ext}',P/'figures'/f'{stem}.{ext}')
 print('New issues 10/12 Tables S76–S83 and Figures S16–S19 packaged; older figures untouched')
if __name__=='__main__':main()
