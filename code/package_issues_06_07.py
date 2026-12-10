"""Integrate existing verified aggregate selection and uncertainty evidence."""
from pathlib import Path
import json
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from figure_style import save_publication_figure
ROOT=Path(__file__).resolve().parents[1];A=ROOT/'analysis/issues_06_07';T=ROOT/'tables';F=ROOT/'figures'
def main():
 for n,name in [(65,'resolved_baselines'),(66,'consequence_composition'),(67,'af_composition'),(68,'headline_intervals')]:
  pd.read_csv(A/(name+'.tsv'),sep='\t').to_csv(T/f'Table_S{n}_{name}.tsv',sep='\t',index=False)
 report=json.loads((A/'REPORT.json').read_text());rows=[]
 for analysis in ['negative_control','adversarial_validation']:
  for key,value in report[analysis].items():rows.append(dict(analysis=analysis,field=key,value=json.dumps(value) if isinstance(value,list) else value))
 pd.DataFrame(rows).to_csv(T/'Table_S69_selection_diagnostics.tsv',sep='\t',index=False)
 # Population composition, with all categories retained in the source table.
 d=pd.read_csv(A/'consequence_composition.tsv',sep='\t');groups=['resolved','still_VUS'];labels=['Resolved (449)','Still VUS (6,934)']
 order=d.groupby('consequence').n.sum().sort_values(ascending=False).index.tolist()
 fig,axes=plt.subplots(1,2,figsize=(12,6));ax=axes[0]
 for j,g in enumerate(groups):
  z=d[d.group.eq(g)].set_index('consequence').fraction.reindex(order,fill_value=0)
  ax.barh(np.arange(len(order))+(j-.5)*.35,100*z,height=.35,label=labels[j])
 ax.set_yticks(range(len(order)),[s.replace('_variant','').replace('_',' ') for s in order]);ax.invert_yaxis();ax.set_xlabel('Records within outcome group (%)');ax.legend(fontsize=7)
 af=pd.read_csv(A/'af_composition.tsv',sep='\t').set_index('group');ax=axes[1]
 for j,g in enumerate(groups):
  z=af.loc[g];vals=[z.unknown,z.known-z.known_at_least001,z.known_at_least001]
  ax.bar(np.arange(3)+(j-.5)*.35,100*np.array(vals)/z.n,width=.35,label=labels[j])
 ax.set_xticks(range(3),['AF unknown','Known AF <0.001','Known AF ≥0.001'],rotation=20);ax.set_ylabel('Records within outcome group (%)');ax.legend(fontsize=7)
 for ext in ['png','pdf']:save_publication_figure(fig,F/f'Figure_S14_resolution_composition.{ext}')
 plt.close(fig)
 h=pd.read_csv(A/'headline_intervals.tsv',sep='\t').set_index('endpoint');fig=plt.figure(figsize=(9,6));grid=fig.add_gridspec(2,2,height_ratios=[2,1]);axes=[fig.add_subplot(grid[0,0]),fig.add_subplot(grid[0,1]),fig.add_subplot(grid[1,:])]
 for j,(endpoints,names,scale,xlabel) in enumerate([
  (['P_recovery_500','B_recovery_500','P_recovery_5000','B_recovery_5000'],['P/LP: 500','B/LB: 500','P/LP: 5,000','B/LB: 5,000'],100,'Observed outcome recovered (%)'),
  (['P_fold_random_500','B_fold_random_500','P_fold_random_5000','B_fold_random_5000'],['P/LP: 500','B/LB: 500','P/LP: 5,000','B/LB: 5,000'],1,'Fold enrichment over random'),
  (['resolved_PPV_at_05'],['Resolved PPV'],100,'PPV among observed resolutions (%)')]):
  ax=axes[j]
  for i,key in enumerate(endpoints):
   z=h.loc[key];ax.errorbar(z.estimate*scale,i,xerr=[[(z.estimate-z.ci95_low)*scale],[(z.ci95_high-z.estimate)*scale]],fmt='o',capsize=3,color='#176b90')
  ax.set_yticks(range(len(names)),names,fontsize=11);ax.invert_yaxis();ax.set_xlabel(xlabel,fontsize=11);ax.tick_params(labelsize=11);ax.grid(axis='x',alpha=.2)
  if j!=1:ax.set_xlim(0,102)
  else:ax.axvline(1,ls='--',color='0.5')
 for ext in ['png','pdf']:save_publication_figure(fig,F/f'Figure_S15_headline_uncertainty.{ext}')
 plt.close(fig)
 print('Tables S65–S69 and Figures S14–S15 packaged')
if __name__=='__main__':main()
