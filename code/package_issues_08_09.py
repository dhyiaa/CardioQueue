"""Package aggregate budget/history evidence and shared-style figure."""
from pathlib import Path
import pandas as pd
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from figure_style import save_publication_figure
P=Path(__file__).resolve().parents[1];A=P/'analysis/issues_08_09'
def main():
 for i,name in enumerate(['budget_yield','yield_contrasts','window_curves','window_contrasts','weight_audit','fit_metrics'],70):
  d=pd.read_csv(A/(name+'.tsv'),sep='\t')
  if i==74:
   audit=pd.read_csv(A/'review_encoding_audit.tsv',sep='\t')
   raw=audit.groupby(['partition','legacy_code']).apply(lambda g:json.dumps(dict(zip(g.ReviewStatus,g.n.astype(int)))),include_groups=False).rename('raw_status_counts').reset_index().rename(columns={'legacy_code':'review_stars'})
   d=d.merge(raw,on=['partition','review_stars'],how='left',validate='one_to_one')
  if i==70:
   random=[]
   for budget in [500,5000]:random.append(dict(method='random_expected_yield',budget=budget,queue_n=7699,queue_fraction=budget/7699,plp_total=170,found=budget*170/7699,records_per_plp=7699/170))
   d=pd.concat([d,pd.DataFrame(random)],ignore_index=True)
  d.to_csv(P/f'tables/Table_S{i}_{name}.tsv',sep='\t',index=False)
 d=pd.read_csv(A/'window_curves.tsv',sep='\t');keys=d.cohort.drop_duplicates();fig,axes=plt.subplots(3,2,figsize=(10,8.5))
 labels={'CardioQueue':'CardioQueue','logistic_consequence_frequency':'Consequence + AF','logistic_gene_consequence_frequency':'Gene + consequence + AF'}
 for ax,key in zip(axes.flat,keys):
  for name,label in labels.items():
   z=d[d.cohort.eq(key)&d.method.eq(name)];ax.plot(z.queue_fraction*100,z.recovery*100,label=label,linewidth=1.5)
  ax.plot([0,20],[0,20],ls='--',color='.6',label='Random expectation');ax.set_xlim(0,20.5);ax.set_ylim(0,102);ax.set_xticks([0,5,10,15,20]);ax.set_xlabel('Queue selected (%)',fontsize=11);ax.set_ylabel('Later P/LP recovered (%)',fontsize=11);ax.tick_params(labelsize=11);ax.grid(alpha=.15)
 axes.flat[0].legend(fontsize=8,loc='lower right')
 for ext in ['png','pdf']:save_publication_figure(fig,P/f'figures/Figure_8_percentage_window_comparisons.{ext}')
 plt.close(fig)
 print('Tables S70–S75 and Figure 8 packaged')
if __name__=='__main__':main()
