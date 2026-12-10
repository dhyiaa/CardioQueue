"""Report the separate fixed-threshold abstention experiment from aggregates."""
from figure_style import save_publication_figure
from pathlib import Path
import json,hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'analysis/secondary_abstention_20261115'

def pct(x):return f'{100*float(x):.2f}%'
def main():
 data=pd.read_csv(OUT/'Table_observed_outcomes_by_score_group.tsv',sep='\t')
 metrics=pd.read_csv(OUT/'Table_resolved_policy_metrics.tsv',sep='\t')
 main=data[data.model=='CardioQueue 226']
 m=metrics[metrics.model=='CardioQueue 226'].set_index('policy')
 old=m.loc['existing_0.5'];new=m.loc['fixed_0.1_0.9_abstention']
 categories=['later_plp','later_blb','still_vus','other_or_unavailable']
 labels=['Later P/LP (n=170)','Later B/LB (n=279)','Still VUS (n=6,934)','Other/unavailable (n=316)']
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'pdf.fonttype':42,'ps.fonttype':42})
 fig,axes=plt.subplots(1,2,figsize=(13.8,5.8),gridspec_kw={'width_ratios':[2,3]})
 for ax,policy,zones,title,heads in [
  (axes[0],'existing_0.5',['low','high'],'Existing 0.5 policy',['Low score\n<0.5\nn=1,416','High score\n≥0.5\nn=6,283']),
  (axes[1],'fixed_0.1_0.9_abstention',['low','deferred','high'],'Secondary fixed 0.1/0.9 policy',['Low score\n<0.1\nn=934','Deferred\n0.1–0.9\nn=2,511','High score\n>0.9\nn=4,254'])]:
  group=main[main.policy==policy];counts=group.pivot(index='observed_2026_class',columns='score_group',values='count').loc[categories,zones].to_numpy()
  values=counts/counts.sum(axis=1,keepdims=True)
  ax.imshow(values,cmap='Blues',vmin=0,vmax=1,aspect='auto')
  for i in range(4):
   for j in range(len(zones)):
    ax.text(j,i,f'{counts[i,j]:,}\n({values[i,j]:.1%})',ha='center',va='center',color='white' if values[i,j]>.52 else '#18314b',fontsize=12)
  ax.set_xticks(range(len(zones)),heads,fontsize=11);ax.set_yticks(range(4),labels if ax is axes[0] else ['']*4)
  ax.tick_params(length=0);ax.set_xticks(np.arange(-.5,len(zones)),minor=True);ax.set_yticks(np.arange(-.5,4),minor=True)
  ax.grid(which='minor',color='white',linewidth=2);ax.tick_params(which='minor',length=0)
  for spine in ax.spines.values():spine.set_visible(False)
 fig.subplots_adjust(left=.185,right=.985,top=.84,bottom=.23,wspace=.13)
 for ext in ['png','pdf']:save_publication_figure(fig, OUT / f'Figure_A_observed_outcome_groups.{ext}', dpi=400, bbox_inches='tight')
 plt.close(fig)
 fig,ax=plt.subplots(figsize=(10.8,4.4))
 colors=['#236d93','#d68532','#b6bdc7']
 for i,(label,row) in enumerate([('Existing 0.5',old),('Fixed 0.1/0.9',new)]):
  counts=[int(row.correct_directed_resolved_n),int(row.wrong_directed_resolved_n),int(row.deferred_resolved_n)]
  left=0
  for j,(count,color) in enumerate(zip(counts,colors)):
   width=count/449*100
   ax.barh(i,width,left=left,height=.47,color=color,label=['Concordant assignment','Discordant assignment','Deferred'][j] if i==1 else None)
   if count:ax.text(left+width/2,i,str(count),ha='center',va='center',fontweight='bold',fontsize=11,color='white' if j<2 else '#203047')
   left+=width
  ax.text(101.5,i,f'Coverage {row.resolved_assignment_coverage:.1%}\nAccuracy among assigned {row.accepted_only_accuracy:.1%}',ha='left',va='center',fontsize=10)
 ax.set_yticks([0,1],['Existing 0.5','Fixed 0.1/0.9']);ax.invert_yaxis();ax.set_xlim(0,100);ax.set_xticks([0,20,40,60,80,100]);ax.set_xlabel('Share of all 449 records with observed binary resolution (%)')
 ax.spines[['top','right','left']].set_visible(False);ax.tick_params(axis='y',length=0);ax.legend(loc='upper center',bbox_to_anchor=(.5,1.16),ncol=3,frameon=False,fontsize=9)
 fig.subplots_adjust(left=.16,right=.74,top=.72,bottom=.25)
 for ext in ['png','pdf']:save_publication_figure(fig, OUT / f'Figure_B_coverage_tradeoff.{ext}', dpi=400, bbox_inches='tight')
 plt.close(fig)
 def get(zone,category):return int(main[(main.policy=='fixed_0.1_0.9_abstention')&(main.score_group==zone)&(main.observed_2026_class==category)]['count'].iloc[0])
 text='''# Secondary fixed 0.1/0.9 abstention policy — 15 November 2026

The user requested this as a separate secondary experiment. The saved January 2020 CardioQueue fit was scored on the same 7,699 eligible VUS; no model was retrained and no threshold was optimized. The paired 210-input fit is included as an additional sensitivity. This is a different decision policy on existing binary scores, not a trained three-class model.

## Fixed definitions and verification

- Low: score <0.1.
- Deferred: 0.1≤score≤0.9.
- High: score >0.9.
- Reference policy: score <0.5 versus score ≥0.5.

The thresholds follow the user's request and were recorded in `protocol.json` before evaluation. No records in either fit scored exactly 0.1, 0.5 or 0.9, so using strict versus inclusive outer boundaries would not change these observed counts. All four input hashes and both saved-model hashes match the earlier full-queue analysis. Every 0.5 outcome count reproduced Table S30.

## Complete CardioQueue queue

|Observed 2026 class|Low <0.1|Deferred 0.1–0.9|High >0.9|Total|
|---|---:|---:|---:|---:|
'''
 for category,label in zip(categories,['P/LP','B/LB','Still VUS','Other/unavailable']):
  counts=[get(z,category) for z in ['low','deferred','high']]
  text+=f"|{label}|{counts[0]:,}|{counts[1]:,}|{counts[2]:,}|{sum(counts):,}|\n"
 text+='''|All records|934|2,511|4,254|7,699|

High/low assignment covers 5,188/7,699 (67.4%) records; 2,511/7,699 (32.6%) are deferred. Of all 6,934 still-VUS records, 2,252 (32.5%) are deferred and 4,682 (67.5%) remain in the outer groups. The middle contains 2,252/2,511 (89.7%) still VUS, compared with 90.1% in the complete queue. Thus the middle is not a distinct, enriched learned VUS class. Still-VUS records in outer groups have unknown binary correctness.

The high group contains 160/4,254 (3.8%) observed P/LP and 4,014/4,254 (94.4%) still VUS. The low group contains 232/934 (24.8%) observed B/LB and 668/934 (71.5%) still VUS. These are snapshot composition fractions, not biological predictive values.

![Observed outcomes by score group](Figure_A_observed_outcome_groups.png)

## Comparison among the 449 observed binary resolutions

|Quantity|Existing 0.5|Fixed 0.1/0.9|
|---|---:|---:|
'''
 comparisons=[('Resolved records receiving high/low assignments',f'{int(old.assigned_resolved_n)}/449',f'{int(new.assigned_resolved_n)}/449'),
 ('Resolved assignment coverage',pct(old.resolved_assignment_coverage),pct(new.resolved_assignment_coverage)),
 ('Resolved records deferred','0','38: 8 P/LP and 30 B/LB'),
 ('Concordant assigned labels',str(int(old.correct_directed_resolved_n)),str(int(new.correct_directed_resolved_n))),
 ('Discordant assigned labels',str(int(old.wrong_directed_resolved_n)),str(int(new.wrong_directed_resolved_n))),
 ('Accuracy among assigned resolved records',pct(old.accepted_only_accuracy),pct(new.accepted_only_accuracy)),
 ('PPV among resolved high-score records',pct(old.resolved_high_ppv),pct(new.resolved_high_ppv)),
 ('NPV among resolved low-score records',pct(old.resolved_low_npv),pct(new.resolved_low_npv)),
 ('Sensitivity within assigned resolved P/LP',pct(old.accepted_only_sensitivity),pct(new.accepted_only_sensitivity)),
 ('Specificity within assigned resolved B/LB',pct(old.accepted_only_specificity),pct(new.accepted_only_specificity)),
 ('High-group capture of all 170 later P/LP',f'{int(old.high_later_plp_tp)}/170 ({pct(old.high_capture_of_all_later_plp)})',f'{int(new.high_later_plp_tp)}/170 ({pct(new.high_capture_of_all_later_plp)})'),
 ('Low-group capture of all 279 later B/LB',f'{int(old.low_later_blb_tn)}/279 ({pct(old.low_capture_of_all_later_blb)})',f'{int(new.low_later_blb_tn)}/279 ({pct(new.low_capture_of_all_later_blb)})')]
 for a,b,c in comparisons:text+=f'|{a}|{b}|{c}|\n'
 text+='''
Among resolved nondeferred records, the secondary matrix is TP160/FN2/FP17/TN232 (n=411). Eight P/LP and 30 B/LB are deferred and excluded from those accepted-only sensitivity/specificity calculations. High-group capture among *all* later P/LP is 160/170=94.12%, distinct from accepted-only sensitivity 160/162=98.77%. Low-group capture among *all* later B/LB is 232/279=83.15%, distinct from accepted-only specificity 232/249=93.17%.

The 15 fewer discordant assignments are achieved while withholding 38 decisions, including 23 previously concordant assignments and 15 previously discordant ones. Correct-directed assignments across the original 449 records fall from 415 to 392; this is a coverage/accuracy tradeoff, not an across-the-board performance improvement. NPV is essentially unchanged and slightly lower. Continuous-score AUROC and average precision are unchanged because scores are unchanged. No significance, equivalence, noninferiority or clinical-safety claim is made.

![Coverage and concordance comparison](Figure_B_coverage_tradeoff.png)

## Matched ablation without AlphaGenome

The same fixed policy for the 210-input fit assigns 407/449 resolved records, defers 10 later P/LP and 32 later B/LB, and gives 393 concordant and 14 discordant assignments. Assigned-only accuracy is 96.56%, PPV 92.44% and NPV 99.57%. These are exploratory matched-fit results; no superiority inference or clinical probability calibration follows. Complete all-outcome group counts and metrics for both fits are in the aggregate tables.

## Interpretation and scope

The policy provides a useful secondary selective-prediction analysis: it reduces discordant observed binary-label assignments at the cost of deferral and reduced capture. It does not establish a VUS predictor or solve the unresolved-outcome problem. Most persistent VUS receive outer-group scores. Deferred status is not confirmed VUS, outer-group status does not amend a clinical classification, and score magnitudes are not calibrated clinical probabilities.

All binary metrics condition on observed 2026 ClinVar resolution, with no independent expert gold standard. Accepted-only metrics additionally condition on a score-based selection. The selected model, post-baseline annotations, later-derived cohort eligibility, shared evidence and selective resolution retain their existing limitations. This side analysis cannot establish prospective error rates, safe clinical exclusion or model-caused reclassification.

The primary model, threshold0.5, manuscript/SI and submission figure package remain unchanged. These files are separate exploratory research outputs. The original 2020→2026 model was not frozen prospectively to 2020 predictors. No participant-linked or variant-level predictions were written.

## Files

- `protocol.json`: user-specified cutoffs and scope, recorded before evaluation.
- `manifest.json`: input/model hashes, deterministic score-vector hashes and aggregate-output hashes.
- `Table_observed_outcomes_by_score_group.tsv`: all observed outcomes, group counts and denominators, both fits/policies.
- `Table_resolved_policy_metrics.tsv`: coverage, deferral, conditional metrics and all-class capture fractions.
- `Table_score_boundary_audit.tsv`: exact cutoff equality counts.
- Figures A–B: PNG at 400 dpi and vector PDF, independent of the submission figure package.
- Code: `code/run_2020_abstention_policy.py` and `code/report_2020_abstention_policy.py` in the main model package.
'''
 (OUT/'REPORT.md').write_text(text)
 artifact_paths=[p for p in OUT.iterdir() if p.is_file() and p.name!='artifact_manifest.json']
 (OUT/'artifact_manifest.json').write_text(json.dumps({p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(artifact_paths)},indent=2)+'\n')
 print('Secondary report and two 400-dpi/vector figures built from verified aggregate results')

if __name__=='__main__':main()
