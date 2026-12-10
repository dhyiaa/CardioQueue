"""Render the issue-1 assessment from saved aggregate outputs only."""
from pathlib import Path
import pandas as pd

P=Path(__file__).resolve().parents[1]/'analysis/issue_01_baselines'
m=pd.read_csv(P/'metrics.tsv',sep='\t');ci=pd.read_csv(P/'paired_intervals.tsv',sep='\t')

def table(headers,rows):
    return '| '+' | '.join(headers)+' |\n|'+'|'.join(['---']*len(headers))+'|\n'+''.join('| '+' | '.join(map(str,row))+' |\n' for row in rows)

def found(cohort,comp,target,kind,budget):
    g=m[m.cohort.eq(cohort)&m.comparator.eq(comp)&m.endpoint.eq(target+'_found')&m.budget_kind.eq(kind)]
    g=g[g.budget.eq(budget)]
    a=g[g.method.eq('CardioQueue')].iloc[0];b=g[~g.method.eq('CardioQueue')].iloc[0]
    return a,b

names={'gene_prior':'Training-only gene prior','gene_consequence_prior':'Training-only gene + consequence prior',
    'consequence_rule':'Fixed consequence severity','frequency_missing_last':'Frequency, unknown last',
    'consequence_frequency_missing_last':'Consequence then frequency, unknown last within tiers',
    'logistic_consequence_frequency':'Fitted consequence + frequency',
    'logistic_gene_consequence_frequency':'Fitted gene + consequence + frequency'}
rows=[]
for comp,label in names.items():
    a,b=found('historical_2020',comp,'P','fixed',500);c,d=found('historical_2020',comp,'B','fixed',500)
    rows.append([label,f'{a.estimate:.2f} / {b.estimate:.2f}',f'{c.estimate:.2f} / {d.estimate:.2f}'])
text='''# Issue 1: stronger baselines — analysis and assessment

30 November 2026. **Status: core local comparator analysis completed; issue remains open for author assessment, specialist frequency parameters, historical CardioBoost expansion and manuscript integration.** All outputs are exploratory. The primary model, manuscript and supplement have not been changed.

## Main finding

CardioQueue outperformed the tested simple rules on the 2020 queue's first-500 P/LP point estimates, but the strongest simple model's paired interval included zero. For B/LB recovery, fixed logistic consequence/frequency baselines matched or exceeded CardioQueue. The current evidence therefore does not establish a uniform review-budget advantage for the integrated model. This is the key qualification to carry into revision.

## Complete historical queue: same 7,699 records, separate 500-record budgets

Every cell is **CardioQueue / baseline**. Fractions arise from exact expected recovery under uniform ordering inside score ties. They are not observed fractions of variants. The unchanged CardioQueue counts reproduce 62/170 P/LP and 177/279 B/LB. High and low directions are alternative budgets and cannot be added as one 500-record workflow.

'''+table(['Baseline','Later P/LP found: CQ / baseline','Later B/LB found: CQ / baseline'],rows)
text+='''
The fitted baselines are fixed L2 logistic regressions trained only on the original 9,559 training records, with no outcome-based hyperparameter search. They use training-derived numerical imputation and an explicit frequency-missing indicator. They provide a stronger test than a hand-crafted severity ordering. Their performance cannot be attributed solely to measured AF: missingness and consequence patterns can also supply signal.

## Paired conditional uncertainty at 500 records

Differences below are **CardioQueue minus baseline** target counts, from 2,000 paired case-normalized gene-cluster resamples of fixed scores. These intervals omit model fitting, architecture-selection and selective-resolution uncertainty. They are exploratory, without multiplicity adjustment; an interval crossing zero does not establish equivalence.

'''
rows=[]
for comp in ['gene_consequence_prior','logistic_consequence_frequency','logistic_gene_consequence_frequency']:
    for target in ['P','B']:
        z=ci[ci.cohort.eq('historical_2020')&ci.comparator.eq(comp)&ci.endpoint.eq(target+'_found')&ci.budget_kind.eq('fixed')].iloc[0]
        rows.append([names[comp],target,f'{z.paired_difference_cq_minus_baseline:+.2f}',f'[{z.ci95_low:+.2f}, {z.ci95_high:+.2f}]'])
text+=table(['Baseline','Target','Difference','Conditional 95% interval'],rows)
text+='''
For the strongest simple gene/consequence/frequency baseline, the first-500 P/LP advantage is uncertain and the B/LB point estimate favors the baseline. We should not promote the model by omitting this comparator, adjusting its specification after seeing outcomes, or substituting a weaker comparator.

## Established predictors: matching eligible and scored records

Each row uses its own matched subset. CardioQueue is reranked within that subset; its full-queue counts must not be transferred to these rows. The same fixed budget represents different queue fractions across subsets. The complete tables also report common percentage budgets and the common missense intersection.

'''
rows=[]
for comp in ['REVEL','AlphaMissense_direct','AlphaMissense_fallback','CADD_PHRED','SpliceAI_all_scored']:
    a,b=found('historical_2020',comp,'P','fixed',500);c,d=found('historical_2020',comp,'B','fixed',500)
    rows.append([comp,int(a.n),f'{a.queue_fraction:.1%}',f'{a.estimate:.2f} / {b.estimate:.2f}',f'{c.estimate:.2f} / {d.estimate:.2f}'])
text+=table(['Comparator','Matched n','500 as queue share','P/LP CQ / comparator','B/LB CQ / comparator'],rows)
text+='''
SpliceAI measures splice effects, so its all-scored analysis is a molecular-effect proxy rather than a universal pathogenicity-tool competition. A separately reported splice-consequence subset is more relevant but smaller. REVEL and AlphaMissense analyses require missense SNVs. Direct AlphaMissense and dbNSFP-fallback results remain distinct. No missing predictor score was imputed as zero. Individual coverage can be selective and does not demonstrate transport to all VUS.

The common REVEL/direct-AlphaMissense/CADD historical intersection contains 5,926 records. At 500 high-score ranks CardioQueue finds 53 P/LP versus 48.89 REVEL, 46 AlphaMissense and 27.22 CADD. In the paired comparison with REVEL the count interval crosses zero; the point estimate alone does not demonstrate superiority. All estimates and intervals are retained in the TSV files.

## Classified benchmark

The same 775 alleles and unchanged benchmark scores reproduce AUROC 0.986820 and TP427/FN9/FP30/TN309. Baselines use the original 35,796 training records and recorded observation weights; 1,233 candidate evaluation alleles remain quarantined. The 20% full-benchmark review budget is 155 alleles. Simple consequence-based baselines already retrieve nearly all of that budget as P/LP, so a higher AUROC need not translate into a large budget gain.

'''
rows=[]
for comp in ['gene_prior','gene_consequence_prior','logistic_consequence_frequency','logistic_gene_consequence_frequency','REVEL','AlphaMissense_direct','CADD_PHRED','CardioBoost_no_training_or_HiRO']:
    g=m[m.cohort.eq('benchmark')&m.comparator.eq(comp)&m.endpoint.eq('resolved_AUROC')]
    a=g[g.method.eq('CardioQueue')].iloc[0];b=g[~g.method.eq('CardioQueue')].iloc[0]
    u,v=found('benchmark',comp,'P','fraction',int(__import__('math').ceil(.2*a.n)))
    rows.append([comp,int(a.n),f'{a.estimate:.4f} / {b.estimate:.4f}',int(u.budget),f'{u.estimate:.2f} / {v.estimate:.2f}'])
text+=table(['Comparator','Matched n','AUROC CQ / comparator','20% budget','P/LP CQ / comparator'],rows)
text+='''
CardioBoost strict local-rare matching reproduces 143 alleles and 29 versus 28 P/LP at 20%; removing released-training matches and HiRO-linked alleles leaves 118 and 24 versus 23. Those are current CardioQueue scores, not performance transferred from the earlier 300-input model. Disease-panel score averaging is a local convention, with a single-panel sensitivity retained. Only 20 historical queue alleles have an existing strict locally rare CardioBoost mapping; that is an insufficient basis for a whole-queue head-to-head claim. No new external submissions of variants were made.

## Selection and coverage findings

- Trustworthy population-max AF is available for 6,330/7,699 records: 5,939 observed and 391 confirmed absent. Unknown/not-joined frequency remains unknown for 1,369 records.
- That frequency-complete subset includes only 93/170 later P/LP but 278/279 later B/LB records. It is strongly outcome-selective; its scores and recovery must not be compared directly to the entire queue.
- On the 6,330 matched records at budget 500, CardioQueue finds 45 P/LP versus frequency-only 31.14, and 177 B/LB versus 111. Against consequence-then-frequency it finds 45 versus 35.73 P/LP and 177 versus 102 B/LB. These are available-case comparisons, separate from the full-queue missing-last policies.
- Gene symbols are case-normalized before fitting priors and clustering: this produces 52 historical evaluation groups, whereas previous raw-symbol historical analyses used 53. The difference needs reconciliation under issue 2; it does not change queue membership or the original score anchors.
- The 449-record resolved-subset AUROC is 0.9906 for CardioQueue, versus 0.9667 for fitted consequence/frequency and 0.9775 after adding gene. These remain conditional-on-resolution results and do not determine queue yield by themselves.

## Work still required before closing issue 1

1. **Author assessment and manuscript integration:** decide which transparent comparisons belong in the main text and SI. Favorable and unfavorable findings must both be reported. Existing statements that no matched predictor comparisons were performed will need revision once integration is authorized.
2. **Whiffin credible-AF implementation:** the generic AF comparisons above are not a disease-specific maximum-credible-AF rule. Approved gene–disease assignments, mechanisms, prevalence, penetrance and heterogeneity parameters plus appropriate frequency/count inputs are still needed. No universal parameter set was invented.
3. **ClinVar metadata review policy:** baseline-date submitter, review-status and conflict policies have now been evaluated in a separate post hoc amendment; see [metadata results](METADATA_REPORT.md). They are operational references, not biological pathogenicity predictors or observed usual care. Benchmark current metadata were not used as predictors because they can encode reference-label construction.
4. **CardioBoost expansion, if required:** existing strict mapping gives limited historical coverage. Expanding it requires a separate audited executable-input/molecular mapping workflow, with availability and applicability documented. Twenty existing mapped queue alleles do not establish full coverage.
5. **Adjacent issues:** post-baseline annotations, evidence circularity and eligibility remain issues 3, 4 and 10. These comparisons do not repair them. Full headline uncertainty, beyond paired comparisons, remains issue 7.

## Reproduction and checks

From the project root:

```sh
Rscript main_cardioqueue/code/extract_issue_01_cardioboost_keys.R
project_support/.venv_baselines/bin/python main_cardioqueue/code/compare_issue_01_baselines.py
project_support/.venv_baselines/bin/python main_cardioqueue/code/test_issue_01_baselines.py
project_support/.venv_baselines/bin/python main_cardioqueue/code/compare_issue_01_metadata.py
project_support/.venv_baselines/bin/python main_cardioqueue/code/report_issue_01_baselines.py
```

Use `environment.txt` for the recorded dependency versions. The environment and all notation keys remain ignored local material. Tests compare exact tie expectations with exhaustive permutations, weighted bootstrap AUC with an independent library implementation, multiplicity-weighted ranks with explicit expanded records, missing-last ordering in both directions, and evaluation-label changes leaving fitted baseline scores unchanged. The runner asserts original cohort counts, frozen historical model hash, original confusion matrices, training/test disjointness, benchmark quarantine and one-to-one joins.

Files: [protocol](PROTOCOL.md), [coverage](coverage.tsv), [all metrics](metrics.tsv), [paired intervals](paired_intervals.tsv), [consequence coverage](consequence_coverage.tsv), [source/output hashes and training audits](MANIFEST.json), [external method sources](METHOD_SOURCES.md). These are aggregate research outputs, separate from the current submission manifest.
'''
(P/'REPORT.md').write_text(text)
print('Issue 1 report rendered from aggregate outputs')
