#!/usr/bin/env python3
"""Summarize the single prespecified 2020-input restriction experiment."""
from figure_style import save_publication_figure
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
A,T,F=ROOT/'analysis',ROOT/'tables',ROOT/'figures'

def main():
    q=pd.read_csv(T/'Table_S27_restricted_input_queue_recovery.tsv',sep='\t')
    delta=pd.read_csv(T/'Table_S28_restricted_input_paired_differences.tsv',sep='\t')
    binary=pd.read_csv(T/'Table_S29_restricted_input_resolved_test.tsv',sep='\t')
    audit=pd.read_csv(T/'Table_S26_restricted_input_audit.tsv',sep='\t').fillna('')
    protocol=json.loads((A/'restricted_input_sensitivity_protocol_20261115.json').read_text())
    assert audit.action.eq('retain').sum()==42 and audit.action.eq('remove').sum()==184
    assert len(q)==80 and q.groupby(['model','direction','budget']).found.sum().eq(q.groupby(['model','direction','budget']).budget.first()).all()
    plt.rcParams.update({'font.size':11,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    fig,axes=plt.subplots(1,3,figsize=(15,5.5))
    for ax,target,title in zip(axes[:2],('later_plp','later_blb'),('Later P/LP: first 500 high ranks','Later B/LB: first 500 low ranks')):
        r=delta[delta.outcome.eq(target)].iloc[0]
        expected=500*(170 if target=='later_plp' else 279)/7699
        values=[r.baseline_found,r.restricted_found,expected]
        ax.bar([0,1,2],values,color=['#176C91','#AD638B','#ADB6BF'],width=.65)
        for i,v in enumerate(values):ax.text(i,v+max(values)*.035,f'{v:.1f}' if i==2 else str(int(v)),ha='center')
        ax.set_xticks([0,1,2],['Main 226','Restricted 42','Random\nexpectation'])
        ax.set(ylabel=('Later P/LP found in first 500' if target=='later_plp' else 'Later B/LB found in first 500'), ylim=(0, max(values) * 1.24))
        ax.grid(axis='y',alpha=.18);ax.set_axisbelow(True)
    ax=axes[2]
    for y,r in enumerate(delta.itertuples()):
        ax.errorbar(r.difference_restricted_minus_baseline,y,
                    xerr=[[r.difference_restricted_minus_baseline-r.gene_bootstrap_95_low],
                          [r.gene_bootstrap_95_high-r.difference_restricted_minus_baseline]],
                    fmt='o',color='#AD638B',capsize=4,ms=7)
    ax.axvline(0,color='gray',ls=':');ax.set_yticks([0,1],['Later P/LP','Later B/LB'])
    ax.invert_yaxis();ax.set(xlabel='Restricted − main: labels found')
    ax.grid(axis='x',alpha=.18)
    fig.tight_layout(rect=(0,.06,1,.92))
    for ext in ('png','pdf'):save_publication_figure(fig, F / f'Figure_S9_restricted_input_sensitivity.{ext}', dpi=400, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    lines=['# Conservative restricted-input sensitivity — 15 November 2026\n',
        '## Question and fixed design\n',
        'Does the full-queue 2020→2026 ranking retain signal after removing direct allele-annotation proxies and later population/curation context? This is one deliberately conservative joint removal, not a feature search or an isolated HGVS-effect estimate. The feature audit and protocol were written before fitting/evaluating the restricted model.\n',
        'The same source hashes, 9,559 training and 1,688 validation rows, equal observation weights, seed 20260702, CatBoost depth 6/learning rate .035/L2=6/max1500, and PRAUC early stopping after 80 rounds were used. The restricted fit selected iteration 65 versus 162 for the saved main historical fit. All 7,699 baseline VUS were excluded from fitting and validation. The exact 226-input first-500 and resolved-label counts were independently reproduced before comparing the refit. Train/validation ID digests and binary hashes are in the manifest; local binaries remain ignored.\n',
        '## Inputs\n',
        '**184 removed, 42 retained.** Removal includes every HGVS string, gene/transcript/protein identifiers and transcript counts, amino-acid positional/codon proxies, later gnomAD/dbNSFP population-frequency observations and flags, curated UniProt/InterPro context, ClinGen/panel metadata, MANE/canonical transcript flags, and other annotation-processing/availability metadata. The retained set is generic consequence, amino-acid substitution and conservation fields plus the complete 16-field AlphaGenome block, including its availability flags. Full per-field reasons: Table S26.\n',
        'AlphaGenome, conservation and transcript consequence annotations remain later-generated. Their numeric/missingness patterns may still encode information or ascertainment. Thus this experiment does not produce a time-frozen 2020 model, rule out all leakage, or isolate whether any one removed field caused optimism. Removing population frequency also removes legitimate biological information. The later-derived allele universe, archive bridge and selectively observed outcomes remain unchanged.\n',
        '## Primary first-500 recovery\n',
        '|Outcome/direction|Main 226|Restricted 42|Restricted recovery / outcome total|Random expected|Paired difference (gene-resampled 95% range)|',
        '|---|---:|---:|---:|---:|---:|']
    for r in delta.itertuples():
        total=170 if r.outcome=='later_plp' else 279
        lines.append(f'|{r.outcome}, {r.direction}|{r.baseline_found}|{r.restricted_found}|{r.restricted_found}/{total} ({100*r.restricted_found/total:.1f}%)|{500*total/7699:.1f}|{r.difference_restricted_minus_baseline:+d} ({r.gene_bootstrap_95_low:.0f} to {r.gene_bootstrap_95_high:.0f})|')
    lines+=['\nBootstrap method: sample all 53 primary genes with replacement 5,000 times (seed 20261115); apply the same gene multiplicities to both fixed-score orderings, retaining all records in each sampled gene. Use the original label-blind tie key and count the first 500 expanded records. Intervals are percentiles of the restricted-minus-main count difference, conditional on these fixed fits. No model refitting occurs within the bootstrap; architecture/analysis selection and selective label resolution are not corrected. A range containing zero does not prove equivalence.\n',
        'The restriction retains **53/62 (85.5%)** of the main model’s first-500 P/LP count and **145/177 (81.9%)** of its B/LB count. Both remain substantially above random expectation (4.8-fold and 8.0-fold), but the B/LB decrement is clearly visible in this conditional paired comparison. Interpret as partial robustness with reduced performance, not complete insensitivity to removed information.\n',
        '## Secondary discrimination among the 449 later-resolved VUS\n',
        '|Model|TP/FN/FP/TN at 0.5|Sensitivity|Specificity|AUROC|AUPRC|',
        '|---|---|---:|---:|---:|---:|']
    for r in binary.itertuples():lines.append(f'|{r.model}|{r.tp}/{r.fn}/{r.fp}/{r.tn}|{100*r.sensitivity:.2f}%|{100*r.specificity:.2f}%|{r.auroc:.4f}|{r.auprc:.4f}|')
    lines+=['\nThese binary metrics use only observed P/LP and B/LB at the existing 0.5 threshold; unresolved or other/unavailable records supply no negatives. There is no threshold optimization for the restricted model.\n',
        '## Source artifacts\n',
        '`code/run_2020_restricted_input_sensitivity.py` writes the fixed feature audit/protocol and fits/evaluates one restricted model with `--fit`. `code/report_2020_restricted_input_sensitivity.py` builds this report and Figure S9 from aggregates. Sources are Tables S26–S29, `restricted_input_sensitivity_protocol_20261115.json`, and `restricted_input_sensitivity_manifest_20261115.json`. This sensitivity concerns the separate January 2020-label fit only; it does not replace the ordinary 226-input model or test model transport to a new clinical cohort.\n']
    (A/'RESTRICTED_INPUT_SENSITIVITY_20261115.md').write_text('\n'.join(lines))
    print('Restricted-input report and Figure S9 created; aggregate denominators verified.')

if __name__=='__main__':main()
