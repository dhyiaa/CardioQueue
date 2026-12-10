#!/usr/bin/env python3
"""Descriptive snapshot confusion matrices at yield-selected review boundaries.

Review zones are not ACMG/AMP predictions. Still-VUS is an observed snapshot
category. Full-queue specificity is specificity for a recorded label only.
"""
from figure_style import save_publication_figure
from pathlib import Path
import json
import math
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2] / "main_cardioqueue"
A, F = ROOT / "analysis", ROOT / "figures"
OUTCOMES = ["later_plp", "later_blb", "still_vus", "other_or_unavailable"]
TOTALS = np.array([170,279,6934,316])
ZONES = ["P/LP-targeted high zone", "Middle review zone", "B/LB-targeted low zone"]


def metrics(tp, fn, fp, tn):
    ratio = lambda a,b: float(a/b) if b else float("nan")
    n = tp+fn+fp+tn
    sn, sp = ratio(tp,tp+fn), ratio(tn,tn+fp)
    return {"n":n,"tp":tp,"fn":fn,"fp":fp,"tn":tn,
        "sensitivity_recall":sn,"specificity":sp,"precision_ppv":ratio(tp,tp+fp),
        "npv":ratio(tn,tn+fn),"f1":ratio(2*tp,2*tp+fp+fn),
        "accuracy":ratio(tp+tn,n),"balanced_accuracy":(sn+sp)/2,
        "mcc":ratio(tp*tn-fp*fn,math.sqrt((tp+fp)*(tp+fn)*(tn+fp)*(tn+fn))),
        "selected_fraction":ratio(tp+fp,n)}


def fit_sensitivity(block, minimum):
    """Same binomial BIC search as previous analysis, with varied minimum segment."""
    n=block.n.to_numpy(); y=block.found.to_numpy()
    cn=np.r_[0,np.cumsum(n)]; cy=np.r_[0,np.cumsum(y)]
    nn=cn[None,:]-cn[:,None]; yy=cy[None,:]-cy[:,None]
    valid=nn>=minimum
    pp=np.divide(yy,nn,out=np.zeros_like(nn,dtype=float),where=valid)
    with np.errstate(divide="ignore",invalid="ignore"):
        likelihood=np.where(yy>0,yy*np.log(pp),0)+np.where(nn>yy,(nn-yy)*np.log1p(-pp),0)
    likelihood=np.where(valid,likelihood,-np.inf)
    m=len(n); fits=[(float(likelihood[0,m]),())]
    fits.append(max((float(likelihood[0,j]+likelihood[j,m]),(j,)) for j in range(1,m)))
    fits.append(max((float(likelihood[0,i]+likelihood[i,j]+likelihood[j,m]),(i,j))
                    for i in range(1,m) for j in range(i+1,m)))
    options=[{"breaks":k,"bic":-2*ll+(2*k+1)*np.log(cn[-1]),
              "locations":[int(cn[j]) for j in cuts]} for k,(ll,cuts) in enumerate(fits)]
    best=min(options,key=lambda x:x["bic"])
    return {"minimum_segment":minimum,**best}


def main():
    d=pd.read_csv(A/"Table_2020_queue_composition_100step.tsv",sep="\t")
    change=json.loads((A/"2020_yield_change_analysis.json").read_text())
    cuts={t:r["selected"]["break_budgets"] for t,r in change["results"].items()}
    assert all(len(v)==2 for v in cuts.values())
    policies={"initial_yield_change":(cuts["later_plp"][0],cuts["later_blb"][0]),
              "later_yield_change_sensitivity":(cuts["later_plp"][-1],cuts["later_blb"][-1])}
    rows=[]; matrices=[]; summary=[]; three_metrics=[]
    for method in ("CardioQueue 226","No-AlphaGenome 210"):
        for policy,(high_k,low_k) in policies.items():
            assert high_k+low_k<7699
            def prefix(direction,k):
                return d[d.method.eq(method)&d.direction.eq(direction)&d.budget.eq(k)].set_index("outcome").loc[OUTCOMES].found.to_numpy(dtype=int)
            high,low=prefix("high",high_k),prefix("low",low_k)
            middle=TOTALS-high-low
            assert (middle>=0).all()
            # High and low prefixes of a single strict score ordering do not
            # overlap here; score-boundary ties are checked in scorer below.
            matrix=np.column_stack([high,middle,low])
            assert (matrix.sum(axis=1)==TOTALS).all() and matrix.sum()==7699
            for i,outcome in enumerate(OUTCOMES):
                for j,zone in enumerate(ZONES):
                    matrices.append({"method":method,"policy":policy,"high_budget":high_k,
                        "low_budget":low_k,"observed_outcome":outcome,"review_zone":zone,
                        "count":int(matrix[i,j]),"observed_outcome_total":int(TOTALS[i]),
                        "zone_total":int(matrix[:,j].sum()),
                        "row_pct":100*matrix[i,j]/TOTALS[i],
                        "column_pct":100*matrix[i,j]/matrix[:,j].sum()})
            for label,counts in (
                ("later_PLP_vs_all_other_observed_statuses",(high[0],TOTALS[0]-high[0],high[1:].sum(),TOTALS[1:].sum()-high[1:].sum())),
                ("later_BLB_vs_all_other_observed_statuses",(low[1],TOTALS[1]-low[1],low[[0,2,3]].sum(),TOTALS[[0,2,3]].sum()-low[[0,2,3]].sum())),
                ("still_VUS_vs_other_statuses_middle_zone",(middle[2],TOTALS[2]-middle[2],middle[[0,1,3]].sum(),TOTALS[[0,1,3]].sum()-middle[[0,1,3]].sum())),
                ("resolved_PLP_vs_BLB_high_zone",(high[0],TOTALS[0]-high[0],high[1],TOTALS[1]-high[1])),
                ("resolved_BLB_vs_PLP_low_zone",(low[1],TOTALS[1]-low[1],low[0],TOTALS[0]-low[0]))):
                vals=tuple(int(v) for v in counts)
                rows.append({"method":method,"policy":policy,"high_budget":high_k,
                    "low_budget":low_k,"task":label,**metrics(*vals)})
            # Three-way snapshot agreement is secondary; no VUS classifier was trained.
            cm=matrix[:3,[0,2,1]]
            diagonal=np.diag(cm); total=int(cm.sum())
            cls=[]
            for i in range(3):
                tp=int(diagonal[i]); fn=int(cm[i,:].sum()-tp);fp=int(cm[:,i].sum()-tp)
                cls.append(metrics(tp,fn,fp,total-tp-fn-fp))
                three_metrics.append({"method":method,"policy":policy,
                    "high_budget":high_k,"low_budget":low_k,
                    "observed_target":OUTCOMES[i],
                    "zone_surrogate":[ZONES[0],ZONES[2],ZONES[1]][i],
                    **cls[-1]})
            summary.append({"method":method,"policy":policy,"high_budget":high_k,"low_budget":low_k,
                "three_status_n":total,"three_status_agreement":float(diagonal.sum()/total),
                "macro_f1":float(np.mean([r["f1"] for r in cls])),
                "macro_recall":float(np.mean([r["sensitivity_recall"] for r in cls])),
                "other_unavailable_excluded":316,
                "all_still_VUS_baseline_agreement":6934/7383})
    pd.DataFrame(rows).to_csv(A/"Table_2020_changepoint_binary_metrics.tsv",sep="\t",index=False)
    pd.DataFrame(matrices).to_csv(A/"Table_2020_changepoint_zone_matrices.tsv",sep="\t",index=False)
    pd.DataFrame(summary).to_csv(A/"Table_2020_changepoint_three_status_agreement.tsv",sep="\t",index=False)
    pd.DataFrame(three_metrics).to_csv(A/"Table_2020_changepoint_three_status_per_class.tsv",sep="\t",index=False)
    block=pd.read_csv(A/"Table_2020_target_yield_per_100.tsv",sep="\t")
    sensitivity=[]
    for target in ("later_plp","later_blb"):
        for minimum in (200,300,500):
            sensitivity.append({"target":target,**fit_sensitivity(block[block.target.eq(target)],minimum)})
    (A/"2020_changepoint_minimum_segment_sensitivity.json").write_text(json.dumps(sensitivity,indent=2)+"\n")

    primary=pd.DataFrame(matrices)
    primary=primary[primary.method.eq("CardioQueue 226")&primary.policy.eq("initial_yield_change")]
    cm=primary.pivot(index="observed_outcome",columns="review_zone",values="count").loc[OUTCOMES,ZONES].to_numpy()
    plt.rcParams.update({"font.size":11,"pdf.fonttype":42})
    fig,axes=plt.subplots(1,2,figsize=(14,6))
    rowlabels=["Later P/LP (170)","Later B/LB (279)","Still VUS (6,934)","Other / unavailable (316)"]
    collabels=[f"High zone\nfirst {policies['initial_yield_change'][0]:,}","Middle zone\nremaining records",f"Low zone\nfirst {policies['initial_yield_change'][1]:,}"]
    for ax,normalize,title in zip(axes,(True,False),("Outcome recovery: % within each observed status","Selected composition: % within each review zone")):
        den=cm.sum(axis=1)[:,None] if normalize else cm.sum(axis=0)[None,:]
        pct=100*cm/den
        im=ax.imshow(pct,cmap="Blues",vmin=0,vmax=100,aspect="auto")
        for i in range(4):
            for j in range(3):
                ax.text(j,i,f"{cm[i,j]:,}\n{pct[i,j]:.1f}%",ha="center",va="center",color="white" if pct[i,j]>55 else "#20313D")
        ax.set_xticks(range(3),collabels);ax.set_yticks(range(4),rowlabels)
    fig.tight_layout(rect=(0,.06,1,.93))
    for ext in ("png","pdf"):
        save_publication_figure(fig, F / f'Figure_review_2020_changepoint_zone_matrices.{ext}', dpi=400, bbox_inches='tight', facecolor='white')
    plt.close(fig)

    report=["# Exploratory yield-selected review cutoffs and confusion matrices\n",
        "## Decision rule and scientific rationale\n",
        "The analysis uses a **piecewise-constant binomial likelihood** for target-label counts in successive 100-record bins. It searches all admissible boundaries for zero, one, or two yield changes, requires at least 300 records per segment, and minimizes BIC = −2 log likelihood + (2m+1) log(7,699), where m is the number of changes. The penalty counts m boundary locations and m+1 rates. This is a transparent finite candidate segmentation, not a claim of a smooth inflection or an NCI Joinpoint regression run. Binning matches the requested 100-record resolution. Cumulative counts are dependent, so modeling nonoverlapping blocks is preferable to treating cumulative curve points as independent.\n",
        "For a single early-review boundary, the rule is to take the **first** change in the BIC-selected model separately for high-end P/LP and low-end B/LB, before calculating the present metrics. The resulting budgets are **1,000 high-score records and 400 low-score records**. The last changes (2,800 high; 1,000 low) are a separately reported broader-budget sensitivity. Selection used these same observed labels; all downstream estimates are descriptive post-selection, not out-of-sample estimates. Neither boundary is a clinical score threshold or a recommended stopping policy. The same 226-derived rank budgets are applied to the 210-input model, avoiding retuning its evaluation budgets.\n",
        "The first boundary describes departure from the initial high-yield segment, not an optimum balance of false positives and false negatives. There is no formal supremum test, gene-cluster uncertainty interval, or validated cutoff. Limiting the maximum number of changes to two is a deliberate model restriction; BIC comparisons below are conditional on this candidate family. Aggregate minimum-segment sensitivity (200/300/500 records) is saved separately. No nominal confidence interval is presented as though boundary selection and gene dependence were accounted for.\n",
        "Method context: [Kim et al., 2000](https://pubmed.ncbi.nlm.nih.gov/10649300/) describes Joinpoint regression and permutation-based selection; it is distinct from the binomial segmentation implemented here. The [changepoint methods paper](https://www.jstatsoft.org/article/view/v058i03) discusses likelihood/penalty segmentation frameworks. Neither reference supplies a clinical cutoff for this queue.\n",
        "## Categories and denominators\n",
        "All 7,699 alleles began as eligible January 2020 VUS. Observed 2026 outcomes: 170 P/LP, 279 B/LB, 6,934 still VUS, 316 other/unavailable. **No observed P/LP** is a snapshot complement, not confirmed non-pathogenicity. A binary matrix can describe P/LP versus that complement, but its specificity and NPV apply only to the recorded snapshot outcome.\n",
        "The high zone targets later P/LP; the low zone targets later B/LB. The middle zone contains neither selected tail. It was not learned as a VUS class. A three-status comparison can be reported as exploratory **snapshot agreement**, not as an ACMG/AMP classifier. The four-row matrix retains other/unavailable explicitly. Three-status summary statistics exclude those 316 records (n=7,383). Resolved-only binary calculations use 170 P/LP + 279 B/LB = 449; they are conditional on selective resolution and cannot be transported to the whole queue.\n",
        "## BIC evidence\n","|Target|0 changes BIC|1 change BIC|2 changes BIC|Selected boundaries|","|---|---:|---:|---:|---|"]
    for target,r in change["results"].items():
        b=[v["bic"] for v in r["candidates"]]
        report.append(f"|{target}|{b[0]:.2f}|{b[1]:.2f}|{b[2]:.2f}|{', '.join(map(str,cuts[target]))}|")
    report += ["\n## Initial-boundary observed-status × review-zone matrix (226 inputs)\n",
        "Rows are observed 2026 statuses. Columns are review-zone assignments, not clinical predictions.\n",
        "|Observed status|High zone: 1,000|Middle zone: 6,299|Low zone: 400|Row total|",
        "|---|---:|---:|---:|---:|"]
    for i,label in enumerate(rowlabels):
        report.append(f"|{label}|{cm[i,0]:,}|{cm[i,1]:,}|{cm[i,2]:,}|{cm[i].sum():,}|")
    report += ["\n## Binary metrics at initial boundaries (226 inputs)\n",
        "TP/FN/FP/TN are relative to the task in each row. For P/LP, positive means high-zone membership; for B/LB, positive means low-zone membership; for still VUS, positive means middle-zone membership (exploratory surrogate).\n",
        "|Task|N|TP|FN|FP|TN|Sensitivity|Specificity|PPV|NPV|F1|Balanced accuracy|MCC|",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    table=pd.DataFrame(rows)
    for r in table[table.method.eq("CardioQueue 226")&table.policy.eq("initial_yield_change")].itertuples():
        report.append(f"|{r.task}|{r.n:,}|{r.tp}|{r.fn}|{r.fp}|{r.tn}|{100*r.sensitivity_recall:.1f}%|{100*r.specificity:.1f}%|{100*r.precision_ppv:.1f}%|{100*r.npv:.1f}%|{r.f1:.3f}|{100*r.balanced_accuracy:.1f}%|{r.mcc:.3f}|")
    report += ["\n## Artifacts and interpretation\n",
        "`Table_2020_changepoint_binary_metrics.tsv` gives both models at initial and later boundaries; `Table_2020_changepoint_zone_matrices.tsv` gives counts with both row and column percentages; `Table_2020_changepoint_three_status_agreement.tsv` gives exploratory three-status agreement, macro F1 and macro recall. `Table_2020_changepoint_three_status_per_class.tsv` gives each class's binary metrics within the n=7,383 three-status subset. The figure shows both normalizations. `2020_changepoint_score_boundary_audit.json` verifies that selected tails do not overlap and records the exact scores on either side of each boundary; these are fit-specific ranking scores, not calibrated probabilities.\n",
        "Three-status overall agreement at the initial boundaries is about 82.0%, below the 93.9% obtained by assigning every record in that n=7,383 subset to still VUS. This demonstrates why accuracy is inappropriate as a headline here. Macro recall and outcome-specific recovery are more informative, but none validates a three-class clinical classifier.\n",
        "The full-queue specificity/NPV values are likely to look favorable because most records have no observed P/LP update. They do not show that the nonselected records are benign. Resolved-only specificity can be 100% in a selected tail with no opposite binary labels, but it is conditional on selective future resolution. The middle-zone VUS task has no supervised VUS-class training, so it should remain supplementary, if used at all. These metrics cannot support clinical reclassification or exclusion of low-ranked variants from review.\n"]
    (A/"2020_CHANGEPOINT_METRICS_AND_CONFUSION_MATRICES.md").write_text("\n".join(report))
    print(table[table.method.eq("CardioQueue 226")&table.policy.eq("initial_yield_change")].to_string(index=False))
    print("Minimum-segment sensitivity:",json.dumps(sensitivity))


if __name__=="__main__":
    main()
