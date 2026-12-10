"""Supplementary threshold exploration; invoked with fixed-model local scores.

Only aggregate thresholds and metrics leave the local scoring procedure.
"""
from figure_style import save_publication_figure
from pathlib import Path
import json
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score
from sklearn.model_selection import StratifiedGroupKFold

ROOT=Path(__file__).resolve().parents[1]
A,T,F=ROOT/'analysis',ROOT/'tables',ROOT/'figures'


def evaluate(y, pred):
    tp=int(np.sum((y==1)&pred));fn=int(np.sum((y==1)&~pred))
    fp=int(np.sum((y==0)&pred));tn=int(np.sum((y==0)&~pred))
    div=lambda a,b:a/b if b else np.nan
    sn,sp=div(tp,tp+fn),div(tn,tn+fp)
    return dict(n=len(y),tp=tp,fn=fn,fp=fp,tn=tn,sensitivity=sn,specificity=sp,
        precision_ppv=div(tp,tp+fp),npv=div(tn,tn+fn),accuracy=div(tp+tn,len(y)),
        balanced_accuracy=(sn+sp)/2,youden_j=sn+sp-1,
        f1=div(2*tp,2*tp+fp+fn),
        mcc=div(tp*tn-fp*fn,np.sqrt(float((tp+fp)*(tp+fn)*(tn+fp)*(tn+fn)))))


def sweep(y,p):
    scores=np.unique(p)
    cuts=np.unique(np.r_[0.,.5,1.,(scores[:-1]+scores[1:])/2])
    rows=[]
    for cutoff in cuts:
        pred=p>=cutoff
        low=float(np.max(p[~pred])) if (~pred).any() else np.nan
        high=float(np.min(p[pred])) if pred.any() else np.nan
        rows.append(dict(threshold=float(cutoff),equivalent_interval_lower_exclusive=low,
                         equivalent_interval_upper_inclusive=high,**evaluate(y,pred)))
    return pd.DataFrame(rows)


def choose(table,metric):
    maximum=table[metric].max()
    tied=table[np.isclose(table[metric],maximum,rtol=0,atol=1e-12)].copy()
    tied['distance_from_05']=abs(tied.threshold-.5)
    return tied.sort_values(['distance_from_05','threshold']).iloc[0].drop('distance_from_05').to_dict()


def run(inputs):
    summaries=[];curves=[];folds=[];cv=[]
    splitter=StratifiedGroupKFold(n_splits=5,shuffle=True,random_state=20261114)
    splits=None;old_groups=None;old_y=None
    for method,y,p,genes in inputs:
        y=np.asarray(y,dtype=int);p=np.asarray(p);genes=np.asarray(genes).astype(str)
        assert len(y)==449 and int(y.sum())==170
        if splits is None:
            splits=list(splitter.split(p,y,genes));old_groups=genes;old_y=y
        else:
            assert np.array_equal(genes,old_groups) and np.array_equal(y,old_y)
        table=sweep(y,p);table.insert(0,'method',method);curves.append(table)
        auc=roc_auc_score(y,p);ap=average_precision_score(y,p)
        default=table[np.isclose(table.threshold,.5,rtol=0,atol=0)].iloc[0].to_dict()
        default.pop('method')
        summaries.append(dict(method=method,criterion='Existing threshold 0.5',auroc=auc,auprc=ap,**default))
        for metric,label in [('balanced_accuracy','Maximum balanced accuracy / Youden J'),
                             ('f1','Maximum F1'),('accuracy','Maximum accuracy')]:
            best=choose(table.drop(columns='method'),metric)
            summaries.append(dict(method=method,criterion=label,auroc=auc,auprc=ap,**best))
        predictions=np.zeros(len(y),dtype=bool)
        for fold,(train,test) in enumerate(splits,1):
            assert not set(genes[train]) & set(genes[test])
            assert len(np.unique(y[train]))==len(np.unique(y[test]))==2
            best=choose(sweep(y[train],p[train]),'balanced_accuracy')
            predictions[test]=p[test]>=best['threshold']
            folds.append(dict(method=method,fold=fold,train_n=len(train),test_n=len(test),
                train_genes=len(set(genes[train])),test_genes=len(set(genes[test])),
                selected_threshold=best['threshold'],**evaluate(y[test],predictions[test])))
        cv.append(dict(method=method,criterion='Five-fold gene-disjoint cutoff selection',
                       auroc=auc,auprc=ap,**evaluate(y,predictions)))
    summary=pd.DataFrame(summaries);curve=pd.concat(curves,ignore_index=True)
    summary.to_csv(T/'Table_S22_resolved_threshold_operating_points.tsv',sep='\t',index=False)
    curve.to_csv(T/'Table_S23_resolved_threshold_sweep.tsv',sep='\t',index=False)
    pd.DataFrame(folds).to_csv(T/'Table_S24_resolved_threshold_selection_folds.tsv',sep='\t',index=False)
    pd.DataFrame(cv).to_csv(T/'Table_S25_resolved_threshold_crossfit.tsv',sep='\t',index=False)
    (A/'resolved_threshold_optimization_manifest.json').write_text(json.dumps({
        'primary_criterion':'Maximum balanced accuracy, equivalent to maximum Youden J (sensitivity+specificity-1)',
        'secondary_criteria':['Maximum F1','Maximum accuracy'],
        'search':'All distinct prediction partitions using midpoints of consecutive distinct scores, plus 0, 0.5 and 1; positive if score >= threshold',
        'ties':'Among equal maximum objective values, choose threshold closest to 0.5, then smaller threshold. Equivalent threshold interval is (largest negative-side score, smallest positive-side score].',
        'crossfit':'StratifiedGroupKFold, 5 folds, primary_gene groups, shuffle=True, seed=20261114; tune balanced accuracy in four folds, assess binary assignments in held-out fold; identical folds for both fixed models',
        'n':449,'plp':170,'blb':279,'gene_count':len(set(old_groups)),
        'limits':'Apparent optimization uses these same outcomes; gene-disjoint crossfit addresses cutoff tuning only, not prior model/configuration selection, training/evidence overlap, selective resolution or post-2020 annotations. No clinical probability or independent validation.',
        'auroc_note':'AUROC and AUPRC use fixed continuous scores and do not change with the threshold. Crossfit estimates binary assignments only.'},indent=2)+'\n')
    plot(curve,summary)
    write_note(summary,pd.DataFrame(cv),pd.DataFrame(folds))
    print(summary[['method','criterion','threshold','sensitivity','specificity','balanced_accuracy']].to_string(index=False))
    print(pd.DataFrame(cv)[['method','sensitivity','specificity','balanced_accuracy']].to_string(index=False))


def plot(curve,summary):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size':11,'pdf.fonttype':42})
    fig,axes=plt.subplots(2,2,figsize=(13,9))
    for col,method in enumerate(summary.method.unique()):
        c=curve[curve.method.eq(method)]
        best=summary[summary.method.eq(method)&summary.criterion.str.startswith('Maximum balanced')].iloc[0]
        for metric,color,label in [('sensitivity','#176C91','Sensitivity'),('specificity','#27947D','Specificity'),('balanced_accuracy','#8652A0','Balanced accuracy')]:
            axes[0,col].step(c.threshold,100*c[metric],where='post',color=color,lw=1.7,label=label)
        axes[0,col].axvline(.5,color='gray',ls=':',label='Existing 0.5')
        axes[0,col].axvline(best.threshold,color='black',ls='--',label=f'BA optimum {best.threshold:.4f}')
        axes[0, col].set(xlabel='Research score threshold', ylabel='Performance (%)', ylim=(0, 102), xlim=(0, 1))
        axes[0,col].legend(fontsize=8,loc='lower left',frameon=False)
        # Show the ROC tradeoff and the two operating points.
        axes[1,col].plot(1-c.specificity,c.sensitivity,color='#176C91',lw=2)
        axes[1,col].plot([0,1],[0,1],color='gray',ls=':')
        for criterion,color,label in [('Existing threshold 0.5','#D78426','0.5'),('Maximum balanced accuracy / Youden J','#8652A0','BA optimum')]:
            r=summary[summary.method.eq(method)&summary.criterion.eq(criterion)].iloc[0]
            axes[1,col].scatter(1-r.specificity,r.sensitivity,s=45,color=color,label=f'{label}: Sn {100*r.sensitivity:.1f}%, Sp {100*r.specificity:.1f}%')
        axes[1,col].set(xlabel='False-positive fraction (1 − specificity)',ylabel='Sensitivity',xlim=(-.01,1.01),ylim=(-.01,1.01))
        axes[1,col].legend(fontsize=9,loc='lower right',frameon=False)
    for ax in axes.flat:ax.grid(alpha=.2)
    fig.tight_layout(rect=(0,.04,1,.95))
    for ext in ('png','pdf'):save_publication_figure(fig, F / f'Figure_S8_resolved_threshold_optimization.{ext}', dpi=400, bbox_inches='tight', facecolor='white')
    plt.close(fig)


def write_note(summary,cv,folds):
    lines=['# Supplementary resolved-VUS cutoff optimization\n',
        'Population: 449 baseline 2020 VUS with later observed binary resolution (170 P/LP, 279 B/LB). Still-VUS and other/unavailable records are excluded. The 226/210 historical fits are fixed; predictors postdate baseline.\n',
        'The primary objective is balanced accuracy, equivalent to Youden J. This weights sensitivity and specificity equally; it does not prescribe clinical false-negative/false-positive costs. Secondary F1 and accuracy optima are reported to show objective dependence. Search enumerates every possible score partition, with midpoint thresholds plus 0/0.5/1. Ties choose the value nearest 0.5 then the smaller value. Thresholds are data-specific; equivalent intervals are saved.\n',
        '|Model|Criterion|Cutoff|TP/FN/FP/TN|Sensitivity|Specificity|PPV|NPV|Accuracy|Balanced accuracy|F1|',
        '|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|']
    for r in summary.itertuples():
        lines.append(f'|{r.method}|{r.criterion}|{r.threshold:.8f}|{r.tp}/{r.fn}/{r.fp}/{r.tn}|{100*r.sensitivity:.2f}%|{100*r.specificity:.2f}%|{100*r.precision_ppv:.2f}%|{100*r.npv:.2f}%|{100*r.accuracy:.2f}%|{100*r.balanced_accuracy:.2f}%|{r.f1:.3f}|')
    lines+=['\n## Cutoff-selection crossfit\n','Five gene-disjoint folds tune balanced accuracy on four folds and evaluate the remaining fold. The same gene grouping and folds are used for both fixed models. This tests threshold selection only; it cannot undo outcome-informed model choice or annotation timing. It is not a new external validation.\n','|Model|TP/FN/FP/TN|Sensitivity|Specificity|PPV|NPV|Accuracy|Balanced accuracy|','|---|---|---:|---:|---:|---:|---:|---:|']
    for r in cv.itertuples():lines.append(f'|{r.method}|{r.tp}/{r.fn}/{r.fp}/{r.tn}|{100*r.sensitivity:.2f}%|{100*r.specificity:.2f}%|{100*r.precision_ppv:.2f}%|{100*r.npv:.2f}%|{100*r.accuracy:.2f}%|{100*r.balanced_accuracy:.2f}%|')
    lines+=['\nAUROC/AUPRC are unchanged because the continuous scores are unchanged. Keep the existing 0.5 main-text result; the tuned values are exploratory supporting evidence. Full sweep, apparent operating points, fold choices, and crossfit aggregates are Tables S22–S25. No row-level scores or allele identifiers are written.\n']
    (A/'RESOLVED_VUS_THRESHOLD_OPTIMIZATION.md').write_text('\n'.join(lines))
