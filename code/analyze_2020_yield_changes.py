#!/usr/bin/env python3
"""Exploratory binomial yield-change analysis and denominator-explicit displays."""
from figure_style import save_publication_figure
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2] / "main_cardioqueue"
A = ROOT / "analysis"
F = ROOT / "figures"
LABELS = {"later_plp": "Later P/LP", "later_blb": "Later B/LB",
          "still_vus": "Still VUS", "other_or_unavailable": "Other / unavailable"}
COLORS = {"later_plp": "#176C91", "later_blb": "#24917C",
          "still_vus": "#D7AA48", "other_or_unavailable": "#AEB5BC"}


def save(fig, name):
    for ext in ("png", "pdf"):
        save_publication_figure(fig, F / f'{name}.{ext}', dpi=400, bbox_inches='tight', facecolor='white')
    plt.close(fig)


def changes(group):
    b = np.r_[0, group.budget.to_numpy()]
    cumulative = np.r_[0, group.found.to_numpy()]
    n = np.diff(b); y = np.diff(cumulative)
    cn = np.r_[0, np.cumsum(n)]; cy = np.r_[0, np.cumsum(y)]
    def ll(i, j):
        trials = cn[j]-cn[i]; successes = cy[j]-cy[i]
        if trials < 300:
            return -np.inf
        p = successes/trials
        return (successes*np.log(p) if successes else 0) + ((trials-successes)*np.log1p(-p) if trials>successes else 0)
    m = len(n)
    fits = [(ll(0,m), ())]
    fits.append(max((ll(0,j)+ll(j,m), (j,)) for j in range(1,m)))
    fits.append(max((ll(0,i)+ll(i,j)+ll(j,m), (i,j))
                    for i in range(1,m) for j in range(i+1,m)))
    candidates = []
    for nbreaks, (likelihood, cuts) in enumerate(fits):
        bic = -2*likelihood + (2*nbreaks+1)*np.log(cn[-1])
        candidates.append({"breaks": nbreaks, "log_likelihood": likelihood,
                           "bic": bic, "break_budgets": [int(b[j]) for j in cuts]})
    best = min(candidates, key=lambda row: row["bic"])
    edges = [0]+best["break_budgets"]+[int(b[-1])]
    segments = []
    for start, end in zip(edges[:-1], edges[1:]):
        found = int(cumulative[np.where(b==end)[0][0]]-cumulative[np.where(b==start)[0][0]])
        segments.append({"start": start+1, "end": end, "n": end-start,
                         "found": found, "yield_per_100": 100*found/(end-start)})
    return {"candidates": candidates, "selected": best, "segments": segments}, pd.DataFrame({
        "start": b[:-1]+1, "end": b[1:], "n": n, "found": y, "yield_per_100": 100*y/n})


def main():
    plt.rcParams.update({"font.size": 11, "axes.spines.top": False,
        "axes.spines.right": False, "pdf.fonttype": 42})
    d = pd.read_csv(A / "Table_2020_queue_composition_100step.tsv", sep="\t")
    main = d[d.method.eq("CardioQueue 226")]
    assert main.groupby(["direction", "budget"]).found.sum().eq(
        main.groupby(["direction", "budget"]).budget.first()).all()
    results = {}; bins = []; segments = []
    for target, direction in (("later_plp", "high"), ("later_blb", "low")):
        group = main[main.direction.eq(direction) & main.outcome.eq(target)].sort_values("budget")
        fit, block = changes(group)
        results[target] = fit
        block["target"] = target; bins.append(block)
        for seg in fit["segments"]:
            segments.append({"target": target, **seg})
    pd.concat(bins).to_csv(A / "Table_2020_target_yield_per_100.tsv", sep="\t", index=False)
    pd.DataFrame(segments).to_csv(A / "Table_2020_yield_change_segments.tsv", sep="\t", index=False)
    (A / "2020_yield_change_analysis.json").write_text(json.dumps({
        "status": "exploratory; conditional on fixed observed queue and model",
        "method": "Piecewise-constant binomial target yield, candidate boundaries every 100 records; 0, 1 or 2 changes; minimum 300 records per segment; BIC=-2 logL+(2m+1)log(7699), counting m locations and m+1 rates. No formal joinpoint permutation test, validated cutoff, or gene-cluster uncertainty interval.",
        "results": results}, indent=2)+"\n")

    budgets = [100,500,1000,2000,2500,5000,7699]
    report = ["# 2020→2026 queue outcomes and exploratory yield changes\n",
        "All records began as eligible aggregate VUS in January 2020. Outcome totals: **170 later P/LP, 279 later B/LB, 6,934 still VUS, 316 other/unavailable; N=7,699**. Counts describe observed 2026 snapshot classes, not adjudications caused by review.\n",
        "## Recommended endpoint structure\n",
        "Use later P/LP recovery from the high-score end and later B/LB recovery from the low-score end as the principal ranking outcomes. Do not call the complement ‘non-pathogenic’: it includes unresolved VUS and other/unavailable records. A binary ‘later P/LP versus no observed P/LP’ tabulation can be descriptive, but its complement is not a confirmed negative or evidence of benignity. Report four-category queue composition as a secondary explanation of what records selected for review contain.\n",
        "Each table below is a separate ordering of the same queue. **Recovery** uses the entire outcome category as denominator; **selected share** uses the row's budget. Do not add the two tables' prefixes to claim a single-budget result.\n"]
    for direction, name in (("high","High-score end"),("low","Low-score end")):
        report += [f"## {name}: recovery of each outcome\n",
                   "|Selected records|Queue examined / 7,699|P/LP found / 170|B/LB found / 279|Still VUS selected / 6,934|Other selected / 316|",
                   "|---:|---:|---:|---:|---:|---:|"]
        for budget in budgets:
            row = main[main.direction.eq(direction) & main.budget.eq(budget)].set_index("outcome")
            cells = [f"{int(row.loc[k,'found']):,}/{int(row.loc[k,'outcome_total']):,} ({row.loc[k,'recovery_pct']:.1f}%)" for k in LABELS]
            report.append(f"|{budget:,}|{100*budget/7699:.1f}%|"+"|".join(cells)+"|")
        report += [f"\n## {name}: composition of the selected records\n",
                   "Every outcome percentage below has the **selected records in that row** as its denominator. Counts sum to that budget; percentages sum to 100% apart from rounding.\n",
                   "|Selected records|Queue examined / 7,699|Later P/LP: n / selected (%)|Later B/LB: n / selected (%)|Still VUS: n / selected (%)|Other: n / selected (%)|",
                   "|---:|---:|---:|---:|---:|---:|"]
        for budget in budgets:
            row = main[main.direction.eq(direction) & main.budget.eq(budget)].set_index("outcome")
            cells = [f"{int(row.loc[k,'found']):,}/{budget:,} ({row.loc[k,'selected_pct']:.1f}%)" for k in LABELS]
            report.append(f"|{budget:,}|{100*budget/7699:.1f}%|"+"|".join(cells)+"|")
        report.append("")
    report += ["## Yield-change analysis\n",
        "A cumulative step curve has no smooth mathematical inflection. The previous shared knee was an approximate two-line bend imposed on cumulative recovery, with no model-selection test. It is superseded as the preferred analytical display by **target counts in each successive 100-record block** and a piecewise-constant binomial rate analysis. This avoids treating correlated cumulative counts as independent observations.\n",
        "Candidate changes were every 100 records, with at least 300 records in each segment. Models with zero, one, or two changes were compared by BIC, counting both rates and boundary locations. These are post hoc descriptive fits conditional on the selected model and observed queue. Independence across variants is an approximation; shared genes and ascertainment remain. There is no permutation test, breakpoint confidence interval, or clinical stopping criterion. An exhaustive full-queue search may select multiple rate changes, so the chosen cap of two is a deliberate simple description.\n",
        "|Target and direction|Selected changes after rank|Segment ranks|Observed target count / segment records|Targets per 100 records|",
        "|---|---:|---|---:|---:|"]
    for target, fit in results.items():
        cuts = ", ".join(f"{v:,}" for v in fit["selected"]["break_budgets"]) or "None"
        for seg in fit["segments"]:
            report.append(f"|{LABELS[target]}|{cuts}|{seg['start']:,}–{seg['end']:,}|{seg['found']}/{seg['n']:,}|{seg['yield_per_100']:.2f}|")
    report += ["\nThe rate changes describe declining or changing observed yield, not a point after which review should cease. A stopping decision requires an explicit missed-outcome tolerance, total capacity, and relative cost of reviewing unresolved records. No reviewed record's classification is determined by its model rank.\n",
        "Full aggregate composition for both models is `Table_2020_queue_composition_100step.tsv`; target block yields, chosen segments, and candidate BIC values are in adjacent TSV/JSON files. No row-level data are published by these scripts.\n"]
    (A / "2020_QUEUE_OUTCOMES_AND_YIELD_CHANGES.md").write_text("\n".join(report))

    fig, axes = plt.subplots(2,2,figsize=(14,10))
    for col,(direction,target,title) in enumerate((("high","later_plp","High-score end: later P/LP"),
                                                  ("low","later_blb","Low-score end: later B/LB"))):
        ax=axes[0,col]
        for model,color,style in (("CardioQueue 226","#176C91","-"),("No-AlphaGenome 210","#DD8629","--")):
            g=d[d.method.eq(model)&d.direction.eq(direction)&d.outcome.eq(target)].sort_values("budget")
            ax.step(np.r_[0,g.budget],np.r_[0,g.recovery_pct],where="post",color=color,ls=style,lw=2,label=model)
        ax.plot([0,7699],[0,100],ls=":",color="#7F8992",label="Random expectation")
        ax.set(ylabel=f"Recovered / all {(170 if target == 'later_plp' else 279)} later labels (%)", ylim=(0, 102), xlim=(0, 7699))
        ax.legend(fontsize=9,frameon=False,loc="lower right")
        ax=axes[1,col]
        block=pd.concat(bins); block=block[block.target.eq(target)]
        ax.bar(block.start,block.yield_per_100,width=block.n,align="edge",color=COLORS[target],alpha=.65)
        for seg in results[target]["segments"]:
            ax.hlines(seg["yield_per_100"],seg["start"],seg["end"],color="#202C36",lw=2)
        for cut in results[target]["selected"]["break_budgets"]:
            ax.axvline(cut,color="#202C36",ls="--",lw=1)
            ax.text(cut,ax.get_ylim()[1]*.95,f" {cut:,}",ha="left",va="top",fontsize=10)
        ax.set(ylabel="Target labels in each 100-record block",xlim=(0,7699))
    for ax in axes.flat:
        ax.set_xlabel("Ranked variant records examined (per direction)")
        ax.grid(axis="y",alpha=.18);ax.set_axisbelow(True)
    fig.tight_layout(rect=(0,.04,1,.95));save(fig,"Figure_review_2020_recovery_and_yield_changes")

    fig,axes=plt.subplots(1,2,figsize=(14,6),sharey=True)
    for ax,direction,title in zip(axes,("high","low"),("High-score prefixes","Low-score prefixes")):
        bottom=np.zeros(len(budgets))
        for outcome in LABELS:
            g=main[main.direction.eq(direction)&main.outcome.eq(outcome)].set_index("budget").loc[budgets]
            values=g.selected_pct.to_numpy()
            ax.bar(np.arange(len(budgets)),values,bottom=bottom,color=COLORS[outcome],label=LABELS[outcome],width=.75)
            for i,(value,count) in enumerate(zip(values,g.found)):
                if value>=7:
                    ax.text(i,bottom[i]+value/2,f"{int(count):,}\n{value:.1f}%",ha="center",va="center",fontsize=9,color="white" if outcome in ("later_plp","later_blb") else "#24313A")
            bottom+=values
        ax.set_xticks(range(len(budgets)),[f"{k:,}\n{100*k/7699:.1f}%" for k in budgets],fontsize=9)
        ax.set(xlabel=('Selected records (highest scores first)' if direction=='high' else 'Selected records (lowest scores first)')+'\nShare of full queue (%)', ylim=(0, 100))
    axes[0].set_ylabel("Composition / selected records (%)")
    handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,loc="lower center",ncol=4,frameon=False,bbox_to_anchor=(.5,.04))
    fig.tight_layout(rect=(0,.13,1,.93));save(fig,"Figure_review_2020_selected_outcome_composition")
    print(json.dumps({target:fit["selected"] for target,fit in results.items()},indent=2))


if __name__=="__main__":
    main()
