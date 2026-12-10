#!/usr/bin/env python3
"""Publication-style exploratory figures for random ordering and VUS windows."""
from figure_style import save_publication_figure

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
ANALYSIS = ROOT / "main_cardioqueue/analysis"
FIG = ROOT / "main_cardioqueue/figures"
COLOR226 = "#1D5E8A"
COLOR210 = "#D27B29"
GRAY = "#A7ABB2"


def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.labelcolor": "#27313B", "text.color": "#27313B",
        "pdf.fonttype": 42, "savefig.dpi": 250})


def save(fig, stem):
    FIG.mkdir(exist_ok=True)
    for ext in ("pdf", "png"):
        save_publication_figure(fig, FIG / f'{stem}.{ext}', bbox_inches='tight', facecolor='white')
    plt.close(fig)


def frozen_random():
    tab = pd.read_csv(ANALYSIS / "random_vus_queue_simulation.tsv", sep="\t")
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.6), layout="constrained")
    for ax, budget in zip(axes, (500, 5000)):
        data = tab[tab.rank_budget.eq(str(budget))].set_index("model")
        first = data.loc["CardioQueue 226"]
        second = data.loc["Matched no-AlphaGenome 210"]
        vals = [first.random_mean, first.observed_later_plp, second.observed_later_plp]
        ax.bar(range(3), vals, width=.62, color=[GRAY, COLOR226, COLOR210])
        ax.errorbar(0, first.random_mean,
            yerr=[[first.random_mean - first.random_95_low],
                  [first.random_95_high - first.random_mean]],
            fmt="none", color="#42474E", capsize=5, linewidth=1.5)
        for i, value in enumerate(vals):
            ax.text(i, value + max(vals) * .035, f"{value:.1f}" if i == 0 else f"{int(value)}",
                    ha="center", va="bottom", weight="bold", fontsize=10)
        ax.set_xticks(range(3), ["Random order\nmean (95% range)", "226 inputs", "210 inputs\n(no AlphaGenome)"])
        ax.set_ylim(0, max(vals) * 1.22)
        ax.set_ylabel("Later-observed P/LP labels found")
        ax.grid(axis="y", color="#E6E9ED", linewidth=.8)
        ax.set_axisbelow(True)
    save(fig, "Figure_exploratory_frozen_random_2024_2026")


def window_comparison():
    result = pd.read_csv(ANALYSIS / "earlier_window_exploratory_results.tsv", sep="\t")
    random = pd.read_csv(ANALYSIS / "earlier_window_random_simulation.tsv", sep="\t")
    windows = ("2020-2022", "2022-2024", "2024-2026", "2020-2026")
    names = ("2020→2022", "2022→2024", "2024→2026", "2020→2026")
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 5.8), sharey=True)
    fig.subplots_adjust(left=.09, right=.98, bottom=.26, top=.82, wspace=.08)
    for ax, budget in zip(axes, (500, 5000)):
        subset = result[result.rank_budget.eq(str(budget))]
        ref = random[random.rank_budget.eq(budget)]
        x = np.arange(len(windows))
        for i, window in enumerate(windows):
            grp = subset[subset.window.eq(window)].set_index("model")
            r = ref[ref.window.eq(window)].iloc[0]
            total = int(r.later_plp)
            mean = 100 * r.random_mean / total
            low = 100 * r.random_95_low / total
            high = 100 * r.random_95_high / total
            ax.errorbar(i, mean, yerr=[[mean-low], [high-mean]], fmt="s",
                        color="#777E86", markersize=5, capsize=4, zorder=2)
            recovery_226 = 100 * grp.loc["CardioQueue 226", "found"] / total
            recovery_210 = 100 * grp.loc["Matched no-AlphaGenome 210", "found"] / total
            for offset, model, color in ((-.14, "CardioQueue 226", COLOR226),
                                         (.14, "Matched no-AlphaGenome 210", COLOR210)):
                row = grp.loc[model]
                recovery = 100 * row.found / total
                ax.scatter(i + offset, recovery, color=color, s=70, zorder=3)
                vertical_offset = -16 if offset > 0 and abs(recovery_226 - recovery_210) < 3 else 8
                ax.annotate(f"{int(row.found)}/{total}", (i + offset, recovery),
                    xytext=(0, vertical_offset), textcoords="offset points",
                    ha="center", fontsize=8, color=color, weight="bold")
        ax.set_xlabel(f"Follow-up window; first {budget:,} records")
        ax.set_xticks(x, names)
        ax.set_xlim(-.45, 3.45)
        ax.set_ylim(0, 105)
        ax.grid(axis="y", color="#E6E9ED", linewidth=.8)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("Share of later-observed P/LP labels recovered (%)")
    handles = [plt.Line2D([0],[0],marker="s",linestyle="",color="#777E86",label="Random mean and 95% range"),
        plt.Line2D([0],[0],marker="o",linestyle="",color=COLOR226,label="226 inputs"),
        plt.Line2D([0],[0],marker="o",linestyle="",color=COLOR210,label="210 inputs (no AlphaGenome)")]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5, .105), ncol=3, frameon=False)
    save(fig, "Figure_exploratory_all_historical_windows")


if __name__ == "__main__":
    style()
    frozen_random()
    window_comparison()
