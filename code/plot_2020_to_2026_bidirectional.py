#!/usr/bin/env python3
"""Plot 2020-to-2026 P/LP, B/LB, and still-VUS queue patterns."""
from figure_style import save_publication_figure

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
TAB = ROOT / "main_cardioqueue/analysis/Table_exploratory_2020_2026_bidirectional_queue.tsv"
FIG = ROOT / "main_cardioqueue/figures"
BLUE = "#1D5E8A"
ORANGE = "#D27B29"
GRAY = "#7C828B"
MODELS = (("CardioQueue 226", BLUE, "226 inputs"),
          ("Matched no-AlphaGenome 210", ORANGE, "210 inputs (no AlphaGenome)"))


def save(fig, stem):
    FIG.mkdir(exist_ok=True)
    for ext in ("pdf", "png"):
        save_publication_figure(fig, FIG / f'{stem}.{ext}', bbox_inches='tight', facecolor='white', dpi=250)
    plt.close(fig)


def setup():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
        "axes.spines.top": False, "axes.spines.right": False,
        "pdf.fonttype": 42, "axes.labelcolor": "#27313B", "text.color": "#27313B"})


def recovery(frame):
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 5.8), sharey=True)
    fig.subplots_adjust(left=.08, right=.98, bottom=.33, top=.82, wspace=.10)
    for ax, category, direction, total, title in (
        (axes[0], "later_plp", "high_score", 170, "Later P/LP · high-score end"),
        (axes[1], "later_blb", "low_score", 279, "Later B/LB · low-score end")):
        reference = frame[(frame.model.eq("CardioQueue 226")) &
            (frame.direction.eq(direction)) & (frame.outcome.eq(category))].sort_values("rank_budget")
        x = 100 * reference.queue_fraction.to_numpy()
        ax.fill_between(x, 100*reference.random_95_low.to_numpy()/total,
                        100*reference.random_95_high.to_numpy()/total,
                        color="#DDE1E5", label="Random-order 95% range")
        ax.plot(x, x, "--", color=GRAY, linewidth=1.6, label="Random-order expectation")
        for model, color, label in MODELS:
            subset = frame[(frame.model.eq(model)) & (frame.direction.eq(direction)) &
                (frame.outcome.eq(category))].sort_values("rank_budget")
            ax.plot(100*subset.queue_fraction, 100*subset.share_of_outcome, "o-",
                    color=color, linewidth=2.2, markersize=6, label=label)
        ax.set_xlabel("Share of 7,699-record queue examined (%)")
        ax.set_xlim(0, 68)
        ax.set_ylim(0, 105)
        ax.grid(axis="y", color="#E6E9ED", linewidth=.8)
        ax.set_axisbelow(True)
        ax.set_xticks([0, 6.5, 13, 32.5, 65], ["0", "6.5\n(500)", "13\n(1,000)", "32.5\n(2,500)", "65\n(5,000)"])
    axes[0].set_ylabel("Share of later-observed outcome recovered (%)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(.5, .13), ncol=4,
               frameon=False, fontsize=8.5)
    save(fig, "Figure_exploratory_2020_2026_plp_blb_recovery")


def still_vus(frame):
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 5.8), sharey=True)
    fig.subplots_adjust(left=.08, right=.98, bottom=.33, top=.82, wspace=.10)
    for ax, direction, title in ((axes[0], "high_score", "High-score end"),
                                 (axes[1], "low_score", "Low-score end")):
        reference = frame[(frame.model.eq("CardioQueue 226")) &
            (frame.direction.eq(direction)) & (frame.outcome.eq("still_vus"))].sort_values("rank_budget")
        x = 100*reference.queue_fraction.to_numpy()
        budgets = reference.rank_budget.to_numpy()
        ax.fill_between(x, 100*reference.random_95_low.to_numpy()/budgets,
                        100*reference.random_95_high.to_numpy()/budgets,
                        color="#DDE1E5", label="Random-order 95% range")
        ax.axhline(100*6934/7699, linestyle="--", color=GRAY, linewidth=1.6,
                   label="Queue-wide still-VUS share (90.1%)")
        for model, color, label in MODELS:
            subset = frame[(frame.model.eq(model)) & (frame.direction.eq(direction)) &
                (frame.outcome.eq("still_vus"))].sort_values("rank_budget")
            ax.plot(100*subset.queue_fraction, 100*subset.share_of_selected, "o-",
                    color=color, linewidth=2.2, markersize=6, label=label)
        ax.set_xlabel("Share of 7,699-record queue examined (%)")
        ax.set_xlim(0, 68)
        ax.set_ylim(35, 101)
        ax.grid(axis="y", color="#E6E9ED", linewidth=.8)
        ax.set_axisbelow(True)
        ax.set_xticks([0, 6.5, 13, 32.5, 65], ["0", "6.5\n(500)", "13\n(1,000)", "32.5\n(2,500)", "65\n(5,000)"])
    axes[0].set_ylabel("Selected records still VUS in 2026 (%)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(.5, .13), ncol=4,
               frameon=False, fontsize=8.5)
    save(fig, "Figure_exploratory_2020_2026_still_vus_composition")


if __name__ == "__main__":
    setup()
    data = pd.read_csv(TAB, sep="\t")
    recovery(data)
    still_vus(data)
