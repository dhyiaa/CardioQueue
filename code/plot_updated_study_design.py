#!/usr/bin/env python3
"""Study-flow display for the revised three-pathway review manuscript."""
from figure_style import save_publication_figure

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

FIG = Path(__file__).resolve().parents[1] / "figures"


def box(ax, x, y, w, h, title, detail, face):
    patch = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.015,rounding_size=0.02",
                           linewidth=1.1, edgecolor="#89929C", facecolor=face)
    ax.add_patch(patch)
    ax.text(x+.02, y+h-.035, title, ha="left", va="top", weight="bold", fontsize=9.5, color="#1E2B36")
    ax.text(x+.02, y+h-.105, detail, ha="left", va="top", fontsize=8.0, linespacing=1.2, color="#33414D")


def main():
    plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42})
    fig, ax = plt.subplots(figsize=(11.6, 6.9))
    ax.set(xlim=(-.015, 1.015), ylim=(0, 1))
    ax.axis("off")
    rows = [
        (.67, "A  Historical binary test and queue · exploratory", "January 2020 binary labels\nCardioQueue historical fit",
         "9,559 train · 1,688 validation", "7,699 VUS: complete review queue\n449 resolved: 170 P/LP · 279 B/LB\n6,934 still VUS · 316 other", "#F4EADC"),
        (.36, "B  Classified benchmark", "2026 research annotations\nCardioQueue benchmark fit",
         "35,796 train · 6,317 validation", "775 already classified alleles\n436 P/LP · 339 B/LB\nOutcome-informed configuration choice", "#E8F1F7"),
        (.05, "C  Supporting historical display · frozen", "January 2024 binary labels\nCardioQueue historical fit",
         "23,851 train · 4,210 validation", "25,481 baseline VUS → July 2026\n146 P/LP · 309 B/LB · 24,879 VUS\n147 other/unavailable", "#EDF0F2"),
    ]
    for y, title, inputs, fit, eval_text, face in rows:
        ax.text(.01, y+.235, title[0], ha="left", va="bottom", fontsize=10.5, weight="bold", color="#27313B")
        box(ax, .01, y, .28, .22, "Input and timing", inputs, face)
        box(ax, .36, y, .24, .22, "Separate fitted model", fit, face)
        box(ax, .67, y, .32, .22, "Evaluation", eval_text, face)
        for x1, x2 in ((.30, .35), (.61, .66)):
            ax.annotate("", xy=(x2, y+.10), xytext=(x1, y+.10),
                        arrowprops={"arrowstyle": "->", "lw": 1.6, "color": "#65717D"})
    for ext in ("png", "pdf"):
        save_publication_figure(fig, FIG / f'Figure_1_updated_study_design.{ext}', bbox_inches='tight', facecolor='white', dpi=400)
    plt.close(fig)


if __name__ == "__main__":
    main()
