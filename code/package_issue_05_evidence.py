"""Package Issue 5 aggregate outputs as Tables S61-S64 and draw Figure S13."""
from pathlib import Path
import shutil
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from figure_style import save_publication_figure

PKG = Path(__file__).resolve().parents[1]
A = PKG / 'analysis/issue_05_leakage'
T = PKG / 'tables'
FIG = PKG / 'figures'
MAPPING = [
    ('benchmark_leakage_sensitivities.tsv', 'Table_S61_benchmark_leakage_sensitivities.tsv'),
    ('benchmark_logo_metrics.tsv', 'Table_S62_benchmark_logo_metrics.tsv'),
    ('historical_2020_leakage_sensitivities.tsv', 'Table_S63_historical_2020_leakage_sensitivities.tsv'),
    ('historical_2020_gene_cv_folds.tsv', 'Table_S64_historical_2020_gene_cv_folds.tsv'),
]
COLORS = {'226': '#176b90', '212': '#c46e21'}


def main():
    for src, dst in MAPPING:
        shutil.copy2(A / src, T / dst)
    bench = pd.read_csv(A / 'benchmark_leakage_sensitivities.tsv', sep='\t')
    bench = bench[bench.subset.eq('all_775')]
    hist = pd.read_csv(A / 'historical_2020_leakage_sensitivities.tsv', sep='\t')
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
    # Panel A: benchmark AUROC difference versus original 226-input fit.
    rows = [('No identifiers', 'no_id_212', '212'), ('Residue ±10', 'residue_pm10_226', '226'),
            ('Residue ±10', 'residue_pm10_212', '212'), ('Residue ±25', 'residue_pm25_226', '226'),
            ('Residue ±25', 'residue_pm25_212', '212')]
    ax = axes[0]
    for j, (lab, key, fs) in enumerate(rows):
        z = bench[bench.analysis.eq(key)].iloc[0]
        ax.errorbar(z.diff_vs_orig226, j, xerr=[[z.diff_vs_orig226 - z.ci95_low], [z.ci95_high - z.diff_vs_orig226]],
                    fmt='o', color=COLORS[fs], capsize=3)
        ax.annotate(f'{z.auroc:.4f}', (z.ci95_high, j), xytext=(5, 0), textcoords='offset points', va='center', fontsize=7)
    ax.set_yticks(range(len(rows)), [f'{l} ({fs})' for l, _, fs in rows]); ax.invert_yaxis()
    ax.axvline(0, color='0.5', ls='--'); ax.grid(axis='x', alpha=.2)
    ax.set_xlabel('Benchmark AUROC difference vs original 226-input fit')
    # Panel B: 2020 resolved AUROC difference versus original 2020 fit.
    rows = [('No identifiers', 'no_id_212', '212'), ('Gene-disjoint 5-fold', 'gene_disjoint_5fold_226', '226'),
            ('Gene-disjoint 5-fold', 'gene_disjoint_5fold_212', '212'), ('Residue ±10', 'residue_pm10_226', '226'),
            ('Residue ±10', 'residue_pm10_212', '212'), ('Residue ±25', 'residue_pm25_226', '226'),
            ('Residue ±25', 'residue_pm25_212', '212')]
    ax = axes[1]
    for j, (lab, key, fs) in enumerate(rows):
        z = hist[hist.analysis.eq(key)].iloc[0]
        d, lo, hi = z.auroc_diff_vs_orig226, z.auroc_ci_low_vs_orig226, z.auroc_ci_high_vs_orig226
        ax.errorbar(d, j, xerr=[[d - lo], [hi - d]], fmt='o', color=COLORS[fs], capsize=3)
        ax.annotate(f'{z.resolved_auroc:.4f}; P/LP@500 {int(z.p500)}', (hi, j), xytext=(5, 0),
                    textcoords='offset points', va='center', fontsize=7)
    ax.set_yticks(range(len(rows)), [f'{l} ({fs})' for l, _, fs in rows]); ax.invert_yaxis()
    ax.axvline(0, color='0.5', ls='--'); ax.grid(axis='x', alpha=.2)
    ax.set_xlabel('2020 resolved-VUS AUROC difference vs original fit')
    ax.set_xlim(right=ax.get_xlim()[1] + 0.012)
    for ext in ('png', 'pdf'):
        save_publication_figure(fig, FIG / f'Figure_S13_leakage_sensitivity.{ext}')
    plt.close(fig)
    print('Tables S61-S64 and Figure S13 generated')


if __name__ == '__main__':
    main()
