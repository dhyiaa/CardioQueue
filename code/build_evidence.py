#!/usr/bin/env python3
"""Build aggregate 226-input CardioQueue evidence and figures from local frozen artifacts.

No row-level records or licensed software are copied into the manuscript package.
"""
from __future__ import annotations
from figure_style import save_publication_figure

import json
import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from catboost import CatBoostClassifier, Pool
from sklearn.metrics import average_precision_score, precision_recall_curve, roc_auc_score, roc_curve

ROOT = Path(__file__).resolve().parents[2]
PKG = Path(__file__).resolve().parents[1]
BRANCH = ROOT / "data_and_results/alphagenome branch"
sys.path.insert(0, str(BRANCH))
import run_modeling as model_code  # noqa: E402

LOCAL = BRANCH / "outputs/category_ablation_v1/models"
PRED = BRANCH / "predictions/category_ablation_v1"
ORIGINAL = ROOT / "Final Cardioqueue_alphagenome__final_alphagenome_Oct19_reduced_model"
SEED = 42
BLUE = "#176b90"
TEAL = "#18a999"
ORANGE = "#c46e21"
GREY = "#77828d"


def out_table(name, frame):
    path = PKG / "tables" / name
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=False)
    return path


def save_fig(name):
    folder = PKG / "figures"
    folder.mkdir(parents=True, exist_ok=True)
    save_publication_figure(plt.gcf(), folder / (name + '.png'), dpi=220, bbox_inches='tight')
    save_publication_figure(plt.gcf(), folder / (name + '.pdf'), bbox_inches='tight')
    plt.close()


def rank(scores, tie):
    return np.lexsort((tie, -np.asarray(scores)))


def found(y, scores, tie, k):
    return int(np.asarray(y)[rank(scores, tie)[:k]].sum())


def reviews_to_80(y, scores, tie):
    target = int(np.ceil(.8 * np.asarray(y).sum()))
    return int(np.flatnonzero(np.cumsum(np.asarray(y)[rank(scores, tie)]) >= target)[0] + 1)


def benchmark():
    frame = pd.read_csv(PRED / "predictions_ordinary.tsv", sep="\t")
    y = frame.outcome.eq("later_pathogenic").to_numpy(dtype=int)
    assert len(frame) == 775 and y.sum() == 436
    genes = frame.evaluation_gene.fillna("__UNKNOWN__").to_numpy()
    assert len(set(genes)) == 40
    score = {"CardioQueue 226": frame.score_c4_plus_context_with_ag.to_numpy(),
             "Matched no-AlphaGenome 210": frame.score_c4_plus_context_without_ag.to_numpy()}
    tie = np.random.default_rng(SEED).random(len(frame))
    rows = []
    for name, s in score.items():
        pred = s >= .5
        tp = int(((y == 1) & pred).sum())
        tn = int(((y == 0) & ~pred).sum())
        rows.append({"model": name, "n": len(y), "plp": int(y.sum()), "blb": int((y == 0).sum()),
                     "auroc": roc_auc_score(y, s), "auprc": average_precision_score(y, s),
                     "tp": tp, "fn": int(y.sum()) - tp, "tn": tn, "fp": int((y == 0).sum()) - tn,
                     "sensitivity": tp / y.sum(), "specificity": tn / (y == 0).sum(),
                     "plp_first_155": found(y, s, tie, 155),
                     "reviews_to_80pct_plp": reviews_to_80(y, s, tie)})
    matched = pd.DataFrame(rows)
    out_table("Table_2_benchmark_and_ablation.tsv", matched)
    out_table("Table_S8_matched_ablation.tsv", matched)

    groups = [np.flatnonzero(genes == g) for g in sorted(set(genes))]
    rng = np.random.default_rng(SEED)
    boot = {"auroc_226": [], "auprc_226": [], "sensitivity_226": [],
            "specificity_226": [], "paired_auroc": [], "paired_specificity": []}
    main, base = score.values()
    for _ in range(5000):
        ix = np.concatenate([groups[j] for j in rng.integers(0, len(groups), len(groups))])
        yi, hi, lo = y[ix], main[ix], base[ix]
        if len(set(yi)) != 2:
            continue
        boot["auroc_226"].append(roc_auc_score(yi, hi))
        boot["auprc_226"].append(average_precision_score(yi, hi))
        boot["sensitivity_226"].append(float((hi[yi == 1] >= .5).mean()))
        boot["specificity_226"].append(float((hi[yi == 0] < .5).mean()))
        boot["paired_auroc"].append(roc_auc_score(yi, hi) - roc_auc_score(yi, lo))
        boot["paired_specificity"].append(float((hi[yi == 0] < .5).mean() - (lo[yi == 0] < .5).mean()))
    b_rows = []
    for key, values in boot.items():
        lo, hi = np.quantile(values, [.025, .975])
        b_rows.append({"metric": key, "ci95_low": lo, "ci95_high": hi, "replicates": len(values)})
    out_table("Table_S2_gene_cluster_intervals.tsv", pd.DataFrame(b_rows))

    source_map = {"HiRO": "legacy_hiro", "eMERGE": "legacy_emerge",
                  "CardioBoost source": "legacy_cardioboost", "SHaRe": "SHaRe_HCM_2026Q1",
                  "PLOS reinterpretation": "Fernandez_Falgueras_PLOS_2024"}
    source_rows = []
    for name, key in source_map.items():
        mask = frame.external_sources.fillna("").str.contains(key, regex=False).to_numpy()
        yi, si = y[mask], main[mask]
        source_rows.append({"source_membership": name, "n": int(mask.sum()), "plp": int(yi.sum()),
                            "blb": int((yi == 0).sum()), "auroc": roc_auc_score(yi, si),
                            "sensitivity_at_0.5": float((si[yi == 1] >= .5).mean()),
                            "specificity_at_0.5": float((si[yi == 0] < .5).mean())})
    source_table = pd.DataFrame(source_rows)
    out_table("Table_S3_source_memberships.tsv", source_table)
    out_table("Table_1_source_memberships.tsv", pd.concat([
        pd.DataFrame([{"source_membership": "Pooled unique alleles", "n": len(y),
                       "plp": int(y.sum()), "blb": int((y == 0).sum()),
                       "auroc": roc_auc_score(y, main)}]),
        source_table[["source_membership", "n", "plp", "blb", "auroc"]].replace({
            "source_membership": {"eMERGE": "eMERGE-III", "SHaRe": "SHaRe HCM",
                                  "PLOS reinterpretation": "Fernandez-Falgueras cohort"}})
    ], ignore_index=True))
    return frame, y, score, tie


def temporal():
    frame = pd.read_csv(PRED / "predictions_temporal.tsv", sep="\t")
    y = frame.outcome.eq("later_pathogenic").to_numpy(dtype=int)
    assert len(frame) == 25481 and y.sum() == 146
    score = {"CardioQueue 226": frame.score_c4_plus_context_with_ag.to_numpy(),
             "Matched no-AlphaGenome 210": frame.score_c4_plus_context_without_ag.to_numpy()}
    tie = np.random.default_rng(SEED).random(len(frame))
    budgets = [100, 500, 1000, 2500, 5000, 10000]
    rows = []
    for name, s in score.items():
        for k in budgets:
            rows.append({"model": name, "rank_budget": k, "queue_fraction": k / len(frame),
                         "later_plp_found": found(y, s, tie, k),
                         "later_plp_total": int(y.sum()), "recall": found(y, s, tie, k) / y.sum(),
                         "random_expected": k * y.sum() / len(frame)})
        rows.append({"model": name, "rank_budget": "to_80pct", "queue_fraction": np.nan,
                     "later_plp_found": reviews_to_80(y, s, tie), "later_plp_total": int(y.sum()),
                     "recall": np.nan, "random_expected": np.nan})
    out_table("Table_3_historical_vus_queue.tsv", pd.DataFrame(rows))
    genes = frame.evaluation_gene.fillna("__UNKNOWN__").to_numpy()
    groups = [np.flatnonzero(genes == g) for g in sorted(set(genes))]
    rng = np.random.default_rng(SEED)
    main, base = score.values()
    diff = {500: [], 5000: []}
    for _ in range(5000):
        ix = np.concatenate([groups[j] for j in rng.integers(0, len(groups), len(groups))])
        for k in diff:
            diff[k].append(found(y[ix], main[ix], tie[ix], k) -
                           found(y[ix], base[ix], tie[ix], k))
    out_table("Table_S4_temporal_paired_intervals.tsv", pd.DataFrame([
        {"budget": k, "effect": found(y, main, tie, k) - found(y, base, tie, k),
         "ci95_low": np.quantile(v, .025), "ci95_high": np.quantile(v, .975),
         "replicates": len(v), "gene_clusters": len(groups)} for k, v in diff.items()]))
    return frame, y, score, tie


def feature_analysis(ordinary):
    model_file = LOCAL / "ordinary/c4_plus_context_with_ag/model.cbm"
    manifest = json.loads((model_file.parent / "manifest.json").read_text())
    inventory = pd.read_csv(ORIGINAL / "tables/selected_feature_inventory.tsv", sep="\t")
    category = dict(zip(inventory.feature, inventory.category))
    features = manifest["features"]
    assert len(features) == 226 and len(set(features)) == 226
    types = json.loads((ORIGINAL / "analysis/selected_feature_schema.json").read_text())
    cats = [f for f in types["categorical_features"] if f in features]
    # read_arm enforces source hashes, exact split counts, and score joins.
    config = json.loads((BRANCH / "study_config.json").read_text())
    ag = pd.read_csv(BRANCH / "data/alphagenome_features.tsv", sep="\t")
    table, original_schema, _, _, _, evaluation, idx = model_code.read_arm("ordinary", config, ag)
    base = [f for f in features if not f.startswith("ag_")]
    schema = {"features": base, "categorical_features": cats,
              "numeric_features": [f for f in types["numeric_features"] if f in base]}
    matrix = model_code.matrix_for(table, schema, [f for f in features if f.startswith("ag_")])
    assert list(matrix) == features
    assert np.array_equal(evaluation.variant_id.to_numpy(), ordinary.variant_id.to_numpy())
    pool = Pool(matrix.loc[idx], cat_features=cats)
    model = CatBoostClassifier()
    model.load_model(model_file)
    predictions = model.predict_proba(pool)[:, 1]
    assert np.max(np.abs(predictions - ordinary.score_c4_plus_context_with_ag.to_numpy())) < 1e-12
    shap = model.get_feature_importance(pool, type="ShapValues", thread_count=4)
    assert shap.shape == (775, 227)
    raw = model.predict(pool, prediction_type="RawFormulaVal")
    shap_error = float(np.max(np.abs(shap.sum(axis=1) - raw)))
    assert shap_error < 1e-7
    importance = pd.read_csv(model_file.parent / "importance.tsv", sep="\t")
    assert importance.feature.tolist() == features
    feature_rows = pd.DataFrame({"feature": features,
                                 "category": [category[f] for f in features],
                                 "catboost_importance": importance.importance.to_numpy(),
                                 "mean_abs_shap_log_odds": np.mean(np.abs(shap[:, :-1]), axis=0)})
    feature_rows["shap_share_pct"] = 100 * feature_rows.mean_abs_shap_log_odds / feature_rows.mean_abs_shap_log_odds.sum()
    out_table("Table_S1_exact_feature_contributions.tsv", feature_rows)
    group = feature_rows.groupby("category", sort=False).agg(
        fields=("feature", "count"), catboost_importance=("catboost_importance", "sum"),
        mean_abs_shap_log_odds=("mean_abs_shap_log_odds", "sum"),
        shap_share_pct=("shap_share_pct", "sum")).reset_index()
    out_table("Table_1_input_categories.tsv", group)
    out_table("Table_S7_input_categories.tsv", group)
    top = feature_rows.sort_values("mean_abs_shap_log_odds", ascending=False).head(20)
    out_table("Table_S5_top_20_shap_features.tsv", top)
    m = {"ordinary_model_sha256": model_code.sha256(model_file),
         "ordinary_best_iteration": manifest["best_iteration"],
         "shap_logit_additivity_max_error": shap_error,
         "shap_evaluation_rows": 775, "feature_count": len(features),
         "alpha_genome_fields": sum(f.startswith("ag_") for f in features)}
    (PKG / "analysis" / "model_manifest_summary.json").parent.mkdir(parents=True, exist_ok=True)
    (PKG / "analysis" / "model_manifest_summary.json").write_text(json.dumps(m, indent=2) + "\n")
    # Preserve the exact ordered inference schema without fitted data.
    (PKG / "analysis" / "feature_schema.json").write_text(json.dumps({
        "features": features, "categorical_features": cats,
        "numeric_features": [f for f in features if f not in cats]}, indent=2) + "\n")
    return group, top


def figures(ordinary, oy, oscore, otie, historical, hy, hscore, htie, group, top):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "figure.facecolor": "white", "savefig.facecolor": "white"})
    # Figure 1: parallel pathways. Arrows connect stages within each separately
    # fitted analysis; the shared input definition is not a shared binary.
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
    fig, ax = plt.subplots(figsize=(14, 5.5))
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.axis("off")
    ink = "#17394b"
    ax.text(.5, .965, "CardioQueue study design", ha="center", va="top",
            fontsize=16, weight="bold", color=ink)
    ax.add_patch(FancyBboxPatch((.12, .81), .86, .095,
                 boxstyle="round,pad=0.008,rounding_size=0.013",
                 facecolor="#edf3f5", edgecolor="#cbdde4", linewidth=1))
    ax.text(.55, .858,
            "Shared input definition: consequence · transcript · population · conservation · gene/protein · AlphaGenome",
            ha="center", va="center", fontsize=10.3, color=ink)

    def box(x, y, width, accent, heading, lines):
        ax.add_patch(FancyBboxPatch((x, y), width, .235,
                     boxstyle="round,pad=0.008,rounding_size=0.016",
                     facecolor="#f6f9fa", edgecolor=accent, linewidth=1.3))
        ax.text(x+.014, y+.192, heading, ha="left", va="center",
                fontsize=11, weight="bold", color=accent)
        for i, line in enumerate(lines):
            ax.text(x+.014, y+.146-i*.047, line, ha="left", va="center",
                    fontsize=9.7, color=ink)

    for y, accent, label, stages in [
        (.49, BLUE, "A  CLASSIFIED-ALLELE BENCHMARK", [
            ("Development labels", ["35,796 train · 6,317 validation",
                                     "1,233 candidate evaluation alleles", "excluded by exact allele"]),
            ("CardioQueue fit", ["Binary ClinVar-derived labels", "VUS excluded from fitting"]),
            ("Held-out allele evaluation", ["775 unique alleles · 40 genes",
                                                 "436 P/LP · 339 B/LB",
                                                 "Configuration selected after outcome review"])]),
        (.115, TEAL, "B  HISTORICAL VUS REVIEW LIST", [
            ("January 2024 labels", ["23,851 train · 4,210 validation",
                                      "Baseline VUS excluded", "from fitting"]),
            ("Historical fit", ["Separate model binary", "Some predictors postdate", "January 2024"]),
            ("VUS ranked → July 2026 check", ["25,481 baseline VUS ranked",
                                                "146 P/LP · 309 B/LB",
                                                "24,879 VUS · 147 other/unavailable"])])]:
        ax.text(.012, y+.275, label, ha="left", va="center",
                fontsize=11, weight="bold", color=accent)
        for x, width, (heading, lines) in zip((.12, .43, .67), (.27, .20, .31), stages):
            box(x, y, width, accent, heading, lines)
        for x0, x1 in ((.397, .423), (.638, .663)):
            ax.add_patch(FancyArrowPatch((x0, y+.118), (x1, y+.118),
                         arrowstyle="-|>", mutation_scale=16, linewidth=1.5,
                         color=accent))
    fig.tight_layout(pad=.6)
    save_fig("Figure_1_design")

    # Figure 4: benchmark discrimination and fixed threshold counts.
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.8))
    s = oscore["CardioQueue 226"]
    fpr, tpr, _ = roc_curve(oy, s)
    axes[0].plot(fpr, tpr, color=BLUE, lw=2.3)
    axes[0].plot([0,1],[0,1], color="#b9c1c7", ls="--")
    axes[0].set(xlabel='1 − specificity', ylabel='Sensitivity', xlim=(0, 1), ylim=(0, 1))
    precision, recall, _ = precision_recall_curve(oy, s)
    axes[1].plot(recall, precision, color=BLUE, lw=2.3)
    axes[1].axhline(oy.mean(), color="#b9c1c7", ls="--")
    axes[1].set(xlabel='Recall', ylabel='Precision', xlim=(0, 1), ylim=(0, 1))
    axes[2].bar([0,1], [427,309], color=[BLUE,TEAL], width=.55)
    axes[2].bar([0,1], [9,30], bottom=[427,309], color="#d9e0e3", width=.55)
    axes[2].set_xticks([0,1], ["P/LP\n(n=436)", "B/LB\n(n=339)"])
    axes[2].set(ylabel='Benchmark variants', ylim=(0, 480))
    axes[2].text(0,215,"427 above 0.5",ha="center",color="white",weight="bold",fontsize=9)
    axes[2].text(1,150,"309 below 0.5",ha="center",color="white",weight="bold",fontsize=9)
    fig.tight_layout(w_pad=2.0)
    save_fig("Figure_7_benchmark")

    # Figure 5: intended task, complete historical VUS queue. The right panel
    # shows the two fixed review capacities as recovered fractions of 146.
    fig, axes = plt.subplots(1, 2, figsize=(11.7, 4.2),
                             gridspec_kw={"width_ratios": [1.45, 1]})
    s = hscore["CardioQueue 226"]
    curve = np.cumsum(hy[rank(s, htie)])
    limit = 10000
    xs = np.arange(1, limit+1)
    axes[0].plot(xs, curve[:limit], color=BLUE, lw=2.5, label="CardioQueue")
    axes[0].plot(xs, xs*hy.sum()/len(hy), color=GREY, ls="--", lw=1.6,
                 label="Random-order expectation")
    axes[0].set(xlabel='Records selected for review', ylabel='Later P/LP labels found', xlim=(0, limit), ylim=(0, 150))
    for k, offset in [(500, (8, 10)), (5000, (8, -19))]:
        axes[0].scatter(k, curve[k-1], s=50, color=ORANGE, zorder=5)
        axes[0].annotate(f"{int(curve[k-1])} at {k:,}", (k, curve[k-1]),
                         xytext=offset, textcoords="offset points", fontsize=9,
                         color="#6d451f", weight="bold")
    axes[0].legend(loc="lower right", frameon=False, fontsize=9)
    budgets = [500, 5000]
    observed = np.array([int(curve[k-1]) for k in budgets])
    observed_pct = 100*observed/hy.sum()
    random_pct = 100*np.array(budgets)/len(hy)
    yy = np.array([1, 0])
    axes[1].barh(yy, observed_pct, color=[BLUE, TEAL], height=.42)
    axes[1].scatter(random_pct, yy, marker="|", s=180, linewidths=2.2,
                    color=GREY, zorder=4, label="Random-order expectation")
    for i, y in enumerate(yy):
        axes[1].text(observed_pct[i]+1.5, y,
                     f"{observed[i]}/146  ({observed_pct[i]:.1f}%)",
                     va="center", fontsize=9, color="#17394b", weight="bold")
    axes[1].set_yticks(yy, ["First 500", "First 5,000"])
    axes[1].set(xlim=(0, 84), xlabel='Share of 146 later P/LP labels found (%)')
    fig.tight_layout(w_pad=3.0)
    save_fig("Figure_5_ranked_recovery")

    # Figure 4: descriptive use of annotation groups in the fitted 226-input model.
    names = [x.replace(" and annotation availability", "/availability")
               .replace("Variant consequence and transcript context", "VEP consequence/transcript")
               .replace("Additional dbNSFP sequence/transcript context", "dbNSFP context")
               .replace("Protein sequence and functional context", "UniProt protein context")
               .replace("AlphaGenome regulatory/splicing", "AlphaGenome")
               .replace("Evolutionary conservation", "Conservation")
               .replace("Population frequency", "Population") for x in group.category]
    order_idx = np.argsort(group.catboost_importance.to_numpy())
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.1), sharey=True)
    yy = np.arange(len(group))
    axes[0].barh(yy, group.catboost_importance.to_numpy()[order_idx], color=BLUE)
    axes[1].barh(yy, group.shap_share_pct.to_numpy()[order_idx], color=TEAL)
    axes[0].set_yticks(yy, [names[i] for i in order_idx])
    axes[0].set(xlabel='CatBoost prediction-change importance (%)')
    axes[1].set(xlabel='Share of mean |SHAP| in log-odds (%)')
    fig.tight_layout(w_pad=2)
    save_fig("Figure_S2_feature_contributions")

    # Supplementary Figure S1: paired effects; intervals are descriptive after
    # configuration selection and must not be read as prospective gains.
    main = oscore["CardioQueue 226"]
    base = oscore["Matched no-AlphaGenome 210"]
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 3.7),
                             gridspec_kw={"width_ratios": [1, 1.5]})
    auroc_delta = roc_auc_score(oy, main) - roc_auc_score(oy, base)
    auroc_ci = pd.read_csv(PKG / "tables/Table_S2_gene_cluster_intervals.tsv", sep="\t")
    auroc_ci = auroc_ci.loc[auroc_ci.metric.eq("paired_auroc")].iloc[0]
    axes[0].errorbar(auroc_delta, 0, xerr=[[auroc_delta-auroc_ci.ci95_low],
                                           [auroc_ci.ci95_high-auroc_delta]],
                     fmt="o", color=BLUE, ecolor=BLUE, capsize=4, lw=2, markersize=8)
    axes[0].axvline(0, color=GREY, ls="--", lw=1)
    axes[0].set(xlim=(-0.003, 0.016), ylim=(-0.5, 0.6), yticks=[], xlabel='Paired AUROC difference (226 − 210)')
    axes[0].text(.001, .36,
                 f"0.9868 vs 0.9806\nΔ {auroc_delta:+.4f}  [0.0003, 0.0118]",
                 fontsize=9, color="#17394b")
    axes[1].axvline(0, color=GREY, ls="--", lw=1)
    temporal_ci = pd.read_csv(PKG / "tables/Table_S4_temporal_paired_intervals.tsv", sep="\t")
    colors = [ORANGE, TEAL]
    for i, k in enumerate([500, 5000]):
        row = temporal_ci.loc[temporal_ci.budget.eq(k)].iloc[0]
        axes[1].errorbar(row.effect, 1-i,
                         xerr=[[row.effect-row.ci95_low], [row.ci95_high-row.effect]],
                         fmt="o", color=colors[i], ecolor=colors[i],
                         capsize=4, lw=2, markersize=8)
        axes[1].text(22, 1-i, f"{[22,95][i]} vs {[24,89][i]}",
                     va="center", fontsize=9, color="#17394b")
    axes[1].set(yticks=[1, 0], yticklabels=['First 500', 'First 5,000'], xlim=(-14, 36), ylim=(-0.65, 1.65), xlabel='Paired difference in later P/LP found (226 − 210)')
    fig.tight_layout(w_pad=3.0)
    save_fig("Figure_S1_matched_ablation")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--figures-only", action="store_true")
    args = parser.parse_args()
    PKG.mkdir(parents=True, exist_ok=True)
    if args.figures_only:
        ordinary = pd.read_csv(PRED / "predictions_ordinary.tsv", sep="\t")
        historical = pd.read_csv(PRED / "predictions_temporal.tsv", sep="\t")
        oy = ordinary.outcome.eq("later_pathogenic").to_numpy(dtype=int)
        hy = historical.outcome.eq("later_pathogenic").to_numpy(dtype=int)
        oscore = {"CardioQueue 226": ordinary.score_c4_plus_context_with_ag.to_numpy(),
                  "Matched no-AlphaGenome 210": ordinary.score_c4_plus_context_without_ag.to_numpy()}
        hscore = {"CardioQueue 226": historical.score_c4_plus_context_with_ag.to_numpy(),
                  "Matched no-AlphaGenome 210": historical.score_c4_plus_context_without_ag.to_numpy()}
        otie = np.random.default_rng(SEED).random(len(ordinary))
        htie = np.random.default_rng(SEED).random(len(historical))
        group = pd.read_csv(PKG / "tables/Table_1_input_categories.tsv", sep="\t")
        top = pd.read_csv(PKG / "tables/Table_S5_top_20_shap_features.tsv", sep="\t")
    else:
        ordinary, oy, oscore, otie = benchmark()
        historical, hy, hscore, htie = temporal()
        group, top = feature_analysis(ordinary)
    figures(ordinary, oy, oscore, otie, historical, hy, hscore, htie, group, top)
    print("Built aggregate tables, schema, SHAP, and figures for the 226-input model.")


if __name__ == "__main__":
    main()
