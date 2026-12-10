#!/usr/bin/env python3
"""Score the 2020 VUS queue and make 100-record aggregate recovery curves.

Only aggregate results are written. The shared knee is a descriptive piecewise
linear approximation of two outcome-recovery curves, not a clinical cutoff.
"""

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from catboost import CatBoostClassifier, Pool
from scipy.stats import hypergeom
from sklearn.metrics import (roc_auc_score, average_precision_score,
    confusion_matrix, matthews_corrcoef, f1_score, balanced_accuracy_score)


ROOT = Path(__file__).resolve().parents[2]
TABLE = ROOT / "data_and_results/datasets/modeling/ready/modeling_table_temporal_clinvar_2024.tsv"
LABELS = ROOT / "data_and_results/alphagenome branch/data/earlier_window_labels.tsv"
AG = ROOT / "data_and_results/alphagenome branch/data/alphagenome_features.tsv"
SCHEMA = ROOT / "main_cardioqueue/analysis/feature_schema.json"
MODELS = ROOT / "data_and_results/alphagenome branch/data/earlier_window_models"
ARCHIVE20 = ROOT / "data_and_results/datasets/clinvar/archive/variant_summary_2020-01.txt.gz"
ARCHIVE24 = ROOT / "data_and_results/datasets/clinvar/archive/variant_summary_2024-01.txt.gz"
OUT = ROOT / "main_cardioqueue/analysis"
BUDGETS = np.array(list(range(100, 7700, 100)) + [7699])
HIGH = {"frameshift_variant", "stop_gained", "splice_donor_variant",
        "splice_acceptor_variant", "start_lost", "stop_lost"}
MODERATE = {"missense_variant", "inframe_deletion", "inframe_insertion",
            "protein_altering_variant"}
LOW = {"synonymous_variant", "splice_region_variant"}


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def age_order(frame):
    allowed = set(frame.variant_id)
    parts = []
    cols = ["#AlleleID", "Assembly", "Chromosome", "PositionVCF",
            "ReferenceAlleleVCF", "AlternateAlleleVCF"]
    for chunk in pd.read_csv(ARCHIVE24, sep="\t", usecols=cols,
                             chunksize=250_000, low_memory=False):
        chunk = chunk[chunk.Assembly.eq("GRCh38")].copy()
        pos = pd.to_numeric(chunk.PositionVCF, errors="coerce")
        chunk = chunk[pos.notna() & chunk.ReferenceAlleleVCF.notna()
                      & chunk.AlternateAlleleVCF.notna()].copy()
        chunk["variant_id"] = (chunk.Chromosome.astype(str) + "-"
            + pos.loc[chunk.index].astype(int).astype(str) + "-"
            + chunk.ReferenceAlleleVCF.astype(str) + "-"
            + chunk.AlternateAlleleVCF.astype(str))
        parts.append(chunk.loc[chunk.variant_id.isin(allowed), ["#AlleleID", "variant_id"]])
    bridge = pd.concat(parts).drop_duplicates()
    bridge = bridge[~bridge["#AlleleID"].duplicated(keep=False)]
    bridge = bridge[~bridge.variant_id.duplicated(keep=False)]
    parts = []
    for chunk in pd.read_csv(ARCHIVE20, sep="\t",
                             usecols=["#AlleleID", "Assembly", "LastEvaluated"],
                             chunksize=250_000, low_memory=False):
        parts.append(chunk.loc[chunk.Assembly.eq("GRCh38"),
                               ["#AlleleID", "LastEvaluated"]])
    dates = pd.concat(parts).merge(bridge, on="#AlleleID", validate="many_to_one")
    dates["date"] = pd.to_datetime(dates.LastEvaluated, errors="coerce")
    dates = dates[["variant_id", "date"]].drop_duplicates()
    assert dates.groupby("variant_id").size().max() == 1
    age = frame[["variant_id"]].merge(dates, on="variant_id", how="left", validate="one_to_one")
    assert age.date.notna().sum() == 7649
    age["missing"] = age.date.isna()
    return age.sort_values(["missing", "date", "variant_id"], na_position="last").index.to_numpy()


def simple_orders(frame):
    term = frame.vep_worst_consequence.fillna("")
    severity = np.select([term.isin(HIGH), term.isin(MODERATE), term.isin(LOW)],
                         [3, 2, 1], default=0)
    af = pd.to_numeric(frame["dbnsfp_gnomAD4.1_joint_AF"], errors="coerce")
    assert int(af.notna().sum()) == 4352
    rule = pd.DataFrame({"severity": severity, "af": af.fillna(-1.0),
                         "variant_id": frame.variant_id})
    high = rule.sort_values(["severity", "af", "variant_id"],
                            ascending=[False, True, True]).index.to_numpy()
    return high, high[::-1]


def shared_knee(curves):
    """Fit continuous two-segment lines with one shared break, equal outcome weight."""
    selected = curves[(curves.method == "CardioQueue 226") &
                      (curves.target.isin(["later_plp", "later_blb"]))]
    xs = BUDGETS / 7699
    by_target = {t: selected[selected.target.eq(t)].sort_values("budget")
                 for t in ("later_plp", "later_blb")}
    assert all(len(v) == len(BUDGETS) for v in by_target.values())
    fit_rows = []
    for budget in range(200, 5001, 100):
        k = budget / 7699
        design = np.column_stack([xs, np.maximum(xs-k, 0)])
        error = 0.0
        for target, group in by_target.items():
            y = group.found.to_numpy() / group.total.to_numpy()
            coef = np.linalg.lstsq(design, y, rcond=None)[0]
            error += float(np.sum((y-design @ coef)**2))
        fit_rows.append((error, budget))
    return min(fit_rows)[1]


def single_knee(curves, target):
    group = curves[(curves.method == "CardioQueue 226") &
                   (curves.target == target)].sort_values("budget")
    x = group.budget.to_numpy() / 7699
    y = group.found.to_numpy() / group.total.to_numpy()
    errors = []
    for budget in range(200, 5001, 100):
        k = budget / 7699
        design = np.column_stack([x, np.maximum(x-k, 0)])
        coef = np.linalg.lstsq(design, y, rcond=None)[0]
        errors.append((float(np.sum((y-design @ coef)**2)), budget))
    return min(errors)[1]


def main():
    schema = json.loads(SCHEMA.read_text())
    all_cols = schema["features"]
    nonag = [col for col in all_cols if not col.startswith("ag_")]
    agcols = [col for col in all_cols if col.startswith("ag_")]
    needed = set(nonag) | {"variant_id", "primary_gene", "primary_model_inclusion",
                           "clinvar_current_class", "vep_worst_consequence",
                           "dbnsfp_gnomAD4.1_joint_AF"}
    frame = pd.read_csv(TABLE, sep="\t", usecols=lambda c: c in needed, low_memory=False)
    labels = pd.read_csv(LABELS, sep="\t", usecols=["variant_id", "class_2020"])
    frame = frame.merge(labels, on="variant_id", validate="one_to_one")
    frame = frame[frame.primary_model_inclusion.eq("include") &
                  frame.class_2020.eq("VUS")].copy().reset_index(drop=True)
    assert len(frame) == 7699 and frame.variant_id.is_unique
    extras = pd.read_csv(AG, sep="\t", usecols=["variant_id", "primary_gene"] + agcols)
    frame = frame.merge(extras, on=["variant_id", "primary_gene"], how="left",
                        validate="one_to_one")
    for col in agcols:
        if col.startswith("ag_available_"):
            frame[col] = frame[col].fillna(0).astype(int)
    for col in schema["categorical_features"]:
        frame[col] = frame[col].astype("string").fillna("__MISSING__").astype(str)
    for col in schema["numeric_features"]:
        frame[col] = pd.to_numeric(frame[col], errors="coerce")
    outcome = frame.clinvar_current_class.map({"Pathogenic": "later_plp",
        "Benign": "later_blb", "VUS": "still_vus"}).fillna("other_or_unavailable").to_numpy()
    totals = {target: int(np.sum(outcome == target)) for target in ("later_plp", "later_blb")}
    assert totals == {"later_plp": 170, "later_blb": 279}

    orders = {}
    boundary_audit = []
    resolved_metrics = []
    threshold_inputs = []
    tie = np.random.default_rng(42).random(len(frame))
    for method, cols, suffix in (("CardioQueue 226", all_cols, "226"),
                                 ("No-AlphaGenome 210", nonag, "210")):
        model = CatBoostClassifier()
        model.load_model(MODELS / f"2020_2026_{suffix}.cbm")
        categorical = [col for col in schema["categorical_features"] if col in cols]
        scores = model.predict_proba(Pool(frame[cols], cat_features=categorical))[:, 1]
        resolved = np.isin(outcome, ["later_plp", "later_blb"])
        y = (outcome[resolved] == "later_plp").astype(int)
        p = scores[resolved]
        threshold_inputs.append((method,y,p,frame.loc[resolved,'primary_gene'].to_numpy()))
        predicted = (p >= .5).astype(int)
        tn, fp, fn, tp = map(int, confusion_matrix(y, predicted, labels=[0,1]).ravel())
        assert len(y)==449 and int(y.sum())==170
        resolved_metrics.append({"method":method,"threshold":.5,"n":len(y),
            "later_plp":170,"later_blb":279,"tp":tp,"fn":fn,"fp":fp,"tn":tn,
            "sensitivity":tp/(tp+fn),"specificity":tn/(tn+fp),
            "precision_ppv":tp/(tp+fp) if tp+fp else float("nan"),
            "npv":tn/(tn+fn) if tn+fn else float("nan"),
            "accuracy":(tp+tn)/len(y),"balanced_accuracy":balanced_accuracy_score(y,predicted),
            "f1":f1_score(y,predicted),"mcc":matthews_corrcoef(y,predicted),
            "auroc":roc_auc_score(y,p),"auprc":average_precision_score(y,p)})
        orders[(method, "later_plp")] = np.lexsort((tie, -scores))
        orders[(method, "later_blb")] = np.lexsort((tie, scores))
        for high_k, low_k in ((1000,400),(2800,1000)):
            high_order=orders[(method,"later_plp")]
            low_order=orders[(method,"later_blb")]
            overlap=len(set(high_order[:high_k]) & set(low_order[:low_k]))
            assert overlap==0
            boundary_audit.append({"method":method,"high_budget":high_k,"low_budget":low_k,
                "overlap_records":overlap,
                "high_last_score":float(scores[high_order[high_k-1]]),
                "high_next_score":float(scores[high_order[high_k]]),
                "low_last_score":float(scores[low_order[low_k-1]]),
                "low_next_score":float(scores[low_order[low_k]]),
                "high_boundary_tie":bool(scores[high_order[high_k-1]]==scores[high_order[high_k]]),
                "low_boundary_tie":bool(scores[low_order[low_k-1]]==scores[low_order[low_k]])})
    from optimize_resolved_vus_thresholds import run as optimize_thresholds
    optimize_thresholds(threshold_inputs)
    simple_high, simple_low = simple_orders(frame)
    orders[("Consequence + frequency", "later_plp")] = simple_high
    orders[("Consequence + frequency", "later_blb")] = simple_low
    age = age_order(frame)
    orders[("Oldest evaluated first", "later_plp")] = age
    orders[("Oldest evaluated first", "later_blb")] = age

    rows = []
    for target, total in totals.items():
        for method in ("CardioQueue 226", "No-AlphaGenome 210",
                       "Consequence + frequency", "Oldest evaluated first"):
            ranked = (outcome[orders[(method, target)]] == target).astype(int)
            cum = np.cumsum(ranked)
            for budget in BUDGETS:
                rows.append({"target": target, "method": method, "budget": int(budget),
                    "queue_n": len(frame), "total": total, "found": int(cum[budget-1]),
                    "random_expected": budget*total/len(frame),
                    "random_95_low": int(hypergeom.ppf(.025, len(frame), total, budget)),
                    "random_95_high": int(hypergeom.ppf(.975, len(frame), total, budget))})
    curves = pd.DataFrame(rows)
    pd.DataFrame(resolved_metrics).to_csv(OUT / "Table_2020_2026_resolved_label_test.tsv",sep="\t",index=False)
    composition = []
    for (method, target), order in orders.items():
        if method not in ("CardioQueue 226", "No-AlphaGenome 210"):
            continue
        for budget in BUDGETS:
            for category in ("later_plp", "later_blb", "still_vus", "other_or_unavailable"):
                total = int(np.sum(outcome == category))
                found = int(np.sum(outcome[order[:budget]] == category))
                composition.append({"method": method, "direction": "high" if target == "later_plp" else "low",
                    "budget": int(budget), "queue_n": len(frame), "queue_pct": 100*budget/len(frame),
                    "outcome": category, "outcome_total": total, "found": found,
                    "recovery_pct": 100*found/total, "selected_pct": 100*found/budget})
    pd.DataFrame(composition).to_csv(OUT / "Table_2020_queue_composition_100step.tsv", sep="\t", index=False)
    # Verify the full-resolution procedure reproduces frozen five-budget sources.
    anchors = pd.read_csv(OUT / "Table_exploratory_2020_2026_bidirectional_queue.tsv", sep="\t")
    for method, model in (("CardioQueue 226", "CardioQueue 226"),
                          ("No-AlphaGenome 210", "Matched no-AlphaGenome 210")):
        for target, direction in (("later_plp", "high_score"),
                                  ("later_blb", "low_score")):
            old = anchors[(anchors.model == model) & (anchors.outcome == target)
                          & (anchors.direction == direction)]
            for row in old.itertuples():
                now = curves[(curves.method == method) & (curves.target == target)
                             & (curves.budget == row.rank_budget)]
                assert len(now) == 1 and int(now.iloc[0].found) == row.found
    for method, path in (("Consequence + frequency",
                          OUT / "Table_exploratory_2020_consequence_frequency_baseline.tsv"),
                         ("Oldest evaluated first",
                          OUT / "Table_exploratory_2020_periodic_review_baseline.tsv")):
        old = pd.read_csv(path, sep="\t")
        if method == "Consequence + frequency":
            old = old[old.missing_policy.eq("missing_as_rare")]
        for target, direction, col in (("later_plp", "high", "later_plp"),
                                        ("later_blb", "low", "later_blb")):
            subset = old if method == "Oldest evaluated first" else old[old.direction.eq(direction)]
            for row in subset.itertuples():
                now = curves[(curves.method == method) & (curves.target == target)
                             & (curves.budget == row.rank_budget)]
                assert len(now) == 1 and int(now.iloc[0].found) == getattr(row, col)

    knee = shared_knee(curves)
    single_knees = {target: single_knee(curves, target) for target in totals}
    model_curves = curves[curves.method.eq("CardioQueue 226")]
    joint_80 = next(int(budget) for budget in BUDGETS if all(
        model_curves[(model_curves.target.eq(target)) &
                     (model_curves.budget.eq(budget))].iloc[0].found / total >= .8
        for target, total in totals.items()))
    curves.to_csv(OUT / "Table_exploratory_2020_comparator_100step_curves.tsv",
                  sep="\t", index=False)
    manifest = {"status": "exploratory review plot data, not manuscript or clinical stopping rule",
        "queue_n": len(frame), "step": 100, "final_budget": 7699,
        "targets": totals, "joint_piecewise_knee_budget_per_direction": knee,
        "individual_piecewise_knees_per_direction": single_knees,
        "first_budget_with_at_least_80pct_of_both_outcomes_per_direction": joint_80,
        "knee_method": "Grid search 200..5000 in 100-record increments; one common continuous two-segment breakpoint minimizes equal-weight sum of squared recovery-fraction residuals for CardioQueue high-end P/LP and low-end B/LB. Through-origin lines; no uncertainty interval. Not a clinical review cutoff.",
        "two_direction_budget_warning": "A budget of k per direction means two alternative k-record queues, not one k-record combined policy. A planned two-tail workflow examining k from each end would use up to 2k distinct records when 2k <= 7699.",
        "model_sha256": {suffix: digest(MODELS / f"2020_2026_{suffix}.cbm")
                         for suffix in ("226", "210")},
        "comparator_note": "Consequence/frequency uses later annotations; oldest-first uses 2020 LastEvaluated. Neither is observed usual care."}
    (OUT / "exploratory_2020_comparator_100step_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n")
    (OUT / "2020_changepoint_score_boundary_audit.json").write_text(
        json.dumps({"status":"Exploratory rank boundaries, not calibrated clinical probability thresholds",
                    "tie_rule":"label-blind RNG seed 42 as in original historical scorer",
                    "boundaries":boundary_audit},indent=2)+"\n")
    print(json.dumps({"joint_knee_per_direction": knee,
        "individual_knees": single_knees, "first_80pct_both_per_direction": joint_80,
        "counts_at_knee": curves[(curves.method == "CardioQueue 226") &
                                  (curves.budget == knee)][["target", "found", "total"]].to_dict("records"),
        "row_count": len(curves)}, indent=2))


if __name__ == "__main__":
    main()
