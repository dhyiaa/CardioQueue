#!/usr/bin/env python3
"""Score the 2020 VUS queue at both ends for 2026 observed classes."""

from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from catboost import CatBoostClassifier, Pool

ROOT = Path(__file__).resolve().parents[2]
TABLE = ROOT / "data_and_results/datasets/modeling/ready/modeling_table_temporal_clinvar_2024.tsv"
LABELS = ROOT / "data_and_results/alphagenome branch/data/earlier_window_labels.tsv"
AG = ROOT / "data_and_results/alphagenome branch/data/alphagenome_features.tsv"
SCHEMA = ROOT / "main_cardioqueue/analysis/feature_schema.json"
LOCAL = ROOT / "data_and_results/alphagenome branch/data/earlier_window_models"
OUT = ROOT / "main_cardioqueue/analysis"
BUDGETS = (100, 500, 1000, 2500, 5000)
SEED = 20261114
REPS = 100_000
CLASSES = ("later_plp", "later_blb", "still_vus", "other_or_unavailable")


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main():
    schema = json.loads(SCHEMA.read_text())
    all_features = schema["features"]
    nonag = [col for col in all_features if not col.startswith("ag_")]
    agcols = [col for col in all_features if col.startswith("ag_")]
    needed = set(nonag) | {"variant_id", "primary_gene", "primary_model_inclusion", "clinvar_current_class"}
    frame = pd.read_csv(TABLE, sep="\t", usecols=lambda c: c in needed, low_memory=False)
    labels = pd.read_csv(LABELS, sep="\t", usecols=["variant_id", "class_2020"])
    frame = frame.merge(labels, on="variant_id", validate="one_to_one")
    frame = frame[frame.primary_model_inclusion.eq("include") & frame.class_2020.eq("VUS")].copy()
    assert len(frame) == 7699 and frame.variant_id.is_unique
    extras = pd.read_csv(AG, sep="\t", usecols=["variant_id", "primary_gene"] + agcols)
    frame = frame.merge(extras, on=["variant_id", "primary_gene"], how="left", validate="one_to_one")
    for col in agcols:
        if col.startswith("ag_available_"):
            frame[col] = frame[col].fillna(0).astype(int)
    for col in schema["categorical_features"]:
        frame[col] = frame[col].astype("string").fillna("__MISSING__").astype(str)
    for col in schema["numeric_features"]:
        frame[col] = pd.to_numeric(frame[col], errors="coerce")
    frame["observed_2026_outcome"] = frame.clinvar_current_class.map({
        "Pathogenic": "later_plp", "Benign": "later_blb", "VUS": "still_vus"
    }).fillna("other_or_unavailable")
    counts = frame.observed_2026_outcome.value_counts()
    assert {key: int(counts.get(key, 0)) for key in CLASSES} == {
        "later_plp": 170, "later_blb": 279, "still_vus": 6934, "other_or_unavailable": 316}
    n = len(frame)
    rng = np.random.default_rng(SEED)
    random_ref = {}
    for category in CLASSES:
        total = int(counts[category])
        for budget in BUDGETS:
            samples = rng.hypergeometric(total, n-total, budget, size=REPS)
            random_ref[(category, budget)] = (float(samples.mean()),
                int(np.quantile(samples, .025)), int(np.quantile(samples, .975)))
    rows = []
    tie = np.random.default_rng(42).random(n)
    for model_name, cols, suffix in (
        ("CardioQueue 226", all_features, "226"),
        ("Matched no-AlphaGenome 210", nonag, "210")):
        model_path = LOCAL / f"2020_2026_{suffix}.cbm"
        model = CatBoostClassifier()
        model.load_model(model_path)
        categorical = [col for col in schema["categorical_features"] if col in cols]
        scores = model.predict_proba(Pool(frame[cols], cat_features=categorical))[:, 1]
        for direction, order in (("high_score", np.lexsort((tie, -scores))),
                                 ("low_score", np.lexsort((tie, scores)))):
            ranked = frame.observed_2026_outcome.to_numpy()[order]
            for budget in BUDGETS:
                selected = ranked[:budget]
                for category in CLASSES:
                    found = int(np.sum(selected == category))
                    total = int(counts[category])
                    expectation, low, high = random_ref[(category, budget)]
                    rows.append({"model": model_name, "direction": direction,
                        "rank_budget": budget, "queue_n": n, "queue_fraction": budget/n,
                        "outcome": category, "outcome_total": total, "found": found,
                        "share_of_outcome": found/total, "share_of_selected": found/budget,
                        "random_expected": budget*total/n, "random_simulation_mean": expectation,
                        "random_95_low": low, "random_95_high": high})
    result = pd.DataFrame(rows)
    result.to_csv(OUT / "Table_exploratory_2020_2026_bidirectional_queue.tsv", sep="\t", index=False)
    (OUT / "exploratory_2020_2026_bidirectional_manifest.json").write_text(json.dumps({
        "status": "exploratory; post-baseline predictors; selective later ClinVar classifications",
        "source_model_manifest": "main_cardioqueue/analysis/earlier_window_exploratory_manifest.json",
        "model_sha256": {suffix: digest(LOCAL / f"2020_2026_{suffix}.cbm") for suffix in ("226", "210")},
        "random_seed": SEED, "random_replicates": REPS,
        "random_method": "Hypergeometric draws, equivalent to uniformly random record ordering at each fixed budget",
        "queue_rows": n, "observed_2026_outcome_counts": {k: int(counts[k]) for k in CLASSES},
        "ranking": "High score for P/LP; low score for B/LB; still-VUS and other outcomes tabulated at both ends, not predicted outcomes"
    }, indent=2) + "\n")
    print(result[result.outcome.isin(["later_plp", "later_blb", "still_vus"])].to_string(index=False))


if __name__ == "__main__":
    main()
