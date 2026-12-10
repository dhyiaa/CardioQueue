#!/usr/bin/env python3
"""Exploratory label-temporal refits for earlier ClinVar windows.

Uses the existing annotated matrix, so annotations are not historically frozen.
"""

from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from catboost import CatBoostClassifier, Pool
from sklearn.model_selection import train_test_split

ROOT = Path(__file__).resolve().parents[2]
TABLE = ROOT / "data_and_results/datasets/modeling/ready/modeling_table_temporal_clinvar_2024.tsv"
LABELS = ROOT / "data_and_results/alphagenome branch/data/earlier_window_labels.tsv"
AG = ROOT / "data_and_results/alphagenome branch/data/alphagenome_features.tsv"
SCHEMA = ROOT / "main_cardioqueue/analysis/feature_schema.json"
OUT = ROOT / "main_cardioqueue/analysis"
LOCAL = ROOT / "data_and_results/alphagenome branch/data/earlier_window_models"
BUDGETS = (100, 500, 1000, 2500, 5000)
SEED = 20260702


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    schema = json.loads(SCHEMA.read_text())
    features = schema["features"]
    nonag = [c for c in features if not c.startswith("ag_")]
    agcols = [c for c in features if c.startswith("ag_")]
    needed = set(nonag) | {"variant_id", "primary_gene", "primary_model_inclusion", "clinvar_current_class"}
    table = pd.read_csv(TABLE, sep="\t", usecols=lambda c: c in needed, low_memory=False)
    assert table.variant_id.is_unique
    label = pd.read_csv(LABELS, sep="\t")
    table = table.merge(label, on="variant_id", validate="one_to_one")
    table["class_2026"] = table.clinvar_current_class
    extras = pd.read_csv(AG, sep="\t", usecols=["variant_id", "primary_gene"] + agcols)
    table = table.merge(extras, on=["variant_id", "primary_gene"], how="left", validate="one_to_one")
    for col in agcols:
        if col.startswith("ag_available_"):
            table[col] = table[col].fillna(0).astype(int)
    for col in schema["categorical_features"]:
        table[col] = table[col].astype("string").fillna("__MISSING__").astype(str)
    for col in schema["numeric_features"]:
        table[col] = pd.to_numeric(table[col], errors="coerce")
    assert table[features].columns.tolist() == features
    rows = []
    model_info = []
    LOCAL.mkdir(parents=True, exist_ok=True)
    for start, end in ((2020, 2022), (2022, 2024), (2024, 2026), (2020, 2026)):
        binary = table.primary_model_inclusion.eq("include") & table[f"class_{start}"].isin(["Benign", "Pathogenic"])
        queue = table.primary_model_inclusion.eq("include") & table[f"class_{start}"].eq("VUS")
        assert not (binary & queue).any()
        y = table.loc[binary, f"class_{start}"].eq("Pathogenic").astype(int)
        train, val = train_test_split(table.index[binary], test_size=.15, random_state=SEED, stratify=y)
        target = table.loc[queue, f"class_{end}"].eq("Pathogenic").to_numpy()
        assert target.sum() > 0
        for name, cols in (("CardioQueue 226", features), ("Matched no-AlphaGenome 210", nonag)):
            print(f"Fitting {start}-{end} {name}: {len(train)} train, {len(val)} validation, {queue.sum()} VUS", flush=True)
            cat = [c for c in schema["categorical_features"] if c in cols]
            key = f"{start}_{end}_{'226' if len(cols) == 226 else '210'}"
            path = LOCAL / f"{key}.cbm"
            if path.exists():
                model = CatBoostClassifier()
                model.load_model(path)
            else:
                model = CatBoostClassifier(iterations=1500, learning_rate=.035, depth=6, l2_leaf_reg=6,
                    loss_function="Logloss", eval_metric="PRAUC", random_seed=SEED,
                    od_type="Iter", od_wait=80, thread_count=4, allow_writing_files=False, verbose=False)
                model.fit(Pool(table.loc[train, cols], y.loc[train], cat_features=cat),
                          eval_set=Pool(table.loc[val, cols], y.loc[val], cat_features=cat), use_best_model=True)
                model.save_model(path)
            score = model.predict_proba(Pool(table.loc[queue, cols], cat_features=cat))[:, 1]
            tie = np.random.default_rng(42).random(len(score))
            order = np.lexsort((tie, -score))
            cumulative = np.cumsum(target[order])
            for budget in BUDGETS:
                if budget <= len(score):
                    found = int(cumulative[budget - 1])
                    rows.append({"window": f"{start}-{end}", "model": name, "queue_n": len(score),
                        "later_plp": int(target.sum()), "rank_budget": budget, "found": found,
                        "random_expected": budget * float(target.mean()),
                        "enrichment_over_random_expectation": found / (budget * float(target.mean()))})
            required = int(np.ceil(.8 * target.sum()))
            rows.append({"window": f"{start}-{end}", "model": name, "queue_n": len(score),
                "later_plp": int(target.sum()), "rank_budget": "to_80pct", "found": required,
                "observed_rank": int(np.flatnonzero(cumulative >= required)[0] + 1)})
            model_info.append({"window": f"{start}-{end}", "model": name, "train_n": len(train),
                "validation_n": len(val), "best_iteration": model.get_best_iteration(),
                "model_sha256": digest(path)})
    pd.DataFrame(rows).to_csv(OUT / "earlier_window_exploratory_results.tsv", sep="\t", index=False)
    (OUT / "earlier_window_exploratory_manifest.json").write_text(json.dumps({
        "status": "exploratory; post-baseline annotations and 2026-derived matrix; 2024-2026 refitted with equal weights for cross-window comparability and distinct from the manuscript's weighted historical fit",
        "inputs": {str(p.relative_to(ROOT)): digest(p) for p in (TABLE, LABELS, AG, SCHEMA)},
        "seed": SEED, "fit": "CatBoost depth 6; learning_rate .035; l2 6; max 1500; PRAUC validation early stop 80; equal training weights",
        "models": model_info}, indent=2) + "\n")
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main()
