#!/usr/bin/env python3
"""Monte Carlo random-order reference for the frozen 2024-to-2026 VUS queue."""

from pathlib import Path
import json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "data_and_results/alphagenome branch/predictions/category_ablation_v1/predictions_temporal.tsv"
DEST = ROOT / "main_cardioqueue/analysis"
SEED = 20261114
REPS = 100_000
BUDGETS = (100, 500, 1_000, 2_500, 5_000, 10_000)


def main():
    frame = pd.read_csv(SOURCE, sep="\t", usecols=[
        "variant_id", "outcome", "score_c4_plus_context_with_ag",
        "score_c4_plus_context_without_ag"])
    assert frame.variant_id.is_unique
    y = frame.outcome.eq("later_pathogenic").to_numpy()
    n, targets = len(y), int(y.sum())
    assert (n, targets) == (25_481, 146)
    rng = np.random.default_rng(SEED)
    random_counts = np.zeros((REPS, len(BUDGETS)), dtype=np.int16)
    random_to_80 = np.zeros(REPS, dtype=np.int32)
    required = int(np.ceil(0.8 * targets))
    for i in range(REPS):
        positions = np.sort(rng.choice(n, targets, replace=False)) + 1
        random_counts[i] = np.searchsorted(positions, BUDGETS, side="right")
        random_to_80[i] = positions[required - 1]
    records = []
    for label, column in [
        ("CardioQueue 226", "score_c4_plus_context_with_ag"),
        ("Matched no-AlphaGenome 210", "score_c4_plus_context_without_ag")]:
        ordered = frame.sort_values([column, "variant_id"], ascending=[False, True], kind="mergesort")
        cumulative = ordered.outcome.eq("later_pathogenic").to_numpy().cumsum()
        for j, budget in enumerate(BUDGETS):
            reference = random_counts[:, j]
            observed = int(cumulative[budget - 1])
            records.append({"model": label, "rank_budget": budget, "observed_later_plp": observed,
                            "random_mean": float(reference.mean()), "random_median": float(np.median(reference)),
                            "random_95_low": float(np.quantile(reference, .025)),
                            "random_95_high": float(np.quantile(reference, .975)),
                            "random_fraction_at_least_observed": float(np.mean(reference >= observed)),
                            "observed_over_random_mean": float(observed / reference.mean())})
        rank80 = int(np.flatnonzero(cumulative >= required)[0] + 1)
        records.append({"model": label, "rank_budget": "to_80pct", "observed_later_plp": required,
                        "observed_rank": rank80, "random_mean": float(random_to_80.mean()),
                        "random_median": float(np.median(random_to_80)),
                        "random_95_low": float(np.quantile(random_to_80, .025)),
                        "random_95_high": float(np.quantile(random_to_80, .975)),
                        "random_fraction_at_least_observed": float(np.mean(random_to_80 <= rank80))})
    DEST.mkdir(exist_ok=True)
    pd.DataFrame(records).to_csv(DEST / "random_vus_queue_simulation.tsv", sep="\t", index=False)
    (DEST / "random_vus_queue_simulation_manifest.json").write_text(json.dumps({
        "source": str(SOURCE.relative_to(ROOT)), "seed": SEED, "replicates": REPS,
        "queue_rows": n, "later_plp": targets,
        "method": "Draw 146 target positions without replacement among all 25,481 queue positions per replicate; identical random reference for both models."
    }, indent=2) + "\n")
    print(pd.DataFrame(records).to_string(index=False))


if __name__ == "__main__":
    main()
