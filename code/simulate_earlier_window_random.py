#!/usr/bin/env python3
"""Random-order reference for the exploratory earlier-window queues."""

from pathlib import Path
import json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "main_cardioqueue/analysis/earlier_window_exploratory_results.tsv"
OUT = ROOT / "main_cardioqueue/analysis/earlier_window_random_simulation.tsv"
SEED = 20261114
REPS = 100_000


def main():
    source = pd.read_csv(SOURCE, sep="\t")
    rng = np.random.default_rng(SEED)
    records = []
    for window, group in source.groupby("window", sort=True):
        n, targets = int(group.queue_n.iloc[0]), int(group.later_plp.iloc[0])
        budgets = sorted(int(x) for x in group.rank_budget if str(x).isdigit())
        random_counts = np.zeros((REPS, len(budgets)), dtype=np.int16)
        for i in range(REPS):
            positions = np.sort(rng.choice(n, targets, replace=False)) + 1
            random_counts[i] = np.searchsorted(positions, budgets, side="right")
        for _, row in group[group.rank_budget.astype(str).str.isdigit()].iterrows():
            budget = int(row.rank_budget)
            reference = random_counts[:, budgets.index(budget)]
            observed = int(row.found)
            records.append({"window": window, "model": row.model, "queue_n": n,
                "later_plp": targets, "rank_budget": budget, "found": observed,
                "random_mean": float(reference.mean()),
                "random_95_low": float(np.quantile(reference, .025)),
                "random_95_high": float(np.quantile(reference, .975)),
                "fraction_random_at_least_observed": float(np.mean(reference >= observed))})
    pd.DataFrame(records).to_csv(OUT, sep="\t", index=False)
    print(pd.DataFrame(records).to_string(index=False))


if __name__ == "__main__":
    main()
