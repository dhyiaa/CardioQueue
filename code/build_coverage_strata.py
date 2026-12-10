#!/usr/bin/env python3
"""Summarize 226-input benchmark performance by AlphaGenome output coverage.

Only aggregate tables are written. Source memberships overlap by design.
"""
from pathlib import Path
import pandas as pd
from sklearn.metrics import roc_auc_score

root = Path(__file__).resolve().parents[2]
source = root / "data_and_results/alphagenome branch/predictions/category_ablation_v1/predictions_ordinary.tsv"
target_dir = root / "main_cardioqueue/tables"
frame = pd.read_csv(source, sep="\t")
assert len(frame) == 775 and frame.ag_complete.sum() == 238
assert frame.outcome.eq("later_pathogenic").sum() == 436

strata = []
for complete, group in frame.groupby("ag_complete", sort=False):
    y = group.outcome.eq("later_pathogenic")
    score = group.score_c4_plus_context_with_ag
    tp = int(((score >= .5) & y).sum())
    tn = int(((score < .5) & ~y).sum())
    strata.append({
        "coverage": "All six outputs" if complete else "No AlphaGenome outputs",
        "n": len(group), "plp": int(y.sum()), "blb": int((~y).sum()),
        "auroc": roc_auc_score(y, score), "tp": tp, "tn": tn,
        "sensitivity": tp / int(y.sum()),
        "specificity": tn / int((~y).sum()),
    })
pd.DataFrame(strata).to_csv(target_dir / "Table_S10_alpha_genome_coverage_strata.tsv", sep="\t", index=False)

sources = {
    "legacy_hiro": "HiRO",
    "legacy_emerge": "eMERGE-III",
    "legacy_cardioboost": "CardioBoost source",
    "SHaRe_HCM_2026Q1": "SHaRe HCM",
    "Fernandez_Falgueras_PLOS_2024": "Fernandez-Falgueras cohort",
}
memberships = frame.eligible_external_sources.fillna("").str.split(";")
mix = []
for key, label in sources.items():
    eligible = memberships.map(lambda values: key in values)
    mix.append({"source_membership": label,
                "all_six_outputs": int((eligible & frame.ag_complete).sum()),
                "no_outputs": int((eligible & ~frame.ag_complete).sum()),
                "total": int(eligible.sum())})
mix = pd.DataFrame(mix)
assert mix.total.tolist() == [69, 176, 173, 337, 88]
assert mix.total.sum() == 843
mix.to_csv(target_dir / "Table_S11_alpha_genome_coverage_source_mix.tsv", sep="\t", index=False)
print("Wrote aggregate AlphaGenome coverage-stratified benchmark tables S10–S11")
