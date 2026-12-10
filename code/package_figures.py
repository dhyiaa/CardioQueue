#!/usr/bin/env python3
"""Assemble the current eight main and twenty-one supplementary figure PDFs."""
from pathlib import Path
import pymupdf as fitz

ROOT = Path(__file__).resolve().parents[1]
FOLDER = ROOT / "figures"
NAMES = [
    ("Figure 1: three study pathways", "Figure_1_updated_study_design.pdf"),
    ("Figure 2: cohort composition", "Figure_2_cohort_composition.pdf"),
    ("Figure 3: gene counts", "Figure_3_gene_counts.pdf"),
    ("Figure 4: retrospective bidirectional recovery", "Figure_4_2020_bidirectional_recovery.pdf"),
    ("Figure 5: complete selected-list outcome composition", "Figure_5_2020_outcome_composition.pdf"),
    ("Figure 6: resolved-VUS binary test", "Figure_6_2020_resolved_vus_test.pdf"),
    ("Figure 7: classified benchmark", "Figure_7_benchmark.pdf"),
    ("Figure 8: percentage-budget historical comparisons", "Figure_8_percentage_window_comparisons.pdf"),
    ("Figure S1: matched ablation", "Figure_S1_matched_ablation.pdf"),
    ("Figure S2: feature contributions", "Figure_S2_feature_contributions.pdf"),
    ("Figure S3: frozen 2024 historical queue", "Figure_S3_2024_historical_queue.pdf"),
    ("Figure S4: exploratory yield changes", "Figure_S4_2020_yield_changes.pdf"),
    ("Figure S5: detailed matched historical recovery", "Figure_S5_2020_matched_recovery.pdf"),
    ("Figure S6: matched resolved-VUS test", "Figure_S6_2020_matched_resolved_test.pdf"),
    ("Figure S7: additional historical windows", "Figure_S7_historical_windows.pdf"),
    ("Figure S8: resolved-VUS cutoff optimization", "Figure_S8_resolved_threshold_optimization.pdf"),
    ("Figure S9: restricted-input sensitivity", "Figure_S9_restricted_input_sensitivity.pdf"),
    ("Figure S10: subgroup comparison uncertainty", "Figure_S10_subgroup_comparisons.pdf"),
    ("Figure S11: conditional within-group enrichment", "Figure_S11_conditional_nulls.pdf"),
    ("Figure S12: supporting original2024 comparator curves", "Figure_S12_2024_comparator_curves.pdf"),
    ("Figure S13: gene, residue and identifier leakage sensitivity", "Figure_S13_leakage_sensitivity.pdf"),
    ("Figure S14: resolution selection and composition", "Figure_S14_resolution_composition.pdf"),
    ("Figure S15: headline uncertainty", "Figure_S15_headline_uncertainty.pdf"),
    ("Figure S16: eligibility flow", "Figure_S16_2020_eligibility_flow.pdf"),
    ("Figure S17: historical gene errors", "Figure_S17_historical_gene_errors.pdf"),
    ("Figure S18: benchmark gene errors", "Figure_S18_benchmark_gene_errors.pdf"),
    ("Figure S19: consequence errors", "Figure_S19_consequence_errors.pdf"),
    ("Figure S20: cross-fitted calibration", "Figure_S20_crossfit_calibration.pdf"),
    ("Figure S21: observed queue precision", "Figure_S21_queue_observed_precision.pdf"),
]

combined = fitz.open()
toc = []
for title, name in NAMES:
    src = fitz.open(FOLDER / name)
    assert len(src) == 1, name
    toc.append([1, title, len(combined) + 1])
    combined.insert_pdf(src)
    src.close()
combined.set_toc(toc)
output = FOLDER / "ALL_FIGURES.pdf"
combined.save(output, garbage=4, deflate=True)
assert len(combined) == len(NAMES)
print(output)
