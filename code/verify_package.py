#!/usr/bin/env python3
"""Check aggregate tables, manuscript links, and combined figure package."""
import csv
import re
import hashlib
from pathlib import Path
from urllib.parse import unquote

from package_config import SUPPLEMENTARY_TABLES, MAIN_FIGURES, SUPPLEMENTARY_FIGURES, PACKAGE_RECORDS
import pymupdf

ROOT = Path(__file__).resolve().parents[1]


def rows(name):
    with (ROOT / "tables" / name).open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


groups = rows("Table_1_input_categories.tsv")
assert rows("Table_S7_input_categories.tsv") == groups
assert sum(int(x["fields"]) for x in groups) == 226
assert abs(sum(float(x["catboost_importance"]) for x in groups) - 100) < 1e-8
assert abs(sum(float(x["shap_share_pct"]) for x in groups) - 100) < 1e-8
assert len(rows("Table_S1_exact_feature_contributions.tsv")) == 226
coverage = rows("Table_S6_alpha_genome_coverage.tsv")
assert [(x["complete_six_output_records"], x["total_records"]) for x in coverage] == [("31020", "35796"), ("238", "775")]
coverage_strata = rows("Table_S10_alpha_genome_coverage_strata.tsv")
assert sum(int(x["n"]) for x in coverage_strata) == 775
assert sum(int(x["plp"]) for x in coverage_strata) == 436
assert sum(int(x["blb"]) for x in coverage_strata) == 339
assert sorted(int(x["n"]) for x in coverage_strata) == [238, 537]
coverage_sources = rows("Table_S11_alpha_genome_coverage_source_mix.tsv")
assert sum(int(x["total"]) for x in coverage_sources) == 843
assert all(int(x["all_six_outputs"]) + int(x["no_outputs"]) == int(x["total"]) for x in coverage_sources)
with (ROOT / "analysis" / "exploratory_model_inventory.tsv").open(newline="") as stream:
    assert len(list(csv.DictReader(stream, delimiter="\t"))) == 22

benchmark = rows("Table_2_benchmark_and_ablation.tsv")
assert len(benchmark) == 2
assert rows("Table_S8_matched_ablation.tsv") == benchmark
main, comparator = benchmark
assert int(main["n"]) == 775 and int(main["plp"]) == 436
assert (int(main["tp"]), int(main["fn"]), int(main["tn"]), int(main["fp"])) == (427, 9, 309, 30)
assert round(float(main["auroc"]) - float(comparator["auroc"]), 6) == 0.006235
assert int(main["plp_first_155"]) == 155 and int(main["reviews_to_80pct_plp"]) == 352
source_table = rows("Table_1_source_memberships.tsv")
assert len(source_table) == 6
assert (source_table[0]["n"], source_table[0]["plp"], source_table[0]["blb"]) == ("775", "436", "339")
assert sum(int(x["n"]) for x in source_table[1:]) == 843
consequences = rows("Table_S9_benchmark_consequence_inventory.tsv")
assert sum(int(x["alleles"]) for x in consequences) == 775
assert next(x for x in consequences if x["vep_worst_consequence"] == "missense_variant")["alleles"] == "546"

queue = rows("Table_3_historical_vus_queue.tsv")
def at(model, budget):
    return next(x for x in queue if x["model"] == model and x["rank_budget"] == str(budget))

assert int(at("CardioQueue 226", 500)["later_plp_found"]) == 22
assert int(at("Matched no-AlphaGenome 210", 500)["later_plp_found"]) == 24
assert int(at("CardioQueue 226", 5000)["later_plp_found"]) == 95
assert int(at("Matched no-AlphaGenome 210", 5000)["later_plp_found"]) == 89

bidirectional = rows("Table_S14_2020_bidirectional_queue.tsv")
def historical(model, direction, budget, outcome):
    return next(x for x in bidirectional if x["model"] == model and x["direction"] == direction
                and x["rank_budget"] == str(budget) and x["outcome"] == outcome)
assert len(bidirectional) == 80
assert int(historical("CardioQueue 226", "high_score", 500, "later_plp")["found"]) == 62
assert int(historical("Matched no-AlphaGenome 210", "high_score", 500, "later_plp")["found"]) == 66
assert int(historical("CardioQueue 226", "low_score", 500, "later_blb")["found"]) == 177
assert int(historical("Matched no-AlphaGenome 210", "low_score", 500, "later_blb")["found"]) == 183
assert int(historical("CardioQueue 226", "high_score", 500, "still_vus")["found"]) == 436
assert int(historical("CardioQueue 226", "low_score", 500, "still_vus")["found"]) == 323
for key in {(x["model"], x["direction"], x["rank_budget"]) for x in bidirectional}:
    assert sum(int(x["found"]) for x in bidirectional if (x["model"], x["direction"], x["rank_budget"]) == key) == int(key[2])
assert len(rows("Table_S15_historical_windows.tsv")) == 48
assert len(rows("Table_S16_historical_random_simulation.tsv")) == 40
resolved = rows("Table_S17_resolved_vus_binary_test.tsv")
assert len(resolved) == 2
assert tuple(int(resolved[0][k]) for k in ("tp", "fn", "fp", "tn")) == (168, 2, 32, 247)
assert tuple(int(resolved[1][k]) for k in ("tp", "fn", "fp", "tn")) == (167, 3, 27, 252)
assert all(int(r["tp"])+int(r["fn"])==170 and int(r["tn"])+int(r["fp"])==279 for r in resolved)
composition = rows("Table_S18_detailed_queue_composition.tsv")
assert len(composition) == 1232
from collections import defaultdict
totals = defaultdict(int)
for r in composition:
    totals[(r["method"],r["direction"],int(r["budget"]))] += int(r["found"])
assert all(value == key[2] for key,value in totals.items())
segments = rows("Table_S19_yield_change_segments.tsv")
assert sum(int(r["found"]) for r in segments if r["target"]=="later_plp") == 170
assert sum(int(r["found"]) for r in segments if r["target"]=="later_blb") == 279
assert len(rows("Table_S20_yield_change_model_selection.tsv")) == 12
assert len(rows("Table_S21_detailed_target_recovery.tsv")) == 462
optimized = rows("Table_S22_resolved_threshold_operating_points.tsv")
assert len(optimized) == 8
for r in optimized:
    assert int(float(r['tp']))+int(float(r['fn']))==170
    assert int(float(r['fp']))+int(float(r['tn']))==279
    assert abs((float(r['sensitivity'])+float(r['specificity']))/2-float(r['balanced_accuracy'])) < 1e-10
for method in ('CardioQueue 226','No-AlphaGenome 210'):
    opt=next(r for r in optimized if r['method']==method and r['criterion'].startswith('Maximum balanced'))
    sweep=[r for r in rows('Table_S23_resolved_threshold_sweep.tsv') if r['method']==method]
    assert float(opt['balanced_accuracy']) >= max(float(r['balanced_accuracy']) for r in sweep)-1e-12
assert len(rows('Table_S24_resolved_threshold_selection_folds.tsv'))==10
assert len(rows('Table_S25_resolved_threshold_crossfit.tsv'))==2
for r in rows('Table_S25_resolved_threshold_crossfit.tsv'):
    fold_rows=[f for f in rows('Table_S24_resolved_threshold_selection_folds.tsv') if f['method']==r['method']]
    assert sum(int(f['n']) for f in fold_rows)==449
    for key in ('tp','fn','fp','tn'):
        assert sum(int(f[key]) for f in fold_rows)==int(r[key])
restricted_audit=rows('Table_S26_restricted_input_audit.tsv')
assert len(restricted_audit)==226
assert sum(r['action']=='retain' for r in restricted_audit)==42
assert all('hgv' not in r['feature'].lower() for r in restricted_audit if r['action']=='retain')
restricted=rows('Table_S27_restricted_input_queue_recovery.tsv')
assert len(restricted)==80
for target,direction,count in [('later_plp','high',53),('later_blb','low',145)]:
    r=next(r for r in restricted if r['model']=='Restricted 42' and r['direction']==direction and r['outcome']==target and r['budget']=='500')
    assert int(r['found'])==count
assert len(rows('Table_S28_restricted_input_paired_differences.tsv'))==2
restricted_binary=rows('Table_S29_restricted_input_resolved_test.tsv')
assert tuple(int(restricted_binary[1][k]) for k in ('tp','fn','fp','tn'))==(165,5,39,240)

sides=rows('Table_S30_full_queue_score_sides.tsv')
assert len(sides)==32
main_sides=[r for r in sides if r['model']=='CardioQueue 226' and r['operating_point']=='existing_0.5']
for side,total,counts in [('score_at_or_above_cutoff',6283,[168,32,5897,186]),('score_below_cutoff',1416,[2,247,1037,130])]:
    group=[r for r in main_sides if r['score_side']==side]
    assert [int(r['count']) for r in group]==counts
    assert all(int(r['side_n'])==total for r in group) and sum(counts)==total
    assert abs(sum(float(r['fraction_of_score_side']) for r in group)-1)<1e-12
assert sum(int(r['count']) for r in main_sides)==7699

# Preserve mixed comparator findings and the complete workload denominators.
comparisons = rows("Table_5_original_budget_comparisons.tsv")
assert len(comparisons) == 2 and all(r['cohort'] == 'historical_2020' for r in comparisons)
assert all(float(r['P_cq']) == 166 and float(r['B_cq']) == 275 for r in comparisons)
long_results = rows('Table_S43_long_budget_intervals.tsv')
original_cf = next(r for r in long_results if r['cohort'] == 'historical_2024_original' and r['comparator'] == 'logistic_consequence_frequency' and r['target'] == 'P' and r['endpoint'] == 'count')
assert float(original_cf['cq']) == 95 and float(original_cf['difference']) > 0
assert float(original_cf['ci95_low']) < 0 < float(original_cf['ci95_high'])
# Original small-budget comparisons remain available without selective deletion.
original_points = rows("Table_S32_comparator_metrics.tsv")
assert any(r["cohort"] == "historical_2024_original" and r["method"] == "CardioQueue" and r["endpoint"] == "P_found" and r["budget"] == "500.0" and float(r["estimate"]) == 22 for r in original_points)
nulls = rows("Table_S39_conditional_nulls.tsv")
assert len(nulls) == 8
assert all(int(r["permutations"]) == 5000 and abs(float(r["holm_p_8_tests"]) - 8/5001) < 1e-12 for r in nulls)
assert all(float(r["observed"]) > float(r["null95_high"]) for r in nulls)
subgroups = rows("Table_S38_subgroup_uncertainty.tsv")
missense = next(r for r in subgroups if r["stratum"] == "missense_SNV" and r["comparator"] == "logistic_gene_consequence_frequency" and r["endpoint"] == "P_found")
assert float(missense["ci95_low"]) < 0 < float(missense["ci95_high"])
curves = rows("Table_S42_complete_comparator_curves.tsv")
assert len(curves) == 12012
for cohort, n, totals in [("historical_2020", 7699, {"P": 170, "B": 279}), ("historical_2024_original", 25481, {"P": 146, "B": 309})]:
    for method in ("CardioQueue", "logistic_consequence_frequency", "logistic_gene_consequence_frequency"):
        for target, total in totals.items():
            group = [r for r in curves if (r["cohort"], r["method"], r["target"]) == (cohort, method, target)]
            assert len(group) == 1001 and all(int(r["n"]) == n and int(r["target_total"]) == total for r in group)
            assert float(group[0]["recovery"]) == 0 and abs(float(group[-1]["recovery"]) - 1) < 1e-12
            assert all(float(a["recovery"]) <= float(b["recovery"]) + 1e-12 for a, b in zip(group, group[1:]))

# New subgroup partitions exhaust their cohorts and do not invent sparse AUCs.
broad = rows("Table_S44_subgroup_metrics.tsv")
for cohort, n, p, b in [("historical_2020", 7699, 170, 279), ("historical_2024_original", 25481, 146, 309), ("benchmark", 775, 436, 339)]:
    for partition in ("broad", "consequence_family", "sequence_change"):
        group = [r for r in broad if r["cohort"] == cohort and r["partition"] == partition and r["method"] == "CardioQueue" and r["target"] == "P"]
        assert sum(int(r["n"]) for r in group) == n
        assert sum(int(r["plp"]) for r in group) == p and sum(int(r["blb"]) for r in group) == b
        assert all(not r["resolved_auroc"] for r in group if min(int(r["plp"]), int(r["blb"])) == 0)
        if cohort != "benchmark":
            assert abs(sum(float(r["cq_global5000_contribution"]) for r in group) - (166 if cohort == "historical_2020" else 95)) < 1e-9
assert len(rows("Table_S45_subgroup_intervals.tsv")) == 48
for r in rows("Table_S43_long_budget_intervals.tsv"):
    if r["target"] == "P" and r["endpoint"] == "recovery":
        assert float(r["joint95_low"]) <= 0 <= float(r["joint95_high"])
genes = rows("Table_S46_gene_metrics.tsv")
for cohort, n in [("historical_2020", 52), ("historical_2024_original", 53), ("benchmark", 40)]:
    assert len([r for r in genes if r["cohort"] == cohort and r["method"] == "CardioQueue"]) == n

families = rows('Table_S50_simultaneous_families.tsv')
assert len(families) == 18
auc_family = [r for r in families if r['family'] == 'AUROC_two']
assert len(auc_family) == 2 and all(float(r['joint95_low']) > 0 for r in auc_family)
record80 = next(r for r in families if r['comparator'] == 'logistic_gene_consequence_frequency' and r['target'] == 'P' and r['endpoint'] == 'records_to_80pct')
assert float(record80['ci95_high']) < 0 < float(record80['joint95_high'])
assert rows('Table_S49_interval_inventory.tsv')

for name in ("MS.md", "SI.md", "README.md"):
    text = (ROOT / name).read_text()
    for target in re.findall(r"\]\(([^)]+)\)", text):
        if target.startswith(("http://", "https://")):
            continue
        assert (ROOT / unquote(target)).exists(), (name, target)
    for target in re.findall(r"`((?:tables|figures|analysis)/[^`]+)`", text):
        assert (ROOT / target).exists(), (name, target)

for name in ("MS.md", "SI.md"):
    text = (ROOT / name).read_text()
    for number in set(re.findall(r"(?:Supplementary )?Table S(\d+)", text)):
        assert list((ROOT / "tables").glob(f"Table_S{number}_*.tsv")), (name, number)

ms = (ROOT / "MS.md").read_text()
assert all(x in ms for x in ("Dheyaa Al-Najafi", "Arvin Zaker", "Zachary Laksman"))
assert ms.count("**Table 1.") == ms.count("**Table 2.") == ms.count("**Table 3.") == 1
assert ms.count("**Table 4.") == 1
assert ms.count("**Table 5.") == 1
assert all(x in ms for x in ("168/170", "247/279", "0.9906"))
assert not any(x in ms for x in ("Consequence + frequency", "Oldest evaluated first", "zone_matrices"))
abstract=ms[ms.index("## Abstract"):ms.index("## Keywords")]
assert len(abstract.split()) <= 350
assert "**CardioQueue** denotes the selected 226-input model definition" in (ROOT/'SI.md').read_text()
assert "166/170" in ms and "95/146" in (ROOT / "SI.md").read_text()
assert "0.8617" in ms and "0.5" in ms
expected_main_figures=['Figure_1_updated_study_design','Figure_2_cohort_composition','Figure_3_gene_counts',
                      'Figure_4_2020_bidirectional_recovery','Figure_5_2020_outcome_composition',
                      'Figure_6_2020_resolved_vus_test','Figure_7_benchmark','Figure_8_percentage_window_comparisons']
main_figures=re.findall(r'!\[[^\]]+\]\(figures/([^\)]+)\.png\)',ms)
assert main_figures==expected_main_figures
for n in range(1,SUPPLEMENTARY_TABLES+1):
    assert f'**Table S{n}.' in (ROOT/'SI.md').read_text()
with (ROOT/'analysis/CURRENT_PACKAGE_MANIFEST.tsv').open(newline='') as stream:
    package=list(csv.DictReader(stream,delimiter='\t'))
assert len(package)==PACKAGE_RECORDS
assert sum(r['kind']=='supplementary_table' for r in package)==SUPPLEMENTARY_TABLES
for r in package:
    assert hashlib.sha256((ROOT/r['path']).read_bytes()).hexdigest()==r['sha256'],r['path']
for bad in ("changepoint_binary_metrics", "changepoint_zone_matrices", "changepoint_three_status"):
    assert bad not in ms and bad not in (ROOT / "SI.md").read_text()
assert all(x in ms for x in ("62/170", "177/279", "6,934/7,699"))
assert "retains gene and transcript identifiers" in (ROOT / "SI.md").read_text()

doc = pymupdf.open(ROOT / "figures" / "ALL_FIGURES.pdf")
assert len(doc) == MAIN_FIGURES+SUPPLEMENTARY_FIGURES and len(doc.get_toc()) == MAIN_FIGURES+SUPPLEMENTARY_FIGURES
assert all(page.rect.width > 0 and page.rect.height > 0 for page in doc)
print("Restricted-input sensitivity, threshold optimization, resolved-label test, composition denominators, abstract, and current figure PDF verified")
