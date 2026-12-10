#!/usr/bin/env python3
"""Evaluate a fixed consequence/frequency rule on the later-annotated 2020 VUS list."""

import collections
import csv
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
LABELS = ROOT / "data_and_results/alphagenome branch/data/earlier_window_labels.tsv"
MATRIX = ROOT / "data_and_results/datasets/modeling/ready/modeling_table_temporal_clinvar_2024.tsv"
OUT = ROOT / "main_cardioqueue/analysis"
BUDGETS = (100, 500, 1000, 2500, 5000)
HIGH = {"frameshift_variant", "stop_gained", "splice_donor_variant",
        "splice_acceptor_variant", "start_lost", "stop_lost"}
MODERATE = {"missense_variant", "inframe_deletion", "inframe_insertion",
            "protein_altering_variant"}
LOW = {"synonymous_variant", "splice_region_variant"}


def severity(term):
    return 3 if term in HIGH else 2 if term in MODERATE else 1 if term in LOW else 0


def main():
    with LABELS.open(newline="") as stream:
        baseline_vus = {r["variant_id"] for r in csv.DictReader(stream, delimiter="\t")
                        if r["class_2020"] == "VUS"}
    queue = []
    with MATRIX.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["variant_id"] not in baseline_vus or row["primary_model_inclusion"] != "include":
                continue
            raw_af = row["dbnsfp_gnomAD4.1_joint_AF"]
            af = float(raw_af) if raw_af not in ("", ".", "NA", "nan") else None
            outcome = row["clinvar_current_class"]
            queue.append({"variant_id": row["variant_id"], "severity": severity(row["vep_worst_consequence"]),
                          "af": af, "outcome": outcome if outcome in ("Pathogenic", "Benign", "VUS")
                          else "other_or_unavailable"})
    assert len(queue) == 7699, len(queue)
    totals = collections.Counter(row["outcome"] for row in queue)
    records = []
    # Missing AF has no biological interpretation. Report both extreme placements.
    for missing_policy, missing_value in (("missing_as_rare", -1.0),
                                          ("missing_as_common", float("inf"))):
        high = sorted(queue, key=lambda row: (-row["severity"],
                                              missing_value if row["af"] is None else row["af"],
                                              row["variant_id"]))
        low = list(reversed(high))
        for budget in BUDGETS:
            for direction, ordered in (("high", high), ("low", low)):
                found = collections.Counter(row["outcome"] for row in ordered[:budget])
                records.append({"missing_policy": missing_policy, "direction": direction,
                                "rank_budget": budget, "queue_total": len(queue),
                                "queue_share": budget/len(queue),
                                "later_plp": found["Pathogenic"], "later_blb": found["Benign"],
                                "still_vus": found["VUS"],
                                "other_or_unavailable": found["other_or_unavailable"],
                                "random_expected_plp": budget*totals["Pathogenic"]/len(queue),
                                "random_expected_blb": budget*totals["Benign"]/len(queue)})
    with (OUT / "Table_exploratory_2020_consequence_frequency_baseline.tsv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0], delimiter="\t")
        writer.writeheader(); writer.writerows(records)
    manifest = {
        "status": "exploratory same-annotation heuristic; not time-locked to 2020 or usual care",
        "rule": "Fixed in NONRANDOM_QUEUE_COMPARATOR_REVIEW_20261114.md before first recovery calculation: VEP consequence severity descending, then gnomAD 4.1 joint AF ascending, missing AF preceding measured AF, ties by variant ID; reverse same order for benign-side view. Additional sensitivity places missing AF after all measured AF in high order.",
        "queue_total": len(queue), "outcome_totals": dict(totals),
        "gnomad_af_present": sum(row["af"] is not None for row in queue),
        "gnomad_af_missing": sum(row["af"] is None for row in queue),
        "severity_counts": dict(collections.Counter(row["severity"] for row in queue)),
        "budgets": BUDGETS,
        "limitation": "VEP and gnomAD 4.1 annotations come from the later modeling matrix; outcome and cohort selection limits of the 2020 historical extension also apply"
    }
    (OUT / "exploratory_2020_consequence_frequency_baseline_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({"coverage": (manifest["gnomad_af_present"], manifest["gnomad_af_missing"]),
                      "first_500": [r for r in records if r["rank_budget"] == 500]}, indent=2))


if __name__ == "__main__":
    main()
