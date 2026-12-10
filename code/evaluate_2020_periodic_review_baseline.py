#!/usr/bin/env python3
"""Evaluate an oldest-evaluated-first rule on the fixed 2020 VUS queue.

Uses only LastEvaluated from the January 2020 ClinVar archive to order records.
The 2024 archive supplies the same unambiguous AlleleID-to-GRCh38 bridge used by
the historical analysis. It is an operational periodic-review baseline, not an
observed clinical workflow or a time-locked CardioQueue comparison.
"""

import collections
import csv
from datetime import datetime
import gzip
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
LABELS = ROOT / "data_and_results/alphagenome branch/data/earlier_window_labels.tsv"
TABLE = ROOT / "data_and_results/datasets/modeling/ready/modeling_table_temporal_clinvar_2024.tsv"
ARCHIVE_2020 = ROOT / "data_and_results/datasets/clinvar/archive/variant_summary_2020-01.txt.gz"
ARCHIVE_2024 = ROOT / "data_and_results/datasets/clinvar/archive/variant_summary_2024-01.txt.gz"
OUT = ROOT / "main_cardioqueue/analysis"
BUDGETS = (100, 500, 1000, 2500, 5000)


def read_tsv(path):
    with path.open(newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def main():
    baseline_vus = {row["variant_id"] for row in read_tsv(LABELS)
                    if row["class_2020"] == "VUS"}
    queue = {}
    for row in read_tsv(TABLE):
        key = row["variant_id"]
        if key in baseline_vus and row["primary_model_inclusion"] == "include":
            outcome = row["clinvar_current_class"]
            queue[key] = (outcome if outcome in ("Pathogenic", "Benign", "VUS")
                          else "other_or_unavailable")
    assert len(queue) == 7699, len(queue)

    id_to_keys = collections.defaultdict(set)
    key_to_ids = collections.defaultdict(set)
    with gzip.open(ARCHIVE_2024, "rt", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["Assembly"] != "GRCh38":
                continue
            key = "-".join((row["Chromosome"], row["PositionVCF"],
                            row["ReferenceAlleleVCF"], row["AlternateAlleleVCF"]))
            if key in queue:
                allele_id = row["#AlleleID"]
                id_to_keys[allele_id].add(key)
                key_to_ids[key].add(allele_id)
    bridge = {allele_id: next(iter(keys)) for allele_id, keys in id_to_keys.items()
              if len(keys) == 1 and len(key_to_ids[next(iter(keys))]) == 1}

    dates = collections.defaultdict(set)
    with gzip.open(ARCHIVE_2020, "rt", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["Assembly"] != "GRCh38":
                continue
            key = bridge.get(row["#AlleleID"])
            if key is None:
                continue
            raw = row["LastEvaluated"]
            if raw and raw != "-":
                dates[key].add(datetime.strptime(raw, "%b %d, %Y").date())
    ambiguous = [key for key, values in dates.items() if len(values) != 1]
    assert not ambiguous, f"Inconsistent archive LastEvaluated dates: {len(ambiguous)}"
    ordered = sorted(queue, key=lambda key: (not bool(dates.get(key)),
                                             min(dates[key]) if dates.get(key) else datetime.max.date(),
                                             key))
    total = collections.Counter(queue.values())
    records = []
    for budget in BUDGETS:
        found = collections.Counter(queue[key] for key in ordered[:budget])
        records.append({"rank_budget": budget, "queue_total": len(queue),
                        "queue_share": budget / len(queue),
                        "later_plp": found["Pathogenic"],
                        "later_blb": found["Benign"],
                        "still_vus": found["VUS"],
                        "other_or_unavailable": found["other_or_unavailable"],
                        "random_expected_plp": budget * total["Pathogenic"] / len(queue),
                        "random_expected_blb": budget * total["Benign"] / len(queue)})
    with (OUT / "Table_exploratory_2020_periodic_review_baseline.tsv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0], delimiter="\t")
        writer.writeheader()
        writer.writerows(records)
    manifest = {
        "status": "exploratory operational comparator, not observed usual care",
        "rule": "Earliest January 2020 ClinVar LastEvaluated date first; missing dates last; ties by lexicographic normalized variant_id",
        "cohort": "Same 7699 eligible baseline VUS as the 2020-2026 CardioQueue historical analysis",
        "source": "January 2020 ClinVar variant_summary LastEvaluated field, bridged by unambiguous AlleleID through January 2024 GRCh38 keys",
        "archive_date_coverage": {"nonmissing": sum(bool(dates.get(key)) for key in queue),
                                  "missing": sum(not bool(dates.get(key)) for key in queue)},
        "outcome_totals": dict(total), "budgets": BUDGETS,
        "limitations": "2026 outcome ascertainment and later-derived cohort restrictions remain; no clinical workflow or prospective performance inferred"
    }
    (OUT / "exploratory_2020_periodic_review_baseline_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({"coverage": manifest["archive_date_coverage"],
                      "first_500": records[1]}, indent=2))


if __name__ == "__main__":
    main()
