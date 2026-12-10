#!/usr/bin/env python3
"""Audit feasibility of earlier January-to-January ClinVar VUS windows."""

import importlib.util
import hashlib
import json
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
BUILDER = ROOT / "data_and_results/datasets/modeling/scripts/build_temporal_clinvar_2024_cohort.py"
spec = importlib.util.spec_from_file_location("temporal_builder", BUILDER)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
TABLE = ROOT / "data_and_results/datasets/modeling/ready/modeling_table_temporal_clinvar_2024.tsv"
OUT = ROOT / "main_cardioqueue/analysis/earlier_windows_feasibility.json"


def main():
    table = pd.read_csv(TABLE, sep="\t", usecols=["variant_id", "primary_model_inclusion", "clinvar_2024_class", "clinvar_current_class"], low_memory=False)
    allowed = set(table.variant_id)
    labels = {}
    for year in (2022, 2024):
        path = ROOT / f"data_and_results/datasets/clinvar/archive/variant_summary_{year}-01.txt.gz"
        release = module.read_release(path, allowed)
        labels[year] = release.set_index("variant_id").release_class
        table[f"class_{year}"] = table.variant_id.map(labels[year])
    # The January 2020 TSV predates VCF-coordinate columns. Map stable ClinVar
    # AlleleID to the exact GRCh38 key recorded in January 2024, retaining only
    # unambiguous one-to-one mappings into the existing modeling matrix.
    cols = ["#AlleleID", "Assembly", "Chromosome", "PositionVCF",
            "ReferenceAlleleVCF", "AlternateAlleleVCF"]
    parts = []
    path24 = ROOT / "data_and_results/datasets/clinvar/archive/variant_summary_2024-01.txt.gz"
    for chunk in pd.read_csv(path24, sep="\t", usecols=cols, chunksize=250_000, low_memory=False):
        chunk = chunk[chunk.Assembly.eq("GRCh38")].copy()
        pos = pd.to_numeric(chunk.PositionVCF, errors="coerce")
        chunk = chunk[pos.notna() & chunk.ReferenceAlleleVCF.notna() & chunk.AlternateAlleleVCF.notna()].copy()
        chunk["variant_id"] = (chunk.Chromosome.astype(str) + "-" + pos.loc[chunk.index].astype(int).astype(str)
            + "-" + chunk.ReferenceAlleleVCF.astype(str) + "-" + chunk.AlternateAlleleVCF.astype(str))
        parts.append(chunk.loc[chunk.variant_id.isin(allowed), ["#AlleleID", "variant_id"]])
    bridge = pd.concat(parts).drop_duplicates()
    bridge = bridge[~bridge["#AlleleID"].duplicated(keep=False)]
    bridge = bridge[~bridge.variant_id.duplicated(keep=False)]
    oldparts = []
    path20 = ROOT / "data_and_results/datasets/clinvar/archive/variant_summary_2020-01.txt.gz"
    for chunk in pd.read_csv(path20, sep="\t", usecols=["#AlleleID", "ClinicalSignificance", "Assembly"], chunksize=250_000, low_memory=False):
        chunk = chunk[chunk.Assembly.eq("GRCh38")].copy()
        chunk["class"] = chunk.ClinicalSignificance.map(module.broad_class)
        oldparts.append(chunk[["#AlleleID", "class"]])
    old = pd.concat(oldparts)
    grouped = old.groupby("#AlleleID")["class"].agg(lambda v: next(iter(set(v.dropna()))) if len(set(v.dropna())) == 1 else None)
    bridge["class"] = bridge["#AlleleID"].map(grouped)
    labels[2020] = bridge.set_index("variant_id")["class"]
    table["class_2020"] = table.variant_id.map(labels[2020])
    included = table.primary_model_inclusion.eq("include")
    report = {"scope": "Alleles present in the existing 2026-derived modeling matrix and marked primary-model include; not every allele in each historical ClinVar archive.", "windows": []}
    table["class_2026"] = table.clinvar_current_class
    for start, end in ((2020, 2022), (2022, 2024), (2020, 2026)):
        binary = included & table[f"class_{start}"].isin(["Benign", "Pathogenic"])
        queue = included & table[f"class_{start}"].eq("VUS")
        outcome = table.loc[queue, f"class_{end}"].value_counts(dropna=False)
        report["windows"].append({"start": start, "end": end, "binary_training_eligible": int(binary.sum()),
            "baseline_vus_in_matrix": int(queue.sum()), "later_pathogenic": int(outcome.get("Pathogenic", 0)),
            "later_benign": int(outcome.get("Benign", 0)), "still_vus": int(outcome.get("VUS", 0)),
            "other_or_unavailable": int(queue.sum() - outcome.get("Pathogenic", 0) - outcome.get("Benign", 0) - outcome.get("VUS", 0))})
    check = table.clinvar_2024_class.fillna("NA").eq(table.class_2024.fillna("NA"))
    report["reproduces_existing_2024_labels"] = bool(check.all())
    report["2024_disagreement_rows"] = int((~check).sum())
    report["2020_unambiguous_allele_id_bridge_rows"] = len(bridge)
    report["snapshot_sha256"] = {}
    for year in (2020, 2022, 2024):
        path = ROOT / f"data_and_results/datasets/clinvar/archive/variant_summary_{year}-01.txt.gz"
        hasher = hashlib.sha256()
        with path.open("rb") as stream:
            for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
                hasher.update(block)
        report["snapshot_sha256"][str(year)] = hasher.hexdigest()
    local_labels = ROOT / "data_and_results/alphagenome branch/data/earlier_window_labels.tsv"
    table[["variant_id", "class_2020", "class_2022", "class_2024"]].to_csv(local_labels, sep="\t", index=False)
    OUT.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
