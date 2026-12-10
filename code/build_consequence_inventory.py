#!/usr/bin/env python3
"""Transfer the shared 775-allele benchmark's aggregate VEP consequence inventory.

The 247- and 226-input ordinary prediction files must contain identical allele
identities before using the previously derived consequence aggregate. No
row-level variant data are written to the manuscript package.
"""
from pathlib import Path
import csv
import shutil
import pandas as pd

root = Path(__file__).resolve().parents[2]
pred = root / "data_and_results/alphagenome branch/predictions"
current = pd.read_csv(pred / "category_ablation_v1/predictions_ordinary.tsv", sep="\t", usecols=["variant_id"])
earlier = pd.read_csv(pred / "removal_v2/ordinary.tsv", sep="\t", usecols=["variant_id"])
assert len(current) == len(earlier) == 775
assert set(current.variant_id) == set(earlier.variant_id)
source = root / "Final Cardioqueue_alphagenome__final_alphagenome_Oct19_reduced_model/tables/benchmark_consequence_inventory.tsv"
with source.open(newline="") as stream:
    rows = list(csv.DictReader(stream, delimiter="\t"))
assert sum(int(row["alleles"]) for row in rows) == 775
target = root / "main_cardioqueue/tables/Table_S9_benchmark_consequence_inventory.tsv"
shutil.copyfile(source, target)
print(f"Verified shared 775-allele identities and wrote {target}")
