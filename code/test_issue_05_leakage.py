"""Integrity tests for Issue 5 leakage outputs and packaged tables."""
import csv
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
A = ROOT / "analysis" / "issue_05_leakage"
T = ROOT / "tables"


def rows(path):
    with path.open(newline="") as s:
        return list(csv.DictReader(s, delimiter="\t"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class TestIssue05(unittest.TestCase):
    def test_manifest_hashes(self):
        m = json.loads((A / "MANIFEST.json").read_text())
        self.assertEqual(len(m["id_fields_removed"]), 14)
        for name, h in m["outputs"].items():
            self.assertEqual(sha(A / name), h, name)

    def test_benchmark_anchors(self):
        r = {(x["analysis"], x["subset"]): x for x in rows(A / "benchmark_leakage_sensitivities.tsv")}
        o = r[("original_226", "all_775")]
        self.assertEqual((int(o["tp"]), int(o["fn"]), int(o["tn"]), int(o["fp"])), (427, 9, 309, 30))
        for key in r:
            if key[1] == "all_775":
                self.assertEqual(int(r[key]["n"]), 775)
        self.assertLess(float(r[("residue_pm25_226", "all_775")]["ci95_high"]), 0)
        logo = [x for x in rows(A / "benchmark_logo_metrics.tsv") if x["gene"] == "POOLED_5_GENES"]
        self.assertTrue(all(int(x["n"]) == 453 for x in logo))

    def test_historical_anchors(self):
        r = {x["analysis"]: x for x in rows(A / "historical_2020_leakage_sensitivities.tsv")}
        o = r["original_226"]
        self.assertEqual((float(o["p500"]), float(o["b500"]), float(o["p5000"])), (62.0, 177.0, 166.0))
        self.assertTrue(all(int(x["queue_n"]) == 7699 for x in r.values()))
        folds = [x for x in rows(A / "historical_2020_gene_cv_folds.tsv") if x["model"] == "gene_cv_226"]
        self.assertEqual(sum(int(x["queue_n"]) for x in folds), 7699)
        self.assertEqual(sum(int(x["genes"]) for x in folds), 52)
        self.assertEqual(sum(int(x["plp"]) for x in folds), 170)

    def test_packaged_tables(self):
        for src, dst in [("benchmark_leakage_sensitivities.tsv", "Table_S61_benchmark_leakage_sensitivities.tsv"),
                         ("benchmark_logo_metrics.tsv", "Table_S62_benchmark_logo_metrics.tsv"),
                         ("historical_2020_leakage_sensitivities.tsv", "Table_S63_historical_2020_leakage_sensitivities.tsv"),
                         ("historical_2020_gene_cv_folds.tsv", "Table_S64_historical_2020_gene_cv_folds.tsv")]:
            self.assertEqual(sha(A / src), sha(T / dst), dst)


if __name__ == "__main__":
    unittest.main()
