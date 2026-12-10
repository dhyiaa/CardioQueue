"""Unit and integrity tests for Issues 2 and 3 aggregate outputs and packaged tables."""
import csv
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ISSUES_DIR = ROOT / "analysis" / "issues_02_03"
TABLES_DIR = ROOT / "tables"


def read_tsv(path: Path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


class TestIssues0203(unittest.TestCase):
    def test_manifests_and_output_hashes(self):
        for name in ("MANIFEST.json", "SUBMITTER_MANIFEST.json"):
            manifest = json.loads((ISSUES_DIR / name).read_text())
            for rel, expected_hash in manifest["outputs"].items():
                self.assertEqual(sha256(ISSUES_DIR / rel), expected_hash, rel)

    def test_concentration_and_group_contribution_anchors(self):
        conc = read_tsv(ISSUES_DIR / "concentration.tsv")
        self.assertEqual(len(conc), 96)
        for budget, target, expected in ((500, "P", 62), (500, "B", 177), (5000, "P", 166), (5000, "B", 275)):
            rows = [r for r in conc if int(r["budget"]) == budget and r["target"] == target]
            self.assertTrue(rows)
            self.assertTrue(all(int(float(r["selected_target_total"])) == expected for r in rows))

        contrib = read_tsv(ISSUES_DIR / "group_contributions.tsv")
        for gtype in ("gene", "consequence", "gene_consequence"):
            sub500 = [r for r in contrib if r["group_type"] == gtype and int(r["budget"]) == 500]
            self.assertEqual(round(sum(float(r["P_found"]) for r in sub500), 6), 62.0)
            self.assertEqual(round(sum(float(r["B_found"]) for r in sub500), 6), 177.0)
            self.assertEqual(round(sum(float(r["P_selected_n"]) for r in sub500), 6), 500.0)
            self.assertEqual(round(sum(float(r["B_selected_n"]) for r in sub500), 6), 500.0)
        gc500 = [r for r in contrib if r["group_type"] == "gene_consequence" and int(r["budget"]) == 500]
        self.assertAlmostEqual(sum(float(r["P_within_group_null_mean"]) for r in gc500), 30.97, places=1)
        self.assertAlmostEqual(sum(float(r["B_within_group_null_mean"]) for r in gc500), 147.10, places=1)

    def test_feature_audit_and_vintage_invariants(self):
        audit = read_tsv(ISSUES_DIR / "feature_circularity_audit.tsv")
        self.assertEqual(len(audit), 226)
        self.assertEqual(sum(1 for r in audit if r["direct_label_metadata_match"] == "True"), 0)

        transitions = read_tsv(ISSUES_DIR / "outcome_transitions.tsv")
        reversals = [
            r for r in transitions
            if {r["earlier_class"], r["later_class"]} == {"Pathogenic", "Benign"}
        ]
        self.assertTrue(all(int(r["n"]) == 0 for r in reversals))

        diffs = read_tsv(ISSUES_DIR / "fixed_score_vintage_differences.tsv")
        self.assertEqual(len(diffs), 4)
        for r in diffs:
            if r["panel"] == "common_binary_resolved_identities":
                self.assertEqual(float(r["difference"]), 0.0)
            self.assertLessEqual(float(r["joint95_low"]), float(r["ci95_low"]))
            self.assertGreaterEqual(float(r["joint95_high"]), float(r["ci95_high"]))

    def test_simultaneous_families_and_packaged_tables(self):
        meta_comp = read_tsv(ISSUES_DIR / "metadata_stratum_comparisons.tsv")
        self.assertEqual(len(meta_comp), 32)
        for r in meta_comp:
            self.assertLessEqual(float(r["joint95_low"]), float(r["ci95_low"]))
            self.assertGreaterEqual(float(r["joint95_high"]), float(r["ci95_high"]))
            self.assertLess(float(r["joint95_low"]), 0.0)
            self.assertGreater(float(r["joint95_high"]), 0.0)

        sub_comp = read_tsv(ISSUES_DIR / "submitter_owner_comparisons.tsv")
        self.assertEqual(len(sub_comp), 6)
        for r in sub_comp:
            self.assertLessEqual(float(r["joint95_low"]), float(r["ci95_low"]))
            self.assertGreaterEqual(float(r["joint95_high"]), float(r["ci95_high"]))
            self.assertLess(float(r["joint95_low"]), 0.0)
            self.assertGreater(float(r["joint95_high"]), 0.0)

        mapping = [
            ("concentration.tsv", "Table_S51_group_concentration.tsv"),
            ("feature_circularity_audit.tsv", "Table_S52_feature_circularity_audit.tsv"),
            ("fixed_score_vintage_metrics.tsv", "Table_S53_fixed_score_vintage_metrics.tsv"),
            ("fixed_score_vintage_differences.tsv", "Table_S54_fixed_score_vintage_differences.tsv"),
            ("outcome_transitions.tsv", "Table_S55_outcome_transitions.tsv"),
            ("metadata_stratum_metrics.tsv", "Table_S56_metadata_stratum_metrics.tsv"),
            ("metadata_stratum_comparisons.tsv", "Table_S57_metadata_stratum_comparisons.tsv"),
            ("submitter_owner_metrics.tsv", "Table_S58_submitter_owner_metrics.tsv"),
            ("submitter_owner_comparisons.tsv", "Table_S59_submitter_owner_comparisons.tsv"),
            ("group_contributions.tsv", "Table_S60_group_contributions.tsv"),
        ]
        for src_name, dst_name in mapping:
            self.assertEqual(sha256(ISSUES_DIR / src_name), sha256(TABLES_DIR / dst_name), dst_name)


if __name__ == "__main__":
    unittest.main()
