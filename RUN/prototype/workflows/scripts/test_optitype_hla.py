#!/usr/bin/env python
import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
VALIDATOR = SCRIPT_DIR / "validate_optitype_result.py"
PROJECT_ROOT = SCRIPT_DIR.parents[1]
WRAPPER = PROJECT_ROOT / "tools" / "bin" / "optitype"


DEFAULT_ROW = {
    "A1": "A*02:01",
    "A2": "HLA-A*03:01",
    "B1": "B*07:02",
    "B2": "B*44:02",
    "C1": "C*05:01",
    "C2": "HLA-C*07:02",
    "Objective": "0.987",
}


def write_result(path, rows=None, fieldnames=None):
    rows = rows if rows is not None else [DEFAULT_ROW]
    fieldnames = fieldnames if fieldnames is not None else list(DEFAULT_ROW)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def run_validator(result_path, output_dir, sample="01_SKMEL28_corin_1"):
    return subprocess.run(
        [
            sys.executable,
            str(VALIDATOR),
            "--result",
            str(result_path),
            "--sample",
            sample,
            "--output-dir",
            str(output_dir),
        ],
        text=True,
        capture_output=True,
    )


class OptiTypeResultTests(unittest.TestCase):
    def test_normalizes_first_best_result_row(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            result_path = root / "sample_result.tsv"
            second = dict(DEFAULT_ROW)
            second.update({"A1": "A*24:02", "Objective": "0.500"})
            write_result(result_path, [DEFAULT_ROW, second])

            result = run_validator(result_path, root / "output")

            self.assertEqual(result.returncode, 0, result.stderr)
            call = json.loads((root / "output" / "hla_call.json").read_text())
            self.assertEqual(call["HLA-A"], ["HLA-A*02:01", "HLA-A*03:01"])
            self.assertEqual(call["HLA-B"], ["HLA-B*07:02", "HLA-B*44:02"])
            self.assertEqual(call["HLA-C"], ["HLA-C*05:01", "HLA-C*07:02"])
            self.assertEqual(call["objective"], 0.987)
            self.assertEqual(call["sample"], "01_SKMEL28_corin_1")

    def test_allows_homozygous_locus(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            row = dict(DEFAULT_ROW)
            row.update({"A1": "A*02:01", "A2": "A*02:01"})
            write_result(root / "sample_result.tsv", [row])

            result = run_validator(root / "sample_result.tsv", root / "output")

            self.assertEqual(result.returncode, 0, result.stderr)
            call = json.loads((root / "output" / "hla_call.json").read_text())
            self.assertEqual(call["HLA-A"], ["HLA-A*02:01", "HLA-A*02:01"])

    def test_rejects_missing_locus_column(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            fields = [field for field in DEFAULT_ROW if field != "C2"]
            row = {field: DEFAULT_ROW[field] for field in fields}
            write_result(root / "sample_result.tsv", [row], fields)

            result = run_validator(root / "sample_result.tsv", root / "output")

            self.assertNotEqual(result.returncode, 0)
            self.assertIn("missing columns", result.stderr)
            self.assertIn("C2", result.stderr)

    def test_rejects_wrong_locus_prefix(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            row = dict(DEFAULT_ROW)
            row["A1"] = "B*07:02"
            write_result(root / "sample_result.tsv", [row])

            result = run_validator(root / "sample_result.tsv", root / "output")

            self.assertNotEqual(result.returncode, 0)
            self.assertIn("does not match locus A", result.stderr)

    def test_rejects_non_numeric_objective(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            row = dict(DEFAULT_ROW)
            row["Objective"] = "not-a-score"
            write_result(root / "sample_result.tsv", [row])

            result = run_validator(root / "sample_result.tsv", root / "output")

            self.assertNotEqual(result.returncode, 0)
            self.assertIn("Objective must be finite numeric", result.stderr)

    def test_rejects_missing_or_empty_result_file(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            missing = run_validator(root / "missing.tsv", root / "missing-output")
            self.assertNotEqual(missing.returncode, 0)
            self.assertIn("missing or empty OptiType result", missing.stderr)

            empty_path = root / "empty.tsv"
            empty_path.touch()
            empty = run_validator(empty_path, root / "empty-output")
            self.assertNotEqual(empty.returncode, 0)
            self.assertIn("missing or empty OptiType result", empty.stderr)

    def test_managed_wrapper_exposes_optitype_help(self):
        self.assertTrue(WRAPPER.is_file(), f"missing {WRAPPER}")
        result = subprocess.run(
            [str(WRAPPER), "--help"], text=True, capture_output=True, timeout=60
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("OptiType", result.stdout + result.stderr)


if __name__ == "__main__":
    unittest.main()
