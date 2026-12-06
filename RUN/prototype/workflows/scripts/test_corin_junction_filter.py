#!/usr/bin/env python
import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
FILTER_SCRIPT = SCRIPT_DIR / "filter_corin_junctions.py"
CELL_LINES = ("451Lu", "1205Lu", "WM793", "SKMEL5", "SKMEL24", "SKMEL28")


def build_samples():
    rows = []
    sample_number = 1
    for cell_index, cell_line in enumerate(CELL_LINES):
        corin_group = str(cell_index * 2 + 1)
        dmso_group = str(cell_index * 2 + 2)
        for treatment, replicate, group_id in (
            ("corin", "1", corin_group),
            ("DMSO", "1", dmso_group),
            ("corin", "2", corin_group),
            ("DMSO", "2", dmso_group),
        ):
            rows.append(
                {
                    "sample": f"{sample_number:02d}_{cell_line}_{treatment}_{replicate}",
                    "cell_line": cell_line,
                    "group_id": group_id,
                    "group": f"{cell_line}_{treatment}",
                    "treatment": treatment,
                    "replicate": replicate,
                    "srr": f"SRR{sample_number:08d}",
                    "gsm": f"GSM{sample_number:07d}",
                }
            )
            sample_number += 1
    return rows


SAMPLES = build_samples()
SAMPLE_COLUMNS = [row["sample"] + ".bed" for row in SAMPLES]


def write_tsv(path, fieldnames, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def make_event_row(junction, target_cell_line, values):
    by_condition = {
        ("corin", "1"): values[0],
        ("dmso", "1"): values[1],
        ("corin", "2"): values[2],
        ("dmso", "2"): values[3],
    }
    row = {
        "UID": f"GENE:{junction}|event",
        "Examined-Junction": junction,
        "dPSI": "0.25",
        "EventAnnotation": "cassette-exon",
    }
    for sample in SAMPLES:
        value = "0.3"
        if sample["cell_line"] == target_cell_line:
            value = by_condition[(sample["treatment"].lower(), sample["replicate"])]
        row[sample["sample"] + ".bed"] = value
    return row


def default_event_rows():
    return [
        make_event_row("J_451LU_PASS", "451Lu", ("0.8", "0.2", "0.8", "0.2")),
        make_event_row("J_SKMEL28_PASS", "SKMEL28", ("0.7", "0.1", "0.75", "0.15")),
        make_event_row("J_DELTA_ONLY", "1205Lu", ("0.95", "0.50", "0.25", "0.10")),
        make_event_row("J_CONCORDANCE_ONLY", "WM793", ("0.55", "0.50", "0.56", "0.51")),
        make_event_row("J_NEITHER", "SKMEL5", ("0.10", "0.70", "0.20", "0.80")),
    ]


def write_fixture(root, sample_order=None, event_rows=None, matrix_rows=None, samples=None):
    sample_order = sample_order or list(SAMPLE_COLUMNS)
    samples = samples or list(SAMPLES)
    samples_path = root / "samples.tsv"
    write_tsv(samples_path, list(SAMPLES[0]), samples)

    altanalyze_dir = root / "altanalyze"
    event_path = (
        altanalyze_dir
        / "altanalyze_output"
        / "AltResults"
        / "AlternativeOutput"
        / "Hs_RNASeq_top_alt_junctions-PSI_EventAnnotation.txt"
    )
    matrix_path = (
        altanalyze_dir
        / "altanalyze_output"
        / "ExpressionInput"
        / "counts.original.pruned.txt"
    )

    event_rows = event_rows or default_event_rows()
    event_fields = ["UID", "Examined-Junction", "dPSI", "EventAnnotation", *sample_order]
    write_tsv(event_path, event_fields, event_rows)

    if matrix_rows is None:
        matrix_rows = []
        for index, event in enumerate(event_rows, start=1):
            row = {"UID": event["Examined-Junction"]}
            row.update(
                {sample: str(index * 10 + offset) for offset, sample in enumerate(sample_order)}
            )
            matrix_rows.append(row)
    write_tsv(matrix_path, ["UID", *sample_order], matrix_rows)
    return altanalyze_dir, samples_path


def run_filter(altanalyze_dir, samples_path, output_dir):
    return subprocess.run(
        [
            sys.executable,
            str(FILTER_SCRIPT),
            "--altanalyze-dir",
            str(altanalyze_dir),
            "--samples",
            str(samples_path),
            "--output-dir",
            str(output_dir),
            "--min-delta-psi",
            "0.10",
        ],
        text=True,
        capture_output=True,
    )


class CorinJunctionFilterTests(unittest.TestCase):
    def test_selects_union_of_cell_line_specific_reproducible_events(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            altanalyze_dir, samples_path = write_fixture(root)
            output_dir = root / "output"

            result = run_filter(altanalyze_dir, samples_path, output_dir)

            self.assertEqual(result.returncode, 0, result.stderr)
            with (output_dir / "corin_induced_events.tsv").open(newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(
                [row["Examined-Junction"] for row in rows],
                ["J_451LU_PASS", "J_SKMEL28_PASS"],
            )
            self.assertEqual(rows[0]["passing_cell_lines"], "451Lu")
            self.assertEqual(rows[0]["passing_cell_line_count"], "1")
            self.assertEqual(rows[0]["451Lu_CORIN_mean_PSI"], "0.8")
            self.assertEqual(rows[0]["451Lu_DMSO_mean_PSI"], "0.2")
            self.assertEqual(rows[0]["451Lu_delta_PSI"], "0.6")
            self.assertEqual(rows[0]["451Lu_passes"], "1")
            self.assertEqual(rows[0]["SKMEL28_passes"], "0")
            self.assertEqual(rows[1]["passing_cell_lines"], "SKMEL28")

            qc = json.loads((output_dir / "corin_filter_qc.json").read_text())
            self.assertEqual(qc["sample_count"], 24)
            self.assertEqual(qc["cell_line_count"], 6)
            self.assertEqual(qc["selected_count"], 2)
            self.assertEqual(
                qc["selected_by_cell_line"],
                {
                    "1205Lu": 0,
                    "451Lu": 1,
                    "SKMEL24": 0,
                    "SKMEL28": 1,
                    "SKMEL5": 0,
                    "WM793": 0,
                },
            )

    def test_preserves_native_matrix_order_and_exact_join(self):
        native_order = SAMPLE_COLUMNS[7:] + SAMPLE_COLUMNS[:7]
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            altanalyze_dir, samples_path = write_fixture(root, sample_order=native_order)
            output_dir = root / "output"

            result = run_filter(altanalyze_dir, samples_path, output_dir)

            self.assertEqual(result.returncode, 0, result.stderr)
            with (output_dir / "corin_induced_junction_counts.tsv").open(newline="") as handle:
                reader = csv.reader(handle, delimiter="\t")
                header = next(reader)
                rows = list(reader)
            self.assertEqual(header, ["UID", *native_order])
            self.assertEqual([row[0] for row in rows], ["J_451LU_PASS", "J_SKMEL28_PASS"])
            qc = json.loads((output_dir / "corin_filter_qc.json").read_text())
            self.assertEqual(qc["sample_order"], native_order)

    def test_rejects_incomplete_24_sample_design(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            altanalyze_dir, samples_path = write_fixture(root, samples=SAMPLES[:-1])

            result = run_filter(altanalyze_dir, samples_path, root / "output")

            self.assertNotEqual(result.returncode, 0)
            self.assertIn("exactly 24 samples", result.stderr)

    def test_rejects_duplicate_treatment_replicate_within_cell_line(self):
        bad_samples = [dict(row) for row in SAMPLES]
        bad_samples[-1]["replicate"] = "1"
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            altanalyze_dir, samples_path = write_fixture(root, samples=bad_samples)

            result = run_filter(altanalyze_dir, samples_path, root / "output")

            self.assertNotEqual(result.returncode, 0)
            self.assertIn("treatment/replicate", result.stderr)

    def test_rejects_unmapped_matrix_sample(self):
        matrix_order = list(SAMPLE_COLUMNS)
        matrix_order[8] = "mystery.bed"
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            altanalyze_dir, samples_path = write_fixture(root)
            matrix = (
                altanalyze_dir
                / "altanalyze_output"
                / "ExpressionInput"
                / "counts.original.pruned.txt"
            )
            write_tsv(
                matrix,
                ["UID", *matrix_order],
                [{"UID": "J_451LU_PASS", **{sample: "10" for sample in matrix_order}}],
            )

            result = run_filter(altanalyze_dir, samples_path, root / "output")

            self.assertNotEqual(result.returncode, 0)
            self.assertIn("matrix sample columns", result.stderr)

    def test_rejects_duplicate_matrix_junction(self):
        duplicate = {"UID": "J_451LU_PASS", **{sample: "10" for sample in SAMPLE_COLUMNS}}
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            altanalyze_dir, samples_path = write_fixture(
                root,
                matrix_rows=[duplicate, dict(duplicate)],
            )

            result = run_filter(altanalyze_dir, samples_path, root / "output")

            self.assertNotEqual(result.returncode, 0)
            self.assertIn("duplicate matrix junction", result.stderr)

    def test_missing_psi_only_disables_the_affected_cell_line(self):
        event_rows = [
            make_event_row("J_451LU_PASS", "451Lu", ("0.8", "0.2", "0.8", "0.2")),
            make_event_row("J_PARTIAL", "SKMEL28", ("0.8", "0.2", "0.8", "0.2")),
        ]
        event_rows[1][SAMPLE_COLUMNS[0]] = "NA"
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            altanalyze_dir, samples_path = write_fixture(root, event_rows=event_rows)

            result = run_filter(altanalyze_dir, samples_path, root / "output")

            self.assertEqual(result.returncode, 0, result.stderr)
            with (root / "output" / "corin_induced_events.tsv").open(newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(
                [row["Examined-Junction"] for row in rows],
                ["J_451LU_PASS", "J_PARTIAL"],
            )
            self.assertEqual(rows[1]["passing_cell_lines"], "SKMEL28")
            self.assertEqual(rows[1]["451Lu_evaluable"], "0")
            self.assertEqual(rows[1]["451Lu_CORIN_mean_PSI"], "NA")
            self.assertEqual(rows[1]["SKMEL28_evaluable"], "1")
            qc = json.loads((root / "output" / "corin_filter_qc.json").read_text())
            self.assertEqual(qc["events_with_missing_psi_count"], 1)
            self.assertEqual(qc["excluded_missing_psi_count"], 0)
            self.assertEqual(qc["selected_count"], 2)

    def test_excludes_event_when_no_cell_line_is_evaluable(self):
        event_rows = [
            make_event_row("J_451LU_PASS", "451Lu", ("0.8", "0.2", "0.8", "0.2")),
            make_event_row("J_NO_COMPLETE_LINE", "SKMEL28", ("0.8", "0.2", "0.8", "0.2")),
        ]
        for sample_index in range(0, 24, 4):
            event_rows[1][SAMPLE_COLUMNS[sample_index]] = "NA"
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            altanalyze_dir, samples_path = write_fixture(root, event_rows=event_rows)

            result = run_filter(altanalyze_dir, samples_path, root / "output")

            self.assertEqual(result.returncode, 0, result.stderr)
            qc = json.loads((root / "output" / "corin_filter_qc.json").read_text())
            self.assertEqual(qc["events_with_missing_psi_count"], 1)
            self.assertEqual(qc["excluded_missing_psi_count"], 1)
            self.assertEqual(qc["selected_count"], 1)

    def test_rejects_invalid_psi_token(self):
        event_rows = [make_event_row("J_BAD", "451Lu", ("0.8", "0.2", "0.8", "0.2"))]
        event_rows[0][SAMPLE_COLUMNS[0]] = "bad-value"
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            altanalyze_dir, samples_path = write_fixture(root, event_rows=event_rows)

            result = run_filter(altanalyze_dir, samples_path, root / "output")

            self.assertNotEqual(result.returncode, 0)
            self.assertIn("invalid PSI", result.stderr)


if __name__ == "__main__":
    unittest.main()
