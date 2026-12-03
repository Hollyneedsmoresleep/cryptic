#!/usr/bin/env python
import csv
import json
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
PREPARE_SCRIPT = SCRIPT_DIR / "prepare_altanalyze_inputs.py"
VALIDATE_SCRIPT = SCRIPT_DIR / "validate_altanalyze_outputs.py"
PROJECT_ROOT = SCRIPT_DIR.parents[1]

SAMPLES = [
    {
        "sample": "01_SKMEL28_corin_1",
        "group_id": "1",
        "group": "exp",
        "treatment": "corin",
        "replicate": "1",
        "srr": "SRR31136637",
        "gsm": "GSM8598044",
    },
    {
        "sample": "02_SKMEL28_DMSO_1",
        "group_id": "2",
        "group": "ctl",
        "treatment": "DMSO",
        "replicate": "1",
        "srr": "SRR31136639",
        "gsm": "GSM8598042",
    },
    {
        "sample": "03_SKMEL28_corin_2",
        "group_id": "1",
        "group": "exp",
        "treatment": "corin",
        "replicate": "2",
        "srr": "SRR31136636",
        "gsm": "GSM8598045",
    },
    {
        "sample": "04_SKMEL28_DMSO_2",
        "group_id": "2",
        "group": "ctl",
        "treatment": "DMSO",
        "replicate": "2",
        "srr": "SRR31136638",
        "gsm": "GSM8598043",
    },
]


def write_samples(path: Path, rows=SAMPLES) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(SAMPLES[0]))
        writer.writeheader()
        writer.writerows(rows)


class PrepareAltAnalyzeInputsTests(unittest.TestCase):
    def test_creates_ordered_bam_links_and_expected_groups(self):
        self.assertTrue(PREPARE_SCRIPT.is_file(), f"missing {PREPARE_SCRIPT}")
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            input_dir = root / "star"
            output_dir = root / "output"
            sample_file = root / "samples.tsv"
            input_dir.mkdir()
            output_dir.mkdir()
            write_samples(sample_file)
            for row in SAMPLES:
                (input_dir / f"{row['srr']}.bam").write_bytes(b"bam\n")
                (input_dir / f"{row['srr']}.bam.bai").write_bytes(b"bai\n")

            result = subprocess.run(
                [
                    sys.executable,
                    str(PREPARE_SCRIPT),
                    "--input-dir",
                    str(input_dir),
                    "--output-dir",
                    str(output_dir),
                    "--samples",
                    str(sample_file),
                ],
                text=True,
                capture_output=True,
            )

            self.assertEqual(result.returncode, 0, result.stderr)
            for row in SAMPLES:
                bam_link = output_dir / "bam" / f"{row['sample']}.bam"
                bai_link = output_dir / "bam" / f"{row['sample']}.bam.bai"
                self.assertTrue(bam_link.is_symlink())
                self.assertTrue(bai_link.is_symlink())
                self.assertEqual(bam_link.resolve(), input_dir / f"{row['srr']}.bam")
                self.assertEqual(bai_link.resolve(), input_dir / f"{row['srr']}.bam.bai")

            expected = "".join(
                f"{row['sample']}.bed\t{row['group_id']}\t{row['group']}\n"
                for row in SAMPLES
            )
            self.assertEqual(
                (output_dir / "expected_groups.original.txt").read_text(), expected
            )

    def test_rejects_non_alternating_groups(self):
        self.assertTrue(PREPARE_SCRIPT.is_file(), f"missing {PREPARE_SCRIPT}")
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            input_dir = root / "star"
            output_dir = root / "output"
            sample_file = root / "samples.tsv"
            input_dir.mkdir()
            output_dir.mkdir()
            rows = [dict(row) for row in SAMPLES]
            rows[1]["group_id"] = "1"
            rows[1]["group"] = "exp"
            write_samples(sample_file, rows)
            for row in rows:
                (input_dir / f"{row['srr']}.bam").write_bytes(b"bam\n")
                (input_dir / f"{row['srr']}.bam.bai").write_bytes(b"bai\n")

            result = subprocess.run(
                [
                    sys.executable,
                    str(PREPARE_SCRIPT),
                    "--input-dir",
                    str(input_dir),
                    "--output-dir",
                    str(output_dir),
                    "--samples",
                    str(sample_file),
                ],
                text=True,
                capture_output=True,
            )

            self.assertNotEqual(result.returncode, 0)
            self.assertIn("must alternate", result.stderr)


class ValidateAltAnalyzeOutputsTests(unittest.TestCase):
    def build_outputs(self, root: Path) -> Path:
        output_dir = root / "output"
        expression = output_dir / "altanalyze_output" / "ExpressionInput"
        alternative = (
            output_dir
            / "altanalyze_output"
            / "AltResults"
            / "AlternativeOutput"
        )
        expression.mkdir(parents=True)
        alternative.mkdir(parents=True)
        expected_groups = "".join(
            f"{row['sample']}.bed\t{row['group_id']}\t{row['group']}\n"
            for row in SAMPLES
        )
        (output_dir / "expected_groups.original.txt").write_text(expected_groups)
        (expression / "groups.original.txt").write_text(expected_groups)
        sample_names = [f"{row['sample']}.bed" for row in SAMPLES]
        matrix = expression / "counts.original.pruned.txt"
        matrix.write_text(
            "UID\t" + "\t".join(sample_names) + "\n"
            "ENSG00000000457:E12.1-E13.1\t58\t66\t71\t92\n"
        )
        events = (
            alternative / "Hs_RNASeq_top_alt_junctions-PSI_EventAnnotation.txt"
        )
        events.write_text(
            "UID\tdPSI\tadjp\tEventAnnotation\n"
            "ENSG00000000457:E12.1-E13.1|x\t0.25\t0.01\tcassette-exon\n"
        )
        return output_dir

    def test_validates_matrix_groups_and_event_table(self):
        self.assertTrue(VALIDATE_SCRIPT.is_file(), f"missing {VALIDATE_SCRIPT}")
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            output_dir = self.build_outputs(root)
            qc_out = output_dir / "altanalyze_qc.json"
            result = subprocess.run(
                [
                    sys.executable,
                    str(VALIDATE_SCRIPT),
                    "--output-dir",
                    str(output_dir),
                    "--expected-samples",
                    "4",
                    "--qc-out",
                    str(qc_out),
                ],
                text=True,
                capture_output=True,
            )

            self.assertEqual(result.returncode, 0, result.stderr)
            qc = json.loads(qc_out.read_text())
            self.assertEqual(qc["status"], "PASS")
            self.assertEqual(qc["sample_count"], 4)
            self.assertEqual(qc["junction_rows"], 1)
            self.assertEqual(qc["event_rows"], 1)

    def test_rejects_missing_event_table(self):
        self.assertTrue(VALIDATE_SCRIPT.is_file(), f"missing {VALIDATE_SCRIPT}")
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            output_dir = self.build_outputs(root)
            event_table = (
                output_dir
                / "altanalyze_output"
                / "AltResults"
                / "AlternativeOutput"
                / "Hs_RNASeq_top_alt_junctions-PSI_EventAnnotation.txt"
            )
            event_table.unlink()
            result = subprocess.run(
                [
                    sys.executable,
                    str(VALIDATE_SCRIPT),
                    "--output-dir",
                    str(output_dir),
                    "--expected-samples",
                    "4",
                    "--qc-out",
                    str(output_dir / "altanalyze_qc.json"),
                ],
                text=True,
                capture_output=True,
            )

            self.assertNotEqual(result.returncode, 0)
            self.assertIn("event table", result.stderr)


class AltAnalyzeSyqadaConfigurationTests(unittest.TestCase):
    def test_step_5_follows_star_and_is_one_summary_job(self):
        protocol = (PROJECT_ROOT / "control" / "prototype.protocol").read_text()
        self.assertLess(
            protocol.index("TASKDEF      = star-align INLINE"),
            protocol.index("TASKDEF      = altanalyze-splicing INLINE"),
        )
        step = protocol.split("TASKDEF      = altanalyze-splicing INLINE", 1)[1]
        self.assertIn("jobgeneration = summary", step)
        self.assertIn("inputdir     = star-align", step)
        self.assertIn("valid_queues = transfer medium", protocol)

    def test_template_placeholders_have_configuration(self):
        template = (
            PROJECT_ROOT
            / "workflows"
            / "templates"
            / "altanalyze-splicing.template"
        ).read_text()
        placeholders = set(re.findall(r"\{([^{}]+)\}", template))
        builtins = {"inputdir", "outputdir", "project_root", "touch_output"}
        config_keys = set()
        for line in (PROJECT_ROOT / "control" / "prototype.config").read_text().splitlines():
            if ":" in line:
                config_keys.add(line.split(":", 1)[0].strip())
        self.assertEqual(placeholders.difference(builtins | config_keys), set())
        self.assertTrue({"samtools", "altanalyze", "altanalyze_samples", "altanalyze_runtime"}.issubset(config_keys))


if __name__ == "__main__":
    unittest.main()
