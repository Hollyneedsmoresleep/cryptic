#!/usr/bin/env python
import csv
import json
import os
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
PREPARE_SCRIPT = SCRIPT_DIR / "prepare_altanalyze_inputs.py"
VALIDATE_SCRIPT = SCRIPT_DIR / "validate_altanalyze_outputs.py"
RUN_SCRIPT = SCRIPT_DIR / "run_altanalyze_splicing.sh"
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
            "UID\tdPSI\tadjp\tEventAnnotation\t"
            + "\t".join(sample_names)
            + "\n"
            "ENSG00000000457:E12.1-E13.1|x\t0.25\t0.01\tcassette-exon\t"
            "0.8\t0.2\t0.7\t0.3\n"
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

    def test_rejects_event_table_missing_expected_sample_column(self):
        """Catch event output that silently drops one expected sample."""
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
            sample_names = [f"{row['sample']}.bed" for row in SAMPLES]
            event_table.write_text(
                "UID\tdPSI\tadjp\tEventAnnotation\t"
                + "\t".join(sample_names[:3])
                + "\n"
                "GENE1:event-1\t0.25\t0.01\tcassette-exon\t0.8\t0.2\t0.7\n"
            )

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
            self.assertIn("missing sample columns", result.stderr)

    def test_accepts_native_altanalyze_sample_order_and_event_columns(self):
        """Catch rejection of valid native output whose samples are permuted."""
        self.assertTrue(VALIDATE_SCRIPT.is_file(), f"missing {VALIDATE_SCRIPT}")
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            output_dir = self.build_outputs(root)
            expression = output_dir / "altanalyze_output" / "ExpressionInput"
            alternative = (
                output_dir
                / "altanalyze_output"
                / "AltResults"
                / "AlternativeOutput"
            )
            sample_names = [f"{row['sample']}.bed" for row in SAMPLES]
            native_order = [
                sample_names[0],
                sample_names[3],
                sample_names[1],
                sample_names[2],
            ]
            (expression / "counts.original.pruned.txt").write_text(
                "UID\t" + "\t".join(native_order) + "\n"
                "ENSG00000000457:E12.1-E13.1\t58\t92\t66\t71\n"
            )
            (
                alternative
                / "Hs_RNASeq_top_alt_junctions-PSI_EventAnnotation.txt"
            ).write_text(
                "Symbol\tDescription\tExamined-Junction\t"
                "Background-Major-Junction\tAltExons\tProteinPredictions\t"
                "dPSI\tClusterID\tUID\tCoordinates\tEventAnnotation\t"
                + "\t".join(native_order)
                + "\n"
                "GENE1\tdescription\tjunction-a\tjunction-b\texon-a\t"
                "protein-change\t0.25\tcluster-1\tGENE1:event-1\tchr1:1-2\t"
                "cassette-exon\t0.8\t0.2\t0.3\t0.7\n"
            )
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


class RunAltAnalyzeSplicingTests(unittest.TestCase):
    def test_reuses_complete_outputs_without_rerunning_altanalyze(self):
        """Catch retries that overwrite or rerun an already complete analysis."""
        self.assertTrue(RUN_SCRIPT.is_file(), f"missing {RUN_SCRIPT}")
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            input_dir = root / "star"
            output_dir = root / "output"
            runtime_dir = root / "runtime"
            sample_file = root / "samples.tsv"
            image = root / "altanalyze.sif"
            fake_bin = root / "fake-bin"
            invoked = root / "apptainer-invoked"
            input_dir.mkdir()
            output_dir.mkdir()
            fake_bin.mkdir()
            image.write_text("image\n")
            write_samples(sample_file)

            expected_groups = "".join(
                f"{row['sample']}.bed\t{row['group_id']}\t{row['group']}\n"
                for row in SAMPLES
            )
            (output_dir / "expected_groups.original.txt").write_text(expected_groups)
            expression = output_dir / "altanalyze_output" / "ExpressionInput"
            alternative = (
                output_dir
                / "altanalyze_output"
                / "AltResults"
                / "AlternativeOutput"
            )
            expression.mkdir(parents=True)
            alternative.mkdir(parents=True)
            (expression / "groups.original.txt").write_text(expected_groups)
            sample_names = [f"{row['sample']}.bed" for row in SAMPLES]
            native_order = [
                sample_names[0],
                sample_names[3],
                sample_names[1],
                sample_names[2],
            ]
            (expression / "counts.original.pruned.txt").write_text(
                "UID\t" + "\t".join(native_order) + "\n"
                "ENSG00000000457:E12.1-E13.1\t58\t92\t66\t71\n"
            )
            (
                alternative
                / "Hs_RNASeq_top_alt_junctions-PSI_EventAnnotation.txt"
            ).write_text(
                "Symbol\tDescription\tExamined-Junction\t"
                "Background-Major-Junction\tAltExons\tProteinPredictions\t"
                "dPSI\tClusterID\tUID\tCoordinates\tEventAnnotation\t"
                + "\t".join(native_order)
                + "\n"
                "GENE1\tdescription\tjunction-a\tjunction-b\texon-a\t"
                "protein-change\t0.25\tcluster-1\tGENE1:event-1\tchr1:1-2\t"
                "cassette-exon\t0.8\t0.2\t0.3\t0.7\n"
            )

            fake_samtools = fake_bin / "samtools"
            fake_samtools.write_text("#!/usr/bin/env bash\nexit 91\n")
            fake_samtools.chmod(0o755)
            fake_apptainer = fake_bin / "apptainer"
            fake_apptainer.write_text(
                f"#!/usr/bin/env bash\ntouch {invoked}\nexit 91\n"
            )
            fake_apptainer.chmod(0o755)

            env = os.environ.copy()
            env["PATH"] = f"{fake_bin}:{env['PATH']}"
            result = subprocess.run(
                [
                    "bash",
                    str(RUN_SCRIPT),
                    str(input_dir),
                    str(output_dir),
                    str(sample_file),
                    str(runtime_dir),
                    str(image),
                    "4",
                ],
                cwd=root,
                env=env,
                text=True,
                capture_output=True,
            )

            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertFalse(invoked.exists(), "AltAnalyze was invoked during resume")
            qc = json.loads((output_dir / "altanalyze_qc.json").read_text())
            self.assertEqual(qc["status"], "PASS")

    def test_canonicalizes_syqada_relative_paths_before_apptainer_bind(self):
        self.assertTrue(RUN_SCRIPT.is_file(), f"missing {RUN_SCRIPT}")
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            input_dir = root / "star"
            output_dir = root / "output"
            runtime_dir = root / "runtime"
            sample_file = root / "samples.tsv"
            image = root / "altanalyze.sif"
            fake_bin = root / "fake-bin"
            input_dir.mkdir()
            output_dir.mkdir()
            fake_bin.mkdir()
            (runtime_dir / "EnsMart91" / "ensembl" / "Hs").mkdir(parents=True)
            (runtime_dir / "Config").mkdir()
            (runtime_dir / "EnsMart91" / "ensembl" / "Hs" / "Hs_Ensembl_exon.txt").write_text("x\n")
            (runtime_dir / "EnsMart91" / "ensembl" / "Hs" / "Hs.bed").write_text("x\n")
            (runtime_dir / "Config" / "ArrayFileInfo.txt").write_text("x\n")
            image.write_text("image\n")
            write_samples(sample_file)
            for row in SAMPLES:
                (input_dir / f"{row['srr']}.bam").write_bytes(b"bam\n")
                (input_dir / f"{row['srr']}.bam.bai").write_bytes(b"bai\n")

            fake_samtools = fake_bin / "samtools"
            fake_samtools.write_text("#!/usr/bin/env bash\nexit 0\n")
            fake_samtools.chmod(0o755)
            fake_apptainer = fake_bin / "apptainer"
            fake_apptainer.write_text(
                """#!/usr/bin/env python
import sys
from pathlib import Path

args = sys.argv[1:]
bind_specs = [args[index + 1] for index, arg in enumerate(args[:-1]) if arg == "--bind"]
output_dir = None
for spec in bind_specs:
    parts = spec.split(":")
    if len(parts) < 2 or not Path(parts[0]).is_absolute() or not Path(parts[1]).is_absolute():
        print(f"non-absolute bind: {spec}", file=sys.stderr)
        sys.exit(42)
    if parts[1] == "/mnt":
        output_dir = Path(parts[0])
if output_dir is None:
    print("missing output bind", file=sys.stderr)
    sys.exit(43)

groups = (output_dir / "expected_groups.original.txt").read_text()
expression = output_dir / "altanalyze_output" / "ExpressionInput"
events = output_dir / "altanalyze_output" / "AltResults" / "AlternativeOutput"
expression.mkdir(parents=True)
events.mkdir(parents=True)
(expression / "groups.original.txt").write_text(groups)
sample_names = [line.split("\\t", 1)[0] for line in groups.splitlines()]
(expression / "counts.original.pruned.txt").write_text(
    "UID\\t" + "\\t".join(sample_names) + "\\n"
    "ENSG00000000457:E12.1-E13.1\\t58\\t66\\t71\\t92\\n"
)
(events / "Hs_RNASeq_top_alt_junctions-PSI_EventAnnotation.txt").write_text(
    "UID\\tdPSI\\tadjp\\tEventAnnotation\\t"
    + "\\t".join(sample_names)
    + "\\n"
    "ENSG00000000457:E12.1-E13.1|x\\t0.25\\t0.01\\tcassette-exon\\t"
    "0.8\\t0.2\\t0.7\\t0.3\\n"
)
"""
            )
            fake_apptainer.chmod(0o755)

            env = os.environ.copy()
            env["PATH"] = f"{fake_bin}:{env['PATH']}"
            result = subprocess.run(
                [
                    "bash",
                    str(RUN_SCRIPT),
                    "star",
                    "output",
                    str(sample_file),
                    str(runtime_dir),
                    str(image),
                    "4",
                ],
                cwd=root,
                env=env,
                text=True,
                capture_output=True,
            )

            self.assertEqual(result.returncode, 0, result.stderr)
            qc = json.loads((output_dir / "altanalyze_qc.json").read_text())
            self.assertEqual(qc["status"], "PASS")


if __name__ == "__main__":
    unittest.main()
