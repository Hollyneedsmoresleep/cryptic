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
CORE_SCRIPT = SCRIPT_DIR / "run_altanalyze_core.sh"
PROJECT_ROOT = SCRIPT_DIR.parents[1]

SAMPLES = [
    {
        "sample": "01_451Lu_corin_1",
        "cell_line": "451Lu",
        "group_id": "1",
        "group": "451Lu_corin",
        "treatment": "corin",
        "replicate": "1",
        "srr": "SRR31136657",
        "gsm": "GSM8598024",
    },
    {
        "sample": "02_451Lu_DMSO_1",
        "cell_line": "451Lu",
        "group_id": "2",
        "group": "451Lu_DMSO",
        "treatment": "DMSO",
        "replicate": "1",
        "srr": "SRR31136659",
        "gsm": "GSM8598022",
    },
    {
        "sample": "03_451Lu_corin_2",
        "cell_line": "451Lu",
        "group_id": "1",
        "group": "451Lu_corin",
        "treatment": "corin",
        "replicate": "2",
        "srr": "SRR31136656",
        "gsm": "GSM8598025",
    },
    {
        "sample": "04_451Lu_DMSO_2",
        "cell_line": "451Lu",
        "group_id": "2",
        "group": "451Lu_DMSO",
        "treatment": "DMSO",
        "replicate": "2",
        "srr": "SRR31136658",
        "gsm": "GSM8598023",
    },
]

for block_index, (cell_line, corin_srrs, dmso_srrs, corin_gsms, dmso_gsms) in enumerate(
    [
        ("1205Lu", ("SRR31136653", "SRR31136652"), ("SRR31136655", "SRR31136654"), ("GSM8598028", "GSM8598029"), ("GSM8598026", "GSM8598027")),
        ("WM793", ("SRR31136649", "SRR31136648"), ("SRR31136651", "SRR31136650"), ("GSM8598032", "GSM8598033"), ("GSM8598030", "GSM8598031")),
        ("SKMEL5", ("SRR31136645", "SRR31136644"), ("SRR31136647", "SRR31136646"), ("GSM8598036", "GSM8598037"), ("GSM8598034", "GSM8598035")),
        ("SKMEL24", ("SRR31136641", "SRR31136640"), ("SRR31136643", "SRR31136642"), ("GSM8598040", "GSM8598041"), ("GSM8598038", "GSM8598039")),
        ("SKMEL28", ("SRR31136637", "SRR31136636"), ("SRR31136639", "SRR31136638"), ("GSM8598044", "GSM8598045"), ("GSM8598042", "GSM8598043")),
    ],
    start=1,
):
    corin_group_id = str(2 * block_index + 1)
    dmso_group_id = str(2 * block_index + 2)
    start = block_index * 4 + 1
    for offset, treatment, replicate, srr, gsm, group_id in (
        (0, "corin", "1", corin_srrs[0], corin_gsms[0], corin_group_id),
        (1, "DMSO", "1", dmso_srrs[0], dmso_gsms[0], dmso_group_id),
        (2, "corin", "2", corin_srrs[1], corin_gsms[1], corin_group_id),
        (3, "DMSO", "2", dmso_srrs[1], dmso_gsms[1], dmso_group_id),
    ):
        SAMPLES.append(
            {
                "sample": f"{start + offset:02d}_{cell_line}_{treatment}_{replicate}",
                "cell_line": cell_line,
                "group_id": group_id,
                "group": f"{cell_line}_{treatment}",
                "treatment": treatment,
                "replicate": replicate,
                "srr": srr,
                "gsm": gsm,
            }
        )

EXPECTED_COMPARISONS = "".join(f"{group_id}\t{group_id + 1}\n" for group_id in range(1, 12, 2))


def write_comparison_outputs(alternative_dir: Path) -> None:
    comparison_dir = alternative_dir / "Events-dPSI_0.1_rawp"
    comparison_dir.mkdir(parents=True, exist_ok=True)
    group_labels = {row["group_id"]: row["group"] for row in SAMPLES}
    for group_id in range(1, 12, 2):
        corin = group_labels[str(group_id)]
        dmso = group_labels[str(group_id + 1)]
        (comparison_dir / f"PSI.{corin}_vs_{dmso}.txt").write_text(
            "UID\tdPSI\nGENE1:event-1\t0.25\n"
        )


def write_samples(path: Path, rows=SAMPLES) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(SAMPLES[0]), delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(rows)


class PrepareAltAnalyzeInputsTests(unittest.TestCase):
    def test_creates_24_ordered_bam_links_groups_and_comparisons(self):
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
                self.assertEqual(
                    bam_link.resolve(), (input_dir / f"{row['srr']}.bam").resolve()
                )
                self.assertEqual(
                    bai_link.resolve(), (input_dir / f"{row['srr']}.bam.bai").resolve()
                )

            expected = "".join(
                f"{row['sample']}.bed\t{row['group_id']}\t{row['group']}\n"
                for row in SAMPLES
            )
            self.assertEqual(
                (output_dir / "expected_groups.original.txt").read_text(), expected
            )
            self.assertEqual(
                (output_dir / "expected_comps.original.txt").read_text(),
                EXPECTED_COMPARISONS,
            )
            with (output_dir / "samples.altanalyze.tsv").open(newline="") as handle:
                copied_rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(copied_rows, SAMPLES)

    def test_rejects_wrong_within_cell_line_group(self):
        self.assertTrue(PREPARE_SCRIPT.is_file(), f"missing {PREPARE_SCRIPT}")
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            input_dir = root / "star"
            output_dir = root / "output"
            sample_file = root / "samples.tsv"
            input_dir.mkdir()
            output_dir.mkdir()
            rows = [dict(row) for row in SAMPLES]
            rows[5]["group_id"] = "3"
            rows[5]["group"] = "1205Lu_corin"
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
            self.assertIn("cohort design", result.stderr)

    def test_rejects_incomplete_duplicate_or_mislabeled_manifest(self):
        cases = (
            ("23 rows", lambda rows: rows.pop(), "exactly 24 samples"),
            (
                "duplicate sample",
                lambda rows: rows[1].update(sample=rows[0]["sample"]),
                "sample names must be unique",
            ),
            (
                "duplicate SRR",
                lambda rows: rows[1].update(srr=rows[0]["srr"]),
                "SRR accessions must be unique",
            ),
            (
                "duplicate GSM",
                lambda rows: rows[1].update(gsm=rows[0]["gsm"]),
                "GSM accessions must be unique",
            ),
            (
                "unknown cell line",
                lambda rows: rows[4].update(cell_line="UNKNOWN"),
                "cohort design",
            ),
            (
                "missing treatment",
                lambda rows: rows[0].update(treatment=""),
                "cohort design",
            ),
            (
                "duplicate replicate",
                lambda rows: rows[2].update(replicate="1"),
                "cohort design",
            ),
            (
                "wrong group label",
                lambda rows: rows[0].update(group="wrong_group"),
                "cohort design",
            ),
        )
        for label, mutate, expected_error in cases:
            with self.subTest(label=label), tempfile.TemporaryDirectory() as tmpdir:
                root = Path(tmpdir)
                input_dir = root / "star"
                output_dir = root / "output"
                sample_file = root / "samples.tsv"
                input_dir.mkdir()
                output_dir.mkdir()
                rows = [dict(row) for row in SAMPLES]
                mutate(rows)
                write_samples(sample_file, rows)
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
                self.assertIn(expected_error, result.stderr)

    def test_rejects_missing_or_empty_bam_and_index(self):
        for missing_suffix in (".bam", ".bam.bai"):
            with self.subTest(missing_suffix=missing_suffix), tempfile.TemporaryDirectory() as tmpdir:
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
                target = input_dir / f"{SAMPLES[0]['srr']}{missing_suffix}"
                target.write_bytes(b"")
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
                self.assertIn("missing or empty", result.stderr)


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
        (output_dir / "expected_comps.original.txt").write_text(EXPECTED_COMPARISONS)
        (expression / "groups.original.txt").write_text(expected_groups)
        (expression / "comps.original.txt").write_text(EXPECTED_COMPARISONS)
        write_samples(output_dir / "samples.altanalyze.tsv")
        sample_names = [f"{row['sample']}.bed" for row in SAMPLES]
        values = "\t".join(str(index) for index in range(1, len(SAMPLES) + 1))
        matrix = expression / "counts.original.pruned.txt"
        matrix.write_text(
            "UID\t" + "\t".join(sample_names) + "\n"
            "ENSG00000000457:E12.1-E13.1\t" + values + "\n"
        )
        events = (
            alternative / "Hs_RNASeq_top_alt_junctions-PSI_EventAnnotation.txt"
        )
        events.write_text(
            "UID\tdPSI\tadjp\tEventAnnotation\t"
            + "\t".join(sample_names)
            + "\n"
            "ENSG00000000457:E12.1-E13.1|x\t0.25\t0.01\tcassette-exon\t"
            + "\t".join("0.5" for _ in SAMPLES) + "\n"
        )
        write_comparison_outputs(alternative)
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
                    "24",
                    "--expected-comparisons",
                    "6",
                    "--qc-out",
                    str(qc_out),
                ],
                text=True,
                capture_output=True,
            )

            self.assertEqual(result.returncode, 0, result.stderr)
            qc = json.loads(qc_out.read_text())
            self.assertEqual(qc["status"], "PASS")
            self.assertEqual(qc["sample_count"], 24)
            self.assertEqual(qc["comparison_count"], 6)
            self.assertEqual(qc["group_count"], 12)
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
                    "24",
                    "--expected-comparisons",
                    "6",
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
            native_order = list(reversed(sample_names))
            (expression / "counts.original.pruned.txt").write_text(
                "UID\t" + "\t".join(native_order) + "\n"
                "ENSG00000000457:E12.1-E13.1\t"
                + "\t".join(str(index) for index in range(1, 25))
                + "\n"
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
                "cassette-exon\t"
                + "\t".join("0.5" for _ in SAMPLES)
                + "\n"
            )
            qc_out = output_dir / "altanalyze_qc.json"

            result = subprocess.run(
                [
                    sys.executable,
                    str(VALIDATE_SCRIPT),
                    "--output-dir",
                    str(output_dir),
                    "--expected-samples",
                    "24",
                    "--expected-comparisons",
                    "6",
                    "--qc-out",
                    str(qc_out),
                ],
                text=True,
                capture_output=True,
            )

            self.assertEqual(result.returncode, 0, result.stderr)
            qc = json.loads(qc_out.read_text())
            self.assertEqual(qc["status"], "PASS")
            self.assertEqual(qc["sample_count"], 24)

    def test_rejects_reversed_corin_dmso_comparison(self):
        self.assertTrue(VALIDATE_SCRIPT.is_file(), f"missing {VALIDATE_SCRIPT}")
        with tempfile.TemporaryDirectory() as tmpdir:
            output_dir = self.build_outputs(Path(tmpdir))
            expression = output_dir / "altanalyze_output" / "ExpressionInput"
            reversed_first = "2\t1\n" + "".join(
                f"{group_id}\t{group_id + 1}\n" for group_id in range(3, 12, 2)
            )
            (output_dir / "expected_comps.original.txt").write_text(reversed_first)
            (expression / "comps.original.txt").write_text(reversed_first)
            result = subprocess.run(
                [
                    sys.executable,
                    str(VALIDATE_SCRIPT),
                    "--output-dir",
                    str(output_dir),
                    "--expected-samples",
                    "24",
                    "--expected-comparisons",
                    "6",
                    "--qc-out",
                    str(output_dir / "altanalyze_qc.json"),
                ],
                text=True,
                capture_output=True,
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("direction must be CORIN first", result.stderr)

    def test_rejects_missing_comparison_specific_output(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            output_dir = self.build_outputs(Path(tmpdir))
            missing = (
                output_dir
                / "altanalyze_output"
                / "AltResults"
                / "AlternativeOutput"
                / "Events-dPSI_0.1_rawp"
                / "PSI.451Lu_corin_vs_451Lu_DMSO.txt"
            )
            missing.unlink()
            result = subprocess.run(
                [
                    sys.executable,
                    str(VALIDATE_SCRIPT),
                    "--output-dir",
                    str(output_dir),
                    "--expected-samples",
                    "24",
                    "--expected-comparisons",
                    "6",
                    "--qc-out",
                    str(output_dir / "altanalyze_qc.json"),
                ],
                text=True,
                capture_output=True,
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("comparison-specific", result.stderr)

    def test_rejects_stale_four_sample_groups(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            output_dir = self.build_outputs(Path(tmpdir))
            expression = output_dir / "altanalyze_output" / "ExpressionInput"
            four_groups = "".join(
                f"{row['sample']}.bed\t{row['group_id']}\t{row['group']}\n"
                for row in SAMPLES[:4]
            )
            (output_dir / "expected_groups.original.txt").write_text(four_groups)
            (expression / "groups.original.txt").write_text(four_groups)
            result = subprocess.run(
                [
                    sys.executable,
                    str(VALIDATE_SCRIPT),
                    "--output-dir",
                    str(output_dir),
                    "--expected-samples",
                    "24",
                    "--expected-comparisons",
                    "6",
                    "--qc-out",
                    str(output_dir / "altanalyze_qc.json"),
                ],
                text=True,
                capture_output=True,
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("expected 24", result.stderr)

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
                    "24",
                    "--expected-comparisons",
                    "6",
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

    def test_step_5_has_24_sample_resources_and_eight_core_template(self):
        protocol = (PROJECT_ROOT / "control" / "prototype.protocol").read_text()
        step = protocol.split("TASKDEF      = altanalyze-splicing INLINE", 1)[1]
        step = step.split("TASKDEF      =", 1)[0]
        self.assertRegex(step, r"(?m)^jobestimate\s*=\s*H12$")
        self.assertRegex(step, r"(?m)^gb_memory\s*=\s*32$")
        self.assertRegex(step, r"(?m)^processors\s*=\s*8$")
        template = (
            PROJECT_ROOT
            / "workflows"
            / "templates"
            / "altanalyze-splicing.template"
        ).read_text()
        self.assertRegex(template, r'(?m)^\s+"\$altanalyze" \\\n\s+8$')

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
            (fake_bin / "python").symlink_to(sys.executable)
            image.write_text("image\n")
            write_samples(sample_file)

            expected_groups = "".join(
                f"{row['sample']}.bed\t{row['group_id']}\t{row['group']}\n"
                for row in SAMPLES
            )
            (output_dir / "expected_groups.original.txt").write_text(expected_groups)
            (output_dir / "expected_comps.original.txt").write_text(EXPECTED_COMPARISONS)
            write_samples(output_dir / "samples.altanalyze.tsv")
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
            (expression / "comps.original.txt").write_text(EXPECTED_COMPARISONS)
            sample_names = [f"{row['sample']}.bed" for row in SAMPLES]
            native_order = list(reversed(sample_names))
            (expression / "counts.original.pruned.txt").write_text(
                "UID\t" + "\t".join(native_order) + "\n"
                "ENSG00000000457:E12.1-E13.1\t"
                + "\t".join(str(index) for index in range(1, 25))
                + "\n"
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
                "cassette-exon\t"
                + "\t".join("0.5" for _ in SAMPLES)
                + "\n"
            )
            write_comparison_outputs(alternative)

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
                    "8",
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

            changed_rows = [dict(row) for row in SAMPLES]
            changed_rows[0]["gsm"] = "GSM_CHANGED"
            write_samples(sample_file, changed_rows)
            mismatch = subprocess.run(
                [
                    "bash",
                    str(RUN_SCRIPT),
                    str(input_dir),
                    str(output_dir),
                    str(sample_file),
                    str(runtime_dir),
                    str(image),
                    "8",
                ],
                cwd=root,
                env=env,
                text=True,
                capture_output=True,
            )
            self.assertNotEqual(mismatch.returncode, 0)
            self.assertIn("active sample manifest", mismatch.stderr)
            self.assertFalse(invoked.exists(), "AltAnalyze was invoked for manifest mismatch")

    def test_core_runner_uses_explicit_groups_and_comparisons(self):
        self.assertTrue(CORE_SCRIPT.is_file(), f"missing {CORE_SCRIPT}")
        text = CORE_SCRIPT.read_text()
        self.assertIn("expected_groups.original.txt", text)
        self.assertIn("expected_comps.original.txt", text)
        self.assertIn("--groupdir", text)
        self.assertIn("--compdir", text)
        self.assertIn("|| return 1", text)
        self.assertIn("junction_beds", text)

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
            (fake_bin / "python").symlink_to(sys.executable)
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
(expression / "comps.original.txt").write_text(
    (output_dir / "expected_comps.original.txt").read_text()
)
(expression / "counts.original.pruned.txt").write_text(
    "UID\\t" + "\\t".join(sample_names) + "\\n"
    "ENSG00000000457:E12.1-E13.1\\t"
    + "\\t".join(str(index) for index in range(1, len(sample_names) + 1))
    + "\\n"
)
(events / "Hs_RNASeq_top_alt_junctions-PSI_EventAnnotation.txt").write_text(
    "UID\\tdPSI\\tadjp\\tEventAnnotation\\t"
    + "\\t".join(sample_names)
    + "\\n"
    "ENSG00000000457:E12.1-E13.1|x\\t0.25\\t0.01\\tcassette-exon\\t"
    + "\\t".join("0.5" for _ in sample_names) + "\\n"
)
group_labels = {}
for line in groups.splitlines():
    _, group_id, group_label = line.split("\\t")
    group_labels[group_id] = group_label
comparison_dir = events / "Events-dPSI_0.1_rawp"
comparison_dir.mkdir()
for line in (output_dir / "expected_comps.original.txt").read_text().splitlines():
    corin_group, dmso_group = line.split("\\t")
    path = comparison_dir / (
        f"PSI.{group_labels[corin_group]}_vs_{group_labels[dmso_group]}.txt"
    )
    path.write_text("UID\\tdPSI\\nGENE1:event-1\\t0.25\\n")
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
                    "8",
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
