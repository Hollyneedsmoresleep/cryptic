#!/usr/bin/env python
import csv
import re
import unittest
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parents[1]
PROTOCOL_PATH = PROJECT_ROOT / "control" / "prototype.protocol"
CONFIG_PATH = PROJECT_ROOT / "control" / "prototype.config"
STEP6_TEMPLATE = PROJECT_ROOT / "workflows" / "templates" / "corin-junction-filter.template"
STEP7_TEMPLATE = PROJECT_ROOT / "workflows" / "templates" / "optitype-hla.template"
STEP8_TEMPLATE = PROJECT_ROOT / "workflows" / "templates" / "snaf-neoantigen.template"
ALTANALYZE_SAMPLES = PROJECT_ROOT / "control" / "prototype.altanalyze.samples"
OPTITYPE_SAMPLES = PROJECT_ROOT / "control" / "prototype.optitype.samples"


def protocol_text():
    return PROTOCOL_PATH.read_text()


def task_block(name):
    marker = f"TASKDEF      = {name} INLINE"
    text = protocol_text()
    if marker not in text:
        raise AssertionError(f"missing protocol task: {name}")
    block = text.split(marker, 1)[1]
    return block.split("TASKDEF      =", 1)[0]


def assignment(block, key):
    for line in block.splitlines():
        if "=" not in line:
            continue
        left, value = line.split("=", 1)
        if left.strip() == key:
            return value.strip()
    raise AssertionError(f"missing {key} in task block")


def config_keys():
    keys = set()
    for line in CONFIG_PATH.read_text().splitlines():
        if ":" in line and not line.lstrip().startswith("#"):
            keys.add(line.split(":", 1)[0].strip())
    return keys


class CorinSnafConfigurationTests(unittest.TestCase):
    def test_step_6_is_summary_after_altanalyze(self):
        text = protocol_text()
        self.assertIn("TASKDEF      = corin-junction-filter INLINE", text)
        self.assertLess(
            text.index("TASKDEF      = altanalyze-splicing INLINE"),
            text.index("TASKDEF      = corin-junction-filter INLINE"),
        )
        block = task_block("corin-junction-filter")
        self.assertEqual(assignment(block, "jobgeneration"), "summary")
        self.assertEqual(assignment(block, "inputdir"), "altanalyze-splicing")
        self.assertEqual(assignment(block, "submission_queue"), "medium")
        self.assertEqual(
            assignment(block, "sample_file"), "control/$PROJECT.altanalyze.samples"
        )

    def test_step_6_template_placeholders_have_configuration(self):
        self.assertTrue(STEP6_TEMPLATE.is_file(), f"missing {STEP6_TEMPLATE}")
        template = STEP6_TEMPLATE.read_text()
        placeholders = set(re.findall(r"\{([^{}]+)\}", template))
        builtins = {"inputdir", "outputdir", "project_root", "touch_output"}
        self.assertEqual(placeholders.difference(builtins | config_keys()), set())
        self.assertIn("altanalyze_samples", placeholders)
        self.assertIn("corin_min_delta_psi", placeholders)

    def test_step_6_template_requires_all_three_outputs(self):
        self.assertTrue(STEP6_TEMPLATE.is_file(), f"missing {STEP6_TEMPLATE}")
        template = STEP6_TEMPLATE.read_text()
        for filename in (
            "corin_induced_junction_counts.tsv",
            "corin_induced_events.tsv",
            "corin_filter_qc.json",
        ):
            self.assertIn(filename, template)
        nonempty_lines = [line.strip() for line in template.splitlines() if line.strip()]
        self.assertEqual(nonempty_lines[-1], "{touch_output}")

    def test_step_7_generates_one_representative_per_cell_line(self):
        text = protocol_text()
        self.assertIn("TASKDEF      = optitype-hla INLINE", text)
        self.assertLess(
            text.index("TASKDEF      = corin-junction-filter INLINE"),
            text.index("TASKDEF      = optitype-hla INLINE"),
        )
        block = task_block("optitype-hla")
        self.assertEqual(assignment(block, "jobgeneration"), "generate")
        self.assertEqual(assignment(block, "gb_memory"), "64")
        self.assertEqual(
            assignment(block, "sample_file"), "control/$PROJECT.optitype.samples"
        )
        self.assertEqual(assignment(block, "max_bolus"), "6")

        with ALTANALYZE_SAMPLES.open(newline="") as handle:
            cohort = list(csv.DictReader(handle, delimiter="\t"))
        with OPTITYPE_SAMPLES.open(newline="") as handle:
            representatives = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(cohort), 24)
        self.assertEqual(len(representatives), 6)
        self.assertEqual(
            sorted(row["cell_line"] for row in representatives),
            sorted(["451Lu", "1205Lu", "WM793", "SKMEL5", "SKMEL24", "SKMEL28"]),
        )
        self.assertEqual(
            {row["sample"] for row in representatives},
            {
                "01_451Lu_corin_1",
                "05_1205Lu_corin_1",
                "12_WM793_DMSO_2",
                "14_SKMEL5_DMSO_1",
                "19_SKMEL24_corin_2",
                "23_SKMEL28_corin_2",
            },
        )
        cohort_rows = {row["sample"]: row for row in cohort}
        for representative in representatives:
            self.assertEqual(representative, cohort_rows[representative["sample"]])

    def test_step_7_reads_paired_fastqs_from_step_2(self):
        block = task_block("optitype-hla")
        self.assertEqual(assignment(block, "inputdir"), "sra-fastq")
        self.assertTrue(STEP7_TEMPLATE.is_file(), f"missing {STEP7_TEMPLATE}")
        template = STEP7_TEMPLATE.read_text()
        self.assertIn(
            '"{inputdir}/{sample:srr}/fastq/{sample:srr}_1.fastq.gz"', template
        )
        self.assertIn(
            '"{inputdir}/{sample:srr}/fastq/{sample:srr}_2.fastq.gz"', template
        )
        self.assertIn("--rna", template)
        self.assertIn('--outdir "{outputdir}/{sample}"', template)
        self.assertIn('--prefix "{sample}"', template)

    def test_step_7_validates_normalized_outputs(self):
        self.assertTrue(STEP7_TEMPLATE.is_file(), f"missing {STEP7_TEMPLATE}")
        template = STEP7_TEMPLATE.read_text()
        self.assertIn("{sample}_result.tsv", template)
        self.assertIn("validate_optitype_result.py", template)
        self.assertIn("hla_call.json", template)
        self.assertIn("hla_call.tsv", template)
        nonempty_lines = [line.strip() for line in template.splitlines() if line.strip()]
        self.assertEqual(nonempty_lines[-1], "{touch_output}")

    def test_step_8_is_summary_after_optitype(self):
        text = protocol_text()
        self.assertIn("TASKDEF      = snaf-neoantigen INLINE", text)
        self.assertLess(
            text.index("TASKDEF      = optitype-hla INLINE"),
            text.index("TASKDEF      = snaf-neoantigen INLINE"),
        )
        block = task_block("snaf-neoantigen")
        self.assertEqual(assignment(block, "jobgeneration"), "summary")
        self.assertEqual(assignment(block, "inputdir"), "optitype-hla")
        self.assertEqual(assignment(block, "submission_queue"), "medium")
        self.assertEqual(assignment(block, "jobestimate"), "H12")
        self.assertEqual(assignment(block, "gb_memory"), "32")
        self.assertEqual(assignment(block, "processors"), "8")
        self.assertEqual(
            assignment(block, "sample_file"), "control/$PROJECT.altanalyze.samples"
        )

    def test_step_8_consumes_step_6_matrix(self):
        self.assertTrue(STEP8_TEMPLATE.is_file(), f"missing {STEP8_TEMPLATE}")
        template = STEP8_TEMPLATE.read_text()
        self.assertIn(
            '"{corin_filter_output}/corin_induced_junction_counts.tsv"', template
        )
        self.assertIn('--optitype-dir "{inputdir}"', template)
        self.assertIn('--samples "{altanalyze_samples}"', template)
        self.assertIn('--optitype-samples "{optitype_samples}"', template)

    def test_step_8_disables_hdf5_file_locking(self):
        self.assertTrue(STEP8_TEMPLATE.is_file(), f"missing {STEP8_TEMPLATE}")
        template = STEP8_TEMPLATE.read_text()
        export = "export HDF5_USE_FILE_LOCKING=FALSE"
        self.assertIn(export, template)
        self.assertLess(template.index(export), template.index('"{snaf_python}"'))

    def test_step_8_template_placeholders_have_configuration(self):
        self.assertTrue(STEP8_TEMPLATE.is_file(), f"missing {STEP8_TEMPLATE}")
        template = STEP8_TEMPLATE.read_text()
        placeholders = set(re.findall(r"\{([^{}]+)\}", template))
        builtins = {"inputdir", "outputdir", "project_root", "touch_output"}
        self.assertEqual(placeholders.difference(builtins | config_keys()), set())
        for key in (
            "corin_filter_output",
            "altanalyze_samples",
            "optitype_samples",
            "snaf_python",
            "snaf_data",
            "netmhcpan",
        ):
            self.assertIn(key, placeholders)

    def test_step_8_requires_hla_assignments_prediction_candidates_and_qc(self):
        self.assertTrue(STEP8_TEMPLATE.is_file(), f"missing {STEP8_TEMPLATE}")
        template = STEP8_TEMPLATE.read_text()
        for filename in (
            "hla_assignments.json",
            "hla_assignments.tsv",
            "after_prediction.p",
            "T_candidates/T_antigen_candidates_all.txt",
            "snaf_qc.json",
        ):
            self.assertIn(filename, template)
        nonempty_lines = [line.strip() for line in template.splitlines() if line.strip()]
        self.assertEqual(nonempty_lines[-1], "{touch_output}")


if __name__ == "__main__":
    unittest.main()
