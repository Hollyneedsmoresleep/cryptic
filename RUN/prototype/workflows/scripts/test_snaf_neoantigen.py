#!/usr/bin/env python
import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
import types
import unittest
from pathlib import Path

from run_snaf_neoantigen import (
    align_hla_assignments_to_matrix,
    align_hlas_to_matrix,
    build_cell_line_hla_assignments,
    derive_consensus,
    load_hla_calls,
    run_snaf,
)


SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parents[1]
SNAF_PYTHON = PROJECT_ROOT / "tools" / "bin" / "snaf-python"


SAMPLES = [
    "01_SKMEL28_corin_1",
    "02_SKMEL28_DMSO_1",
    "03_SKMEL28_corin_2",
    "04_SKMEL28_DMSO_2",
]

CELL_LINES = {
    SAMPLES[0]: "SKMEL28-A",
    SAMPLES[1]: "SKMEL28-A",
    SAMPLES[2]: "SKMEL28-B",
    SAMPLES[3]: "SKMEL28-B",
}
REPRESENTATIVES = [SAMPLES[0], SAMPLES[2]]

DEFAULT_CALL = {
    "HLA-A": ["HLA-A*02:01", "HLA-A*03:01"],
    "HLA-B": ["HLA-B*07:02", "HLA-B*44:02"],
    "HLA-C": ["HLA-C*05:01", "HLA-C*07:02"],
}

SECOND_CALL = {
    "HLA-A": ["HLA-A*01:01", "HLA-A*24:02"],
    "HLA-B": ["HLA-B*08:01", "HLA-B*35:01"],
    "HLA-C": ["HLA-C*04:01", "HLA-C*07:01"],
}


class SnafRuntimeWrapperTests(unittest.TestCase):
    def test_stages_a_writable_snaf_package(self):
        with tempfile.TemporaryDirectory() as tempdir:
            working_dir = Path(tempdir)
            (working_dir / "assets").mkdir()
            command = (
                "from pathlib import Path; import snaf; "
                "package = Path(snaf.__file__).resolve().parent; "
                "(package / 'scratch').mkdir(exist_ok=True); "
                "print(package)"
            )
            completed = subprocess.run(
                [str(SNAF_PYTHON), "-c", command],
                cwd=str(working_dir),
                text=True,
                capture_output=True,
                check=False,
            )

        self.assertEqual(completed.returncode, 0, completed.stderr)
        package = completed.stdout.strip().splitlines()[-1]
        self.assertNotIn("/risapps/", package)


class SnafConsensusTests(unittest.TestCase):
    def setUp(self):
        self.tempdir = tempfile.TemporaryDirectory()
        self.root = Path(self.tempdir.name)

    def tearDown(self):
        self.tempdir.cleanup()

    def write_call(self, sample, overrides=None):
        payload = {
            "sample": sample,
            "objective": 1.0,
            "source_result": f"/{sample}_result.tsv",
            **DEFAULT_CALL,
        }
        if overrides:
            payload.update(overrides)
        sample_dir = self.root / sample
        sample_dir.mkdir(parents=True, exist_ok=True)
        (sample_dir / "hla_call.json").write_text(
            json.dumps(payload, indent=2, sort_keys=True) + "\n"
        )

    def write_default_cohort(self):
        for sample in SAMPLES:
            self.write_call(sample)

    def test_accepts_three_of_four_exact_pairs(self):
        self.write_default_cohort()
        self.write_call(
            SAMPLES[3],
            {"HLA-A": ["HLA-A*01:01", "HLA-A*24:02"]},
        )

        consensus = derive_consensus(load_hla_calls(self.root, SAMPLES))

        locus = consensus.as_dict()["HLA-A"]
        self.assertEqual(locus["alleles"], DEFAULT_CALL["HLA-A"])
        self.assertEqual(locus["support"], 3)
        self.assertEqual(locus["samples"], SAMPLES[:3])

    def test_rejects_two_two_split(self):
        for sample in SAMPLES[:2]:
            self.write_call(sample)
        for sample in SAMPLES[2:]:
            self.write_call(
                sample,
                {"HLA-A": ["HLA-A*01:01", "HLA-A*24:02"]},
            )

        with self.assertRaisesRegex(ValueError, "HLA-A.*support"):
            derive_consensus(load_hla_calls(self.root, SAMPLES))

    def test_pair_order_is_irrelevant(self):
        self.write_default_cohort()
        self.write_call(SAMPLES[3], {"HLA-B": list(reversed(DEFAULT_CALL["HLA-B"]))})

        consensus = derive_consensus(load_hla_calls(self.root, SAMPLES))

        locus = consensus.as_dict()["HLA-B"]
        self.assertEqual(locus["alleles"], DEFAULT_CALL["HLA-B"])
        self.assertEqual(locus["support"], 4)
        self.assertEqual(locus["samples"], SAMPLES)

    def test_preserves_homozygous_pair(self):
        homozygous = ["HLA-C*07:02", "HLA-C*07:02"]
        for sample in SAMPLES:
            self.write_call(sample, {"HLA-C": homozygous})

        consensus = derive_consensus(load_hla_calls(self.root, SAMPLES))

        self.assertEqual(consensus.as_dict()["HLA-C"]["alleles"], homozygous)
        self.assertEqual(consensus.alleles[-2:], homozygous)

    def test_rejects_missing_sample_call(self):
        for sample in SAMPLES[:3]:
            self.write_call(sample)

        with self.assertRaisesRegex(FileNotFoundError, SAMPLES[3]):
            load_hla_calls(self.root, SAMPLES)

    def test_aligns_consensus_to_native_matrix_columns(self):
        self.write_default_cohort()
        consensus = derive_consensus(load_hla_calls(self.root, SAMPLES))
        columns = [f"{SAMPLES[2]}.bed", f"{SAMPLES[0]}.bed", SAMPLES[3], SAMPLES[1]]

        hlas = align_hlas_to_matrix(columns, consensus, SAMPLES)

        self.assertEqual(len(hlas), 4)
        self.assertTrue(all(call == consensus.alleles for call in hlas))

    def test_rejects_unmapped_matrix_column(self):
        self.write_default_cohort()
        consensus = derive_consensus(load_hla_calls(self.root, SAMPLES))

        with self.assertRaisesRegex(ValueError, "one-to-one"):
            align_hlas_to_matrix([*SAMPLES[:3], "unexpected.bed"], consensus, SAMPLES)


class SnafCellLineAssignmentTests(unittest.TestCase):
    def setUp(self):
        self.tempdir = tempfile.TemporaryDirectory()
        self.root = Path(self.tempdir.name)
        for sample, calls in zip(REPRESENTATIVES, (DEFAULT_CALL, SECOND_CALL)):
            sample_dir = self.root / sample
            sample_dir.mkdir(parents=True)
            payload = {"sample": sample, **calls}
            (sample_dir / "hla_call.json").write_text(json.dumps(payload) + "\n")

    def tearDown(self):
        self.tempdir.cleanup()

    def test_maps_each_sample_to_its_cell_line_representative(self):
        cohort = [
            {"sample": sample, "cell_line": CELL_LINES[sample]} for sample in SAMPLES
        ]
        representatives = [
            {"sample": sample, "cell_line": CELL_LINES[sample]}
            for sample in REPRESENTATIVES
        ]
        calls = load_hla_calls(self.root, REPRESENTATIVES)

        assignments = build_cell_line_hla_assignments(
            cohort, representatives, calls
        )

        self.assertEqual(assignments[SAMPLES[0]], sum(DEFAULT_CALL.values(), []))
        self.assertEqual(assignments[SAMPLES[1]], sum(DEFAULT_CALL.values(), []))
        self.assertEqual(assignments[SAMPLES[2]], sum(SECOND_CALL.values(), []))
        self.assertEqual(assignments[SAMPLES[3]], sum(SECOND_CALL.values(), []))

    def test_aligns_cell_line_hla_calls_to_matrix_order(self):
        cohort = [
            {"sample": sample, "cell_line": CELL_LINES[sample]} for sample in SAMPLES
        ]
        representatives = [
            {"sample": sample, "cell_line": CELL_LINES[sample]}
            for sample in REPRESENTATIVES
        ]
        assignments = build_cell_line_hla_assignments(
            cohort, representatives, load_hla_calls(self.root, REPRESENTATIVES)
        )
        columns = [f"{SAMPLES[2]}.bed", f"{SAMPLES[0]}.bed", SAMPLES[3], SAMPLES[1]]

        hlas = align_hla_assignments_to_matrix(columns, assignments)

        self.assertEqual(
            hlas,
            [
                sum(SECOND_CALL.values(), []),
                sum(DEFAULT_CALL.values(), []),
                sum(SECOND_CALL.values(), []),
                sum(DEFAULT_CALL.values(), []),
            ],
        )

    def test_rejects_missing_cell_line_representative(self):
        cohort = [
            {"sample": sample, "cell_line": CELL_LINES[sample]} for sample in SAMPLES
        ]
        representatives = [
            {"sample": REPRESENTATIVES[0], "cell_line": CELL_LINES[REPRESENTATIVES[0]]}
        ]

        with self.assertRaisesRegex(ValueError, "representative.*SKMEL28-B"):
            build_cell_line_hla_assignments(
                cohort,
                representatives,
                load_hla_calls(self.root, [REPRESENTATIVES[0]]),
            )


class SnafOrchestrationTests(unittest.TestCase):
    def setUp(self):
        self.tempdir = tempfile.TemporaryDirectory()
        self.root = Path(self.tempdir.name)
        self.matrix = self.root / "corin_induced_junction_counts.tsv"
        self.matrix_columns = [
            f"{SAMPLES[2]}.bed",
            f"{SAMPLES[0]}.bed",
            f"{SAMPLES[3]}.bed",
            f"{SAMPLES[1]}.bed",
        ]
        self.matrix.write_text(
            "junction\t" + "\t".join(self.matrix_columns) + "\n"
            "ENSG00000000457:E12.1-E13.1\t71\t58\t92\t66\n"
        )
        self.samples = self.root / "samples.tsv"
        self.samples.write_text(
            "sample\tcell_line\tsrr\n"
            + "".join(
                f"{sample}\t{CELL_LINES[sample]}\tSRR{index}\n"
                for index, sample in enumerate(SAMPLES)
            )
        )
        self.optitype_samples = self.root / "optitype.samples.tsv"
        self.optitype_samples.write_text(
            "sample\tcell_line\tsrr\n"
            + "".join(
                f"{sample}\t{CELL_LINES[sample]}\tSRR{index}\n"
                for index, sample in enumerate(REPRESENTATIVES)
            )
        )
        self.optitype = self.root / "optitype"
        for sample, calls in zip(REPRESENTATIVES, (DEFAULT_CALL, SECOND_CALL)):
            sample_dir = self.optitype / sample
            sample_dir.mkdir(parents=True, exist_ok=True)
            payload = {
                "sample": sample,
                "objective": 1.0,
                "source_result": f"/{sample}_result.tsv",
                **calls,
            }
            (sample_dir / "hla_call.json").write_text(json.dumps(payload) + "\n")
        self.snaf_data = self.root / "snaf-data"
        self.snaf_data.mkdir()
        self.netmhcpan = self.root / "netMHCpan"
        self.netmhcpan.write_text("#!/bin/sh\nexit 0\n")
        self.netmhcpan.chmod(0o755)
        self.output = self.root / "output"
        self.previous_snaf = sys.modules.get("snaf")

    def tearDown(self):
        if self.previous_snaf is None:
            sys.modules.pop("snaf", None)
        else:
            sys.modules["snaf"] = self.previous_snaf
        self.tempdir.cleanup()

    def args(self):
        return argparse.Namespace(
            junction_matrix=self.matrix,
            optitype_dir=self.optitype,
            samples=self.samples,
            optitype_samples=self.optitype_samples,
            snaf_data=self.snaf_data,
            netmhcpan=self.netmhcpan,
            output_dir=self.output,
            cores=8,
        )

    def install_fake_snaf(self, zero_candidates=False, missing_outputs=()):
        record = {}
        output_root = self.output
        missing_outputs = set(missing_outputs)

        def initialize(df, **kwargs):
            record["initialize"] = {
                "columns": list(df.columns),
                "kwargs": kwargs,
                "cwd": os.getcwd(),
                "assets_exists": (output_root / "assets").is_dir(),
                "assignments_exist": (output_root / "hla_assignments.json").is_file(),
            }

        class FakeQuery:
            def __init__(self, df, cores, outdir):
                record["query"] = {
                    "columns": list(df.columns),
                    "cores": cores,
                    "outdir": str(outdir),
                }
                self.results = ([],)

            def run(self, hlas, strict, outdir, name):
                record["run"] = {
                    "hlas": hlas,
                    "strict": strict,
                    "outdir": str(outdir),
                    "name": name,
                }
                if "pickle" not in missing_outputs:
                    (Path(outdir) / name).write_bytes(b"fake-predictions")
                self.results = ([None],) if zero_candidates else ([object()],)

            def generate_results(self, path, outdir):
                record["generate_results"] = {
                    "path": str(path),
                    "outdir": str(outdir),
                }
                output_dir = Path(outdir)
                (output_dir / "frequency_stage0.txt").write_text("stage\tcount\n0\t1\n")
                (output_dir / "burden_stage0.txt").write_text("sample\tcount\nall\t1\n")
                if "candidate" not in missing_outputs:
                    candidates = output_dir / "T_candidates"
                    candidates.mkdir(parents=True, exist_ok=True)
                    (candidates / "T_antigen_candidates_all.txt").write_text(
                        "sample\tpeptide\tuid\tjunction_count\tphase\tevidences\thla\t"
                        "binding_affinity\timmunogenicity\tn_sample\tcoord\tsymbol\tin_db\n"
                        "all\tPEPTIDE\tuid1\t1\t0\tNA\tHLA-A*02:01\t50\tNA\t1\tNA\tGENE\tFalse\n"
                    )

        module = types.ModuleType("snaf")
        module.initialize = initialize
        module.JunctionCountMatrixQuery = FakeQuery
        sys.modules["snaf"] = module
        return record

    def test_initializes_managed_references_and_netmhcpan(self):
        record = self.install_fake_snaf()

        qc = run_snaf(self.args())

        initialized = record["initialize"]
        self.assertEqual(initialized["kwargs"]["db_dir"], str(self.snaf_data.resolve()))
        self.assertEqual(
            initialized["kwargs"]["software_path"], str(self.netmhcpan.resolve())
        )
        self.assertEqual(initialized["kwargs"]["gtex_mode"], "count")
        self.assertEqual(initialized["kwargs"]["binding_method"], "netMHCpan")
        self.assertEqual(initialized["kwargs"]["t_min"], 20)
        self.assertEqual(initialized["kwargs"]["n_max"], 3)
        self.assertEqual(initialized["cwd"], str(self.output.resolve()))
        self.assertTrue(initialized["assets_exists"])
        self.assertTrue(initialized["assignments_exist"])
        self.assertEqual(qc["status"], "PASS")

    def test_passes_hlas_in_matrix_order(self):
        record = self.install_fake_snaf()

        run_snaf(self.args())

        self.assertEqual(record["run"]["strict"], False)
        self.assertEqual(record["run"]["name"], "after_prediction.p")
        self.assertEqual(len(record["run"]["hlas"]), 4)
        self.assertEqual(
            record["run"]["hlas"],
            [
                sum(SECOND_CALL.values(), []),
                sum(DEFAULT_CALL.values(), []),
                sum(SECOND_CALL.values(), []),
                sum(DEFAULT_CALL.values(), []),
            ],
        )

    def test_requires_prediction_pickle_and_candidate_table(self):
        self.install_fake_snaf()

        qc = run_snaf(self.args())

        self.assertTrue((self.output / "after_prediction.p").is_file())
        self.assertTrue(
            (self.output / "T_candidates" / "T_antigen_candidates_all.txt").is_file()
        )
        self.assertEqual(qc["candidate_count"], 1)
        self.assertTrue((self.output / "snaf_qc.json").is_file())

    def test_records_valid_zero_candidates(self):
        record = self.install_fake_snaf(zero_candidates=True)

        qc = run_snaf(self.args())

        self.assertNotIn("generate_results", record)
        candidate_path = self.output / "T_candidates" / "T_antigen_candidates_all.txt"
        self.assertEqual(len(candidate_path.read_text().splitlines()), 1)
        self.assertEqual(qc["candidate_count"], 0)
        self.assertEqual(qc["status"], "PASS")

    def test_rejects_missing_outputs(self):
        for missing, expected in (("pickle", "after_prediction.p"), ("candidate", "candidate")):
            with self.subTest(missing=missing):
                if self.output.exists():
                    shutil.rmtree(str(self.output))
                self.install_fake_snaf(missing_outputs={missing})
                with self.assertRaisesRegex(FileNotFoundError, expected):
                    run_snaf(self.args())

    def test_does_not_accept_stale_managed_outputs(self):
        cases = (("pickle", "after_prediction.p"), ("candidate", "candidate"))
        for missing, expected in cases:
            with self.subTest(missing=missing):
                if self.output.exists():
                    shutil.rmtree(str(self.output))
                candidates = self.output / "T_candidates"
                candidates.mkdir(parents=True)
                (self.output / "after_prediction.p").write_bytes(b"stale-pickle")
                (self.output / "frequency_stage0.txt").write_text("stale\n")
                (self.output / "burden_stage0.txt").write_text("stale\n")
                (self.output / "keep.txt").write_text("unmanaged\n")
                (candidates / "T_antigen_candidates_all.txt").write_text(
                    "sample\tpeptide\tuid\tjunction_count\tphase\tevidences\thla\t"
                    "binding_affinity\timmunogenicity\tn_sample\tcoord\tsymbol\n"
                    "stale\tPEPTIDE\tuid\t1\t0\tNA\tHLA-A*02:01\t50\tNA\t1\tNA\tGENE\n"
                )
                self.install_fake_snaf(missing_outputs={missing})

                with self.assertRaisesRegex(FileNotFoundError, expected):
                    run_snaf(self.args())
                self.assertEqual(
                    (self.output / "keep.txt").read_text(), "unmanaged\n"
                )


if __name__ == "__main__":
    unittest.main()
