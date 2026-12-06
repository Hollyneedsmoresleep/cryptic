#!/usr/bin/env python
"""Run SNAF with cell-line-specific class I HLA assignments."""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shutil
import sys
import tempfile
from collections import Counter
from dataclasses import dataclass
from pathlib import Path


LOCI = ("HLA-A", "HLA-B", "HLA-C")
CANDIDATE_COLUMNS = (
    "sample",
    "peptide",
    "uid",
    "junction_count",
    "phase",
    "evidences",
    "hla",
    "binding_affinity",
    "immunogenicity",
    "n_sample",
    "coord",
    "symbol",
)


@dataclass(frozen=True)
class HlaCall:
    sample: str
    loci: dict

    @property
    def alleles(self):
        return [allele for locus in LOCI for allele in self.loci[locus]]


@dataclass(frozen=True)
class ConsensusLocus:
    alleles: tuple
    support: int
    samples: tuple

    def as_dict(self):
        return {
            "alleles": list(self.alleles),
            "support": self.support,
            "samples": list(self.samples),
        }


@dataclass(frozen=True)
class HlaConsensus:
    loci: dict

    @property
    def alleles(self):
        return [allele for locus in LOCI for allele in self.loci[locus].alleles]

    def as_dict(self):
        return {locus: self.loci[locus].as_dict() for locus in LOCI}


def _validated_pair(payload, locus, sample):
    pair = payload.get(locus)
    if not isinstance(pair, list) or len(pair) != 2:
        raise ValueError(f"{sample}: {locus} must contain exactly two alleles")
    pattern = re.compile(rf"^{re.escape(locus)}\*[0-9]{{2,3}}:[0-9]{{2,3}}$")
    if any(not isinstance(allele, str) or not pattern.fullmatch(allele) for allele in pair):
        raise ValueError(f"{sample}: invalid {locus} allele pair")
    return tuple(pair)


def load_hla_calls(root: Path, sample_names: list[str]) -> dict[str, HlaCall]:
    root = Path(root)
    if len(sample_names) != len(set(sample_names)):
        raise ValueError("sample names must be unique")
    calls = {}
    for sample in sample_names:
        path = root / sample / "hla_call.json"
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError(f"missing HLA call for {sample}: {path}")
        try:
            payload = json.loads(path.read_text())
        except json.JSONDecodeError as exc:
            raise ValueError(f"invalid HLA call JSON for {sample}: {path}") from exc
        if not isinstance(payload, dict) or payload.get("sample") != sample:
            raise ValueError(f"HLA call sample does not match directory for {sample}")
        calls[sample] = HlaCall(
            sample=sample,
            loci={locus: _validated_pair(payload, locus, sample) for locus in LOCI},
        )
    return calls


def derive_consensus(
    calls: dict[str, HlaCall], min_support: int = 3
) -> HlaConsensus:
    if min_support < 1:
        raise ValueError("consensus minimum support must be positive")
    if not calls:
        raise ValueError("no HLA calls were provided")

    consensus = {}
    for locus in LOCI:
        canonical_pairs = {
            sample: tuple(sorted(call.loci[locus])) for sample, call in calls.items()
        }
        counts = Counter(canonical_pairs.values())
        pair, support = counts.most_common(1)[0]
        tied = [candidate for candidate, count in counts.items() if count == support]
        if support < min_support or len(tied) != 1:
            raise ValueError(
                f"{locus} has no unique allele pair with support >= {min_support}"
            )
        supporting_samples = tuple(
            sample for sample, candidate in canonical_pairs.items() if candidate == pair
        )
        consensus[locus] = ConsensusLocus(pair, support, supporting_samples)
    return HlaConsensus(consensus)


def align_hlas_to_matrix(
    matrix_columns: list[str],
    consensus: HlaConsensus,
    sample_names: list[str],
) -> list[list[str]]:
    normalized = [column[:-4] if column.endswith(".bed") else column for column in matrix_columns]
    if (
        len(normalized) != len(sample_names)
        or len(normalized) != len(set(normalized))
        or set(normalized) != set(sample_names)
    ):
        raise ValueError(
            "matrix columns and manifest samples must have exact one-to-one coverage"
        )
    return [list(consensus.alleles) for _ in matrix_columns]


def build_cell_line_hla_assignments(cohort, representatives, calls):
    cohort_by_sample = {}
    for row in cohort:
        sample = row["sample"]
        cell_line = row["cell_line"]
        if sample in cohort_by_sample:
            raise ValueError(f"duplicate cohort sample: {sample}")
        if not cell_line:
            raise ValueError(f"cohort sample has no cell line: {sample}")
        cohort_by_sample[sample] = cell_line

    representative_by_cell_line = {}
    for row in representatives:
        sample = row["sample"]
        cell_line = row["cell_line"]
        if cell_line in representative_by_cell_line:
            raise ValueError(f"multiple HLA representatives for cell line {cell_line}")
        if cohort_by_sample.get(sample) != cell_line:
            raise ValueError(
                f"HLA representative {sample} is not a cohort sample in {cell_line}"
            )
        representative_by_cell_line[cell_line] = sample

    missing_cell_lines = sorted(
        set(cohort_by_sample.values()).difference(representative_by_cell_line)
    )
    if missing_cell_lines:
        raise ValueError(
            "missing HLA representative for cell line(s): "
            + ", ".join(missing_cell_lines)
        )

    representative_samples = set(representative_by_cell_line.values())
    if set(calls) != representative_samples:
        raise ValueError("HLA calls do not exactly match the representative manifest")

    return {
        sample: list(calls[representative_by_cell_line[cell_line]].alleles)
        for sample, cell_line in cohort_by_sample.items()
    }


def align_hla_assignments_to_matrix(matrix_columns, assignments):
    normalized = [
        column[:-4] if column.endswith(".bed") else column for column in matrix_columns
    ]
    if (
        len(normalized) != len(assignments)
        or len(normalized) != len(set(normalized))
        or set(normalized) != set(assignments)
    ):
        raise ValueError(
            "matrix columns and HLA assignments must have exact one-to-one coverage"
        )
    return [list(assignments[sample]) for sample in normalized]


def _atomic_write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    handle = tempfile.NamedTemporaryFile(
        mode="w", dir=str(path.parent), prefix=f".{path.name}.", delete=False
    )
    temporary_path = Path(handle.name)
    try:
        with handle:
            handle.write(text)
        os.replace(str(temporary_path), str(path))
    finally:
        if temporary_path.exists():
            temporary_path.unlink()


def _load_sample_names(path):
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"missing or empty sample manifest: {path}")
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if "sample" not in (reader.fieldnames or []):
            raise ValueError("sample manifest is missing the sample column")
        names = [(row.get("sample") or "").strip() for row in reader]
    if not names or any(not sample for sample in names):
        raise ValueError("sample manifest contains no samples or a blank sample")
    if len(names) != len(set(names)):
        raise ValueError("sample manifest contains duplicate sample names")
    return names


def _load_sample_manifest(path):
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"missing or empty sample manifest: {path}")
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"sample", "cell_line"}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise ValueError(
                "sample manifest is missing column(s): " + ", ".join(sorted(missing))
            )
        rows = [
            {
                **row,
                "sample": (row.get("sample") or "").strip(),
                "cell_line": (row.get("cell_line") or "").strip(),
            }
            for row in reader
        ]
    if not rows or any(not row["sample"] or not row["cell_line"] for row in rows):
        raise ValueError("sample manifest contains no samples or a blank required field")
    samples = [row["sample"] for row in rows]
    if len(samples) != len(set(samples)):
        raise ValueError("sample manifest contains duplicate sample names")
    return rows


def _write_consensus(consensus, sample_names, min_support, output_dir):
    payload = {
        "alleles": consensus.alleles,
        "min_support": min_support,
        "sample_count": len(sample_names),
        "samples": sample_names,
        **consensus.as_dict(),
    }
    _atomic_write(
        output_dir / "consensus_hla.json",
        json.dumps(payload, indent=2, sort_keys=True) + "\n",
    )
    rows = ["locus\tallele1\tallele2\tsupport\tsamples"]
    for locus in LOCI:
        call = consensus.loci[locus]
        rows.append(
            "\t".join(
                (
                    locus,
                    call.alleles[0],
                    call.alleles[1],
                    str(call.support),
                    ",".join(call.samples),
                )
            )
        )
    _atomic_write(output_dir / "consensus_hla.tsv", "\n".join(rows) + "\n")
    return payload


def _write_hla_assignments(
    assignments, cohort, representatives, calls, output_dir
):
    representative_by_cell_line = {
        row["cell_line"]: row["sample"] for row in representatives
    }
    representative_payload = {}
    rows = ["cell_line\trepresentative_sample\tlocus\tallele1\tallele2"]
    for cell_line in sorted(representative_by_cell_line):
        sample = representative_by_cell_line[cell_line]
        call = calls[sample]
        representative_payload[cell_line] = {
            "sample": sample,
            "alleles": call.alleles,
            **{locus: list(call.loci[locus]) for locus in LOCI},
        }
        for locus in LOCI:
            rows.append(
                "\t".join((cell_line, sample, locus, *call.loci[locus]))
            )

    cohort_payload = {
        row["sample"]: {
            "cell_line": row["cell_line"],
            "representative_sample": representative_by_cell_line[row["cell_line"]],
            "alleles": assignments[row["sample"]],
        }
        for row in cohort
    }
    payload = {
        "cell_line_count": len(representative_payload),
        "sample_count": len(cohort_payload),
        "representatives": representative_payload,
        "samples": cohort_payload,
    }
    _atomic_write(
        output_dir / "hla_assignments.json",
        json.dumps(payload, indent=2, sort_keys=True) + "\n",
    )
    _atomic_write(output_dir / "hla_assignments.tsv", "\n".join(rows) + "\n")
    return payload


def _has_prediction_objects(query):
    if not hasattr(query, "results"):
        raise RuntimeError("SNAF query did not expose prediction results")
    results = query.results
    if not isinstance(results, (tuple, list)) or not results:
        raise RuntimeError("SNAF query returned an invalid results structure")
    candidates = results[0]
    if candidates is None:
        return False
    try:
        return any(candidate is not None for candidate in candidates)
    except TypeError as exc:
        raise RuntimeError("SNAF query returned non-iterable prediction results") from exc


def _write_empty_candidate_table(path):
    _atomic_write(path, "\t".join(CANDIDATE_COLUMNS) + "\n")


def _count_candidates(path):
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"missing or empty SNAF candidate table: {path}")
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration as exc:
            raise ValueError(f"SNAF candidate table has no header: {path}") from exc
        fixed_prefix = list(CANDIDATE_COLUMNS[:7])
        required_annotations = {"n_sample", "coord", "symbol"}
        if header[:7] != fixed_prefix or not required_annotations.issubset(header):
            raise ValueError(
                "SNAF candidate table has unexpected columns: " + ", ".join(header)
            )
        return sum(1 for row in reader if any(field.strip() for field in row))


def _require_path(path, description, executable=False):
    path = Path(path).resolve()
    exists = path.is_dir() if description == "SNAF data directory" else path.is_file()
    if not exists:
        raise FileNotFoundError(f"missing {description}: {path}")
    if path.is_file() and path.stat().st_size == 0:
        raise FileNotFoundError(f"empty {description}: {path}")
    if executable and not os.access(str(path), os.X_OK):
        raise PermissionError(f"{description} is not executable: {path}")
    return path


def _clear_managed_outputs(output_dir):
    for filename in (
        "consensus_hla.json",
        "consensus_hla.tsv",
        "hla_assignments.json",
        "hla_assignments.tsv",
        "after_prediction.p",
        "snaf_qc.json",
    ):
        path = output_dir / filename
        if path.is_symlink() or path.is_file():
            path.unlink()
        elif path.is_dir():
            shutil.rmtree(str(path))

    candidate_dir = output_dir / "T_candidates"
    if candidate_dir.is_symlink() or candidate_dir.is_file():
        candidate_dir.unlink()
    elif candidate_dir.is_dir():
        shutil.rmtree(str(candidate_dir))

    for pattern in ("frequency_stage*", "burden_stage*"):
        for path in output_dir.glob(pattern):
            if path.is_symlink() or path.is_file():
                path.unlink()
            elif path.is_dir():
                shutil.rmtree(str(path))


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--junction-matrix", required=True, type=Path)
    parser.add_argument("--optitype-dir", required=True, type=Path)
    parser.add_argument("--samples", required=True, type=Path)
    parser.add_argument("--optitype-samples", required=True, type=Path)
    parser.add_argument("--snaf-data", required=True, type=Path)
    parser.add_argument("--netmhcpan", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--cores", required=True, type=int)
    return parser.parse_args()


def run_snaf(args):
    if args.cores < 1:
        raise ValueError("cores must be positive")
    junction_matrix = _require_path(args.junction_matrix, "junction matrix")
    samples_path = _require_path(args.samples, "sample manifest")
    optitype_samples_path = _require_path(
        args.optitype_samples, "OptiType sample manifest"
    )
    optitype_dir = Path(args.optitype_dir).resolve()
    if not optitype_dir.is_dir():
        raise FileNotFoundError(f"missing OptiType output directory: {optitype_dir}")
    snaf_data = _require_path(args.snaf_data, "SNAF data directory")
    netmhcpan = _require_path(args.netmhcpan, "netMHCpan executable", executable=True)
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    _clear_managed_outputs(output_dir)
    (output_dir / "assets").mkdir(exist_ok=True)

    cohort = _load_sample_manifest(samples_path)
    representatives = _load_sample_manifest(optitype_samples_path)
    sample_names = [row["sample"] for row in cohort]
    representative_names = [row["sample"] for row in representatives]
    calls = load_hla_calls(optitype_dir, representative_names)
    assignments = build_cell_line_hla_assignments(cohort, representatives, calls)
    assignments_payload = _write_hla_assignments(
        assignments, cohort, representatives, calls, output_dir
    )

    import pandas as pd
    import snaf

    dataframe = pd.read_csv(str(junction_matrix), sep="\t", index_col=0)
    if dataframe.empty:
        raise ValueError("junction matrix contains no selected junctions")
    if dataframe.columns.empty:
        raise ValueError("junction matrix contains no sample columns")
    matrix_columns = [str(column) for column in dataframe.columns]
    hlas = align_hla_assignments_to_matrix(matrix_columns, assignments)

    previous_cwd = Path.cwd()
    try:
        os.chdir(str(output_dir))
        snaf.initialize(
            dataframe,
            db_dir=str(snaf_data),
            gtex_mode="count",
            software_path=str(netmhcpan),
            binding_method="netMHCpan",
            t_min=20,
            n_max=3,
        )
        query = snaf.JunctionCountMatrixQuery(
            dataframe, cores=args.cores, outdir=str(output_dir)
        )
        query.run(
            hlas=hlas,
            strict=False,
            outdir=str(output_dir),
            name="after_prediction.p",
        )

        prediction_path = output_dir / "after_prediction.p"
        if not prediction_path.is_file() or prediction_path.stat().st_size == 0:
            raise FileNotFoundError(
                f"missing or empty SNAF prediction pickle: {prediction_path}"
            )

        candidate_path = (
            output_dir / "T_candidates" / "T_antigen_candidates_all.txt"
        )
        zero_prediction_objects = not _has_prediction_objects(query)
        if zero_prediction_objects:
            candidate_path.parent.mkdir(parents=True, exist_ok=True)
            _write_empty_candidate_table(candidate_path)
        else:
            query.generate_results(path=str(prediction_path), outdir=str(output_dir))
            if not list(output_dir.rglob("frequency_stage*.txt")):
                raise FileNotFoundError("missing SNAF frequency_stage output")
            if not list(output_dir.rglob("burden_stage*.txt")):
                raise FileNotFoundError("missing SNAF burden_stage output")
        candidate_count = _count_candidates(candidate_path)
    finally:
        os.chdir(str(previous_cwd))

    qc = {
        "status": "PASS",
        "candidate_count": candidate_count,
        "hla_assignments": assignments_payload,
        "matrix_columns": matrix_columns,
        "matrix_junction_count": int(dataframe.shape[0]),
        "sample_count": len(sample_names),
        "zero_prediction_objects": zero_prediction_objects,
        "outputs": {
            "candidate_table": str(candidate_path),
            "prediction_pickle": str(prediction_path),
        },
    }
    _atomic_write(
        output_dir / "snaf_qc.json",
        json.dumps(qc, indent=2, sort_keys=True) + "\n",
    )
    return qc


def main():
    try:
        run_snaf(parse_args())
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
