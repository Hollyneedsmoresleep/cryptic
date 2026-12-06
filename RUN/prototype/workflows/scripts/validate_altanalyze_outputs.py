#!/usr/bin/env python
"""Validate the AltAnalyze junction matrix and differential-splicing output."""

import argparse
import csv
import json
import math
import sys
from pathlib import Path


EVENT_FILENAME = "Hs_RNASeq_top_alt_junctions-PSI_EventAnnotation.txt"
REQUIRED_EVENT_COLUMNS = {"UID", "dPSI", "EventAnnotation"}


def parse_args():
    parser = argparse.ArgumentParser(description="Validate AltAnalyze Step 5 outputs.")
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--expected-samples", required=True, type=int)
    parser.add_argument("--expected-comparisons", required=True, type=int)
    parser.add_argument("--qc-out", required=True, type=Path)
    return parser.parse_args()


def require_nonempty(path, label):
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"missing or empty {label}: {path}")


def validate_groups(output_dir, expected_samples):
    expected_path = output_dir / "expected_groups.original.txt"
    actual_path = (
        output_dir / "altanalyze_output" / "ExpressionInput" / "groups.original.txt"
    )
    require_nonempty(expected_path, "expected AltAnalyze groups file")
    require_nonempty(actual_path, "AltAnalyze groups file")
    expected_text = expected_path.read_text()
    actual_text = actual_path.read_text()
    if expected_text != actual_text:
        raise ValueError("AltAnalyze groups do not match the ordered sample manifest")
    names = [line.split("\t", 1)[0] for line in actual_text.splitlines() if line]
    if len(names) != expected_samples:
        raise ValueError(
            f"AltAnalyze groups contain {len(names)} samples; expected {expected_samples}"
        )
    if len(set(names)) != len(names):
        raise ValueError("AltAnalyze group sample names are not unique")
    return names


def validate_comparisons(output_dir, expected_comparisons):
    expected_path = output_dir / "expected_comps.original.txt"
    actual_path = (
        output_dir / "altanalyze_output" / "ExpressionInput" / "comps.original.txt"
    )
    manifest_path = output_dir / "samples.altanalyze.tsv"
    require_nonempty(expected_path, "expected AltAnalyze comparisons file")
    require_nonempty(actual_path, "AltAnalyze comparisons file")
    require_nonempty(manifest_path, "copied AltAnalyze sample manifest")

    expected_text = expected_path.read_text()
    actual_text = actual_path.read_text()
    if expected_text != actual_text:
        raise ValueError(
            "AltAnalyze comparisons do not match the approved CORIN-to-DMSO design"
        )

    comparisons = []
    for line_number, line in enumerate(actual_text.splitlines(), start=1):
        if not line:
            continue
        fields = line.split("\t")
        if len(fields) != 2 or not all(fields):
            raise ValueError(
                f"AltAnalyze comparison line {line_number} must contain two group IDs"
            )
        comparisons.append(tuple(fields))
    if len(comparisons) != expected_comparisons:
        raise ValueError(
            f"AltAnalyze has {len(comparisons)} comparisons; "
            f"expected {expected_comparisons}"
        )
    if len(set(comparisons)) != len(comparisons):
        raise ValueError("AltAnalyze comparisons are not unique")

    with manifest_path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"group_id", "group", "treatment", "cell_line"}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise ValueError(
                "copied AltAnalyze manifest is missing columns: "
                + ", ".join(sorted(missing))
            )
        group_design = {}
        for row in reader:
            design = (row["treatment"], row["cell_line"], row["group"])
            previous = group_design.setdefault(row["group_id"], design)
            if previous != design:
                raise ValueError(
                    f"AltAnalyze group {row['group_id']} has inconsistent design labels"
                )

    expected_group_count = expected_comparisons * 2
    if len(group_design) != expected_group_count:
        raise ValueError(
            f"AltAnalyze manifest has {len(group_design)} groups; "
            f"expected {expected_group_count}"
        )
    referenced_groups = {group_id for pair in comparisons for group_id in pair}
    if referenced_groups != set(group_design):
        missing = sorted(set(group_design).difference(referenced_groups))
        unexpected = sorted(referenced_groups.difference(group_design))
        raise ValueError(
            "AltAnalyze comparisons do not reference each manifest group exactly once; "
            f"missing={missing}, unexpected={unexpected}"
        )

    for corin_group, dmso_group in comparisons:
        if corin_group not in group_design or dmso_group not in group_design:
            raise ValueError(
                f"AltAnalyze comparison references an unknown group: "
                f"{corin_group} vs {dmso_group}"
            )
        corin_treatment, corin_cell_line, _ = group_design[corin_group]
        dmso_treatment, dmso_cell_line, _ = group_design[dmso_group]
        if corin_treatment != "corin" or dmso_treatment != "DMSO":
            raise ValueError(
                "AltAnalyze comparison direction must be CORIN first and DMSO second; "
                f"found {corin_group}({corin_treatment}) vs "
                f"{dmso_group}({dmso_treatment})"
            )
        if corin_cell_line != dmso_cell_line:
            raise ValueError(
                "AltAnalyze comparison crosses cell lines: "
                f"{corin_cell_line} vs {dmso_cell_line}"
            )
    return comparisons, group_design


def validate_comparison_outputs(output_dir, comparisons, group_design):
    comparison_dir = (
        output_dir
        / "altanalyze_output"
        / "AltResults"
        / "AlternativeOutput"
        / "Events-dPSI_0.1_rawp"
    )
    paths = []
    for corin_group, dmso_group in comparisons:
        corin_label = group_design[corin_group][2]
        dmso_label = group_design[dmso_group][2]
        path = comparison_dir / f"PSI.{corin_label}_vs_{dmso_label}.txt"
        require_nonempty(path, "AltAnalyze comparison-specific event table")
        paths.append(path)
    return paths


def validate_matrix(output_dir, expected_names):
    matrix_path = (
        output_dir
        / "altanalyze_output"
        / "ExpressionInput"
        / "counts.original.pruned.txt"
    )
    require_nonempty(matrix_path, "AltAnalyze junction-count matrix")
    junction_rows = 0
    nonzero_rows = 0
    with matrix_path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration as exc:
            raise ValueError("AltAnalyze junction-count matrix has no header") from exc
        if len(header) < 2:
            raise ValueError("AltAnalyze junction-count matrix has no sample columns")
        matrix_names = header[1:]
        if len(set(matrix_names)) != len(matrix_names):
            raise ValueError("AltAnalyze matrix sample columns are not unique")
        if set(matrix_names) != set(expected_names):
            missing = sorted(set(expected_names).difference(matrix_names))
            unexpected = sorted(set(matrix_names).difference(expected_names))
            raise ValueError(
                "AltAnalyze matrix sample columns do not match the groups file; "
                f"missing={missing}, unexpected={unexpected}"
            )
        for line_number, row in enumerate(reader, start=2):
            if not row or not any(row):
                continue
            if len(row) != len(header):
                raise ValueError(
                    f"AltAnalyze matrix row {line_number} has {len(row)} fields; "
                    f"expected {len(header)}"
                )
            values = []
            for value in row[1:]:
                try:
                    number = float(value)
                except ValueError as exc:
                    raise ValueError(
                        f"AltAnalyze matrix row {line_number} contains non-numeric counts"
                    ) from exc
                if not math.isfinite(number) or number < 0:
                    raise ValueError(
                        f"AltAnalyze matrix row {line_number} contains invalid counts"
                    )
                values.append(number)
            junction_rows += 1
            if any(value > 0 for value in values):
                nonzero_rows += 1
    if junction_rows == 0:
        raise ValueError("AltAnalyze junction-count matrix contains no junction rows")
    if nonzero_rows == 0:
        raise ValueError("AltAnalyze junction-count matrix contains no nonzero rows")
    return matrix_path, junction_rows, nonzero_rows


def validate_events(output_dir, expected_names):
    event_path = (
        output_dir
        / "altanalyze_output"
        / "AltResults"
        / "AlternativeOutput"
        / EVENT_FILENAME
    )
    require_nonempty(event_path, "AltAnalyze event table")
    with event_path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = reader.fieldnames or []
        missing = REQUIRED_EVENT_COLUMNS.difference(fieldnames)
        if missing:
            raise ValueError(
                "AltAnalyze event table is missing columns: "
                + ", ".join(sorted(missing))
            )
        missing_samples = set(expected_names).difference(fieldnames)
        if missing_samples:
            raise ValueError(
                "AltAnalyze event table is missing sample columns: "
                + ", ".join(sorted(missing_samples))
            )
        event_rows = sum(1 for row in reader if any(row.values()))
    if event_rows == 0:
        raise ValueError("AltAnalyze event table contains no differential-splicing events")
    return event_path, event_rows


def run(args):
    output_dir = args.output_dir.resolve()
    if args.expected_samples < 1:
        raise ValueError("--expected-samples must be positive")
    if args.expected_comparisons < 1:
        raise ValueError("--expected-comparisons must be positive")
    if not output_dir.is_dir():
        raise NotADirectoryError(f"AltAnalyze output directory does not exist: {output_dir}")

    sample_names = validate_groups(output_dir, args.expected_samples)
    comparisons, group_design = validate_comparisons(
        output_dir, args.expected_comparisons
    )
    comparison_paths = validate_comparison_outputs(
        output_dir, comparisons, group_design
    )
    matrix_path, junction_rows, nonzero_rows = validate_matrix(output_dir, sample_names)
    event_path, event_rows = validate_events(output_dir, sample_names)
    qc = {
        "status": "PASS",
        "sample_count": len(sample_names),
        "sample_names": sample_names,
        "comparison_count": len(comparisons),
        "group_count": len(group_design),
        "comparisons": [
            {"corin_group_id": corin, "dmso_group_id": dmso}
            for corin, dmso in comparisons
        ],
        "comparison_outputs": [str(path) for path in comparison_paths],
        "junction_rows": junction_rows,
        "nonzero_junction_rows": nonzero_rows,
        "event_rows": event_rows,
        "matrix": str(matrix_path),
        "event_table": str(event_path),
    }
    args.qc_out.parent.mkdir(parents=True, exist_ok=True)
    args.qc_out.write_text(json.dumps(qc, indent=2, sort_keys=True) + "\n")
    print(json.dumps(qc, sort_keys=True))


def main():
    try:
        run(parse_args())
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
