#!/usr/bin/env python
"""Select reproducible CORIN-induced AltAnalyze junctions for SNAF."""

import argparse
import csv
import json
import math
import os
import shutil
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path


EVENT_FILENAME = "Hs_RNASeq_top_alt_junctions-PSI_EventAnnotation.txt"
MISSING_PSI = {"", "na", "n/a", "nan"}
EXPECTED_CELL_LINES = ("451Lu", "1205Lu", "WM793", "SKMEL5", "SKMEL24", "SKMEL28")
REQUIRED_SAMPLE_COLUMNS = {"sample", "cell_line", "treatment", "replicate"}


@dataclass(frozen=True)
class CellLineConditions:
    cell_line: str
    corin_samples: tuple
    dmso_samples: tuple


@dataclass(frozen=True)
class SampleConditions:
    sample_names: tuple
    comparisons: tuple

    @property
    def cell_lines(self):
        return tuple(comparison.cell_line for comparison in self.comparisons)


@dataclass(frozen=True)
class CellLineEventStats:
    cell_line: str
    corin_mean: float
    dmso_mean: float
    delta_psi: float
    evaluable: bool
    passes: bool


@dataclass(frozen=True)
class SelectedEvent:
    junction: str
    source_row: dict
    cell_line_stats: tuple

    @property
    def passing_cell_lines(self):
        return tuple(stat.cell_line for stat in self.cell_line_stats if stat.passes)


@dataclass(frozen=True)
class FilterResult:
    sample_order: tuple
    selected_count: int
    excluded_missing_psi_count: int


class SelectedEventList(list):
    def __init__(
        self,
        values,
        source_fieldnames,
        input_event_count,
        excluded_missing,
        events_with_missing,
        cell_lines,
    ):
        super().__init__(values)
        self.source_fieldnames = list(source_fieldnames)
        self.input_event_count = input_event_count
        self.excluded_missing_psi_count = excluded_missing
        self.events_with_missing_psi_count = events_with_missing
        self.cell_lines = tuple(cell_lines)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Filter AltAnalyze events for replicate-consistent CORIN induction."
    )
    parser.add_argument("--altanalyze-dir", required=True, type=Path)
    parser.add_argument("--samples", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--min-delta-psi", type=float, default=0.10)
    return parser.parse_args()


def _normalize_sample_name(value):
    return value[:-4] if value.endswith(".bed") else value


def _open_dict_reader(path):
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"missing or empty input: {path}")
    handle = path.open(newline="")
    first_line = handle.readline()
    handle.seek(0)
    delimiter = "\t" if "\t" in first_line else ","
    return handle, csv.DictReader(handle, delimiter=delimiter)


def read_sample_conditions(path):
    handle, reader = _open_dict_reader(path)
    try:
        fieldnames = reader.fieldnames or []
        missing = REQUIRED_SAMPLE_COLUMNS.difference(fieldnames)
        if missing:
            raise ValueError(
                "sample manifest is missing columns: " + ", ".join(sorted(missing))
            )
        rows = list(reader)
    finally:
        handle.close()

    if len(rows) != 24:
        raise ValueError(f"CORIN filtering requires exactly 24 samples; found {len(rows)}")
    names = [row["sample"].strip() for row in rows]
    if any(not name for name in names) or len(set(names)) != 24:
        raise ValueError("sample manifest must contain 24 unique sample names")

    observed_cell_lines = {row["cell_line"].strip() for row in rows}
    if observed_cell_lines != set(EXPECTED_CELL_LINES):
        raise ValueError(
            "sample manifest cell lines do not match the expected cohort; "
            f"observed={sorted(observed_cell_lines)}, expected={list(EXPECTED_CELL_LINES)}"
        )

    by_condition = {}
    for row in rows:
        sample = row["sample"].strip()
        cell_line = row["cell_line"].strip()
        treatment = row["treatment"].strip().lower()
        replicate = row["replicate"].strip()
        if treatment not in {"corin", "dmso"}:
            raise ValueError(f"invalid treatment for sample {sample}: {treatment}")
        if replicate not in {"1", "2"}:
            raise ValueError(f"invalid replicate for sample {sample}: {replicate}")
        key = (cell_line, treatment, replicate)
        if key in by_condition:
            raise ValueError(
                "duplicate cell-line/treatment/replicate combination: "
                f"{cell_line}/{treatment}/{replicate}"
            )
        by_condition[key] = sample

    comparisons = []
    for cell_line in EXPECTED_CELL_LINES:
        expected_keys = [
            (cell_line, "corin", "1"),
            (cell_line, "corin", "2"),
            (cell_line, "dmso", "1"),
            (cell_line, "dmso", "2"),
        ]
        missing_keys = [key for key in expected_keys if key not in by_condition]
        if missing_keys:
            raise ValueError(
                f"missing cell-line/treatment/replicate combinations: {missing_keys}"
            )
        comparisons.append(
            CellLineConditions(
                cell_line,
                (
                    by_condition[(cell_line, "corin", "1")],
                    by_condition[(cell_line, "corin", "2")],
                ),
                (
                    by_condition[(cell_line, "dmso", "1")],
                    by_condition[(cell_line, "dmso", "2")],
                ),
            )
        )
    return SampleConditions(tuple(names), tuple(comparisons))


def _sample_column_map(fieldnames, expected_samples, label):
    mapping = {}
    for column in fieldnames:
        normalized = _normalize_sample_name(column)
        if normalized in expected_samples:
            if normalized in mapping:
                raise ValueError(f"{label} contains duplicate sample column: {normalized}")
            mapping[normalized] = column
    missing = sorted(set(expected_samples).difference(mapping))
    if missing:
        raise ValueError(f"{label} sample columns do not match the manifest; missing={missing}")
    return mapping


def _parse_psi(value, junction, sample):
    text = (value or "").strip()
    if text.lower() in MISSING_PSI:
        return None
    try:
        number = float(text)
    except ValueError as exc:
        raise ValueError(
            f"invalid PSI for junction {junction}, sample {sample}: {text}"
        ) from exc
    if not math.isfinite(number) or number < 0 or number > 1:
        raise ValueError(
            f"invalid PSI for junction {junction}, sample {sample}: {text}"
        )
    return number


def select_corin_events(event_path, conditions, min_delta_psi):
    if not math.isfinite(min_delta_psi) or min_delta_psi < 0:
        raise ValueError("--min-delta-psi must be a finite non-negative number")
    handle, reader = _open_dict_reader(event_path)
    try:
        fieldnames = reader.fieldnames or []
        if "Examined-Junction" not in fieldnames:
            raise ValueError("AltAnalyze event table is missing Examined-Junction")
        sample_columns = _sample_column_map(
            fieldnames, conditions.sample_names, "event table"
        )
        selected = []
        selected_ids = set()
        input_event_count = 0
        excluded_missing = 0
        events_with_missing = 0
        for line_number, row in enumerate(reader, start=2):
            if not row or not any((value or "").strip() for value in row.values()):
                continue
            input_event_count += 1
            junction = (row.get("Examined-Junction") or "").strip()
            if not junction:
                raise ValueError(f"event table row {line_number} has no Examined-Junction")
            values = {}
            missing_psi = False
            for sample in conditions.sample_names:
                value = _parse_psi(row.get(sample_columns[sample]), junction, sample)
                if value is None:
                    missing_psi = True
                values[sample] = value
            if missing_psi:
                events_with_missing += 1
            cell_line_stats = []
            for comparison in conditions.comparisons:
                corin_values = [values[sample] for sample in comparison.corin_samples]
                dmso_values = [values[sample] for sample in comparison.dmso_samples]
                if any(value is None for value in corin_values + dmso_values):
                    cell_line_stats.append(
                        CellLineEventStats(
                            comparison.cell_line,
                            None,
                            None,
                            None,
                            False,
                            False,
                        )
                    )
                    continue
                corin_mean = sum(corin_values) / len(corin_values)
                dmso_mean = sum(dmso_values) / len(dmso_values)
                delta = corin_mean - dmso_mean
                passes = delta >= min_delta_psi and min(corin_values) > max(dmso_values)
                cell_line_stats.append(
                    CellLineEventStats(
                        comparison.cell_line,
                        corin_mean,
                        dmso_mean,
                        delta,
                        True,
                        passes,
                    )
                )
            if not any(stat.evaluable for stat in cell_line_stats):
                excluded_missing += 1
            if any(stat.passes for stat in cell_line_stats):
                if junction in selected_ids:
                    raise ValueError(f"duplicate selected junction in event table: {junction}")
                selected_ids.add(junction)
                selected.append(SelectedEvent(junction, dict(row), tuple(cell_line_stats)))
    finally:
        handle.close()

    if not selected:
        raise ValueError("CORIN junction filter selected zero events")
    return SelectedEventList(
        selected,
        fieldnames,
        input_event_count=input_event_count,
        excluded_missing=excluded_missing,
        events_with_missing=events_with_missing,
        cell_lines=conditions.cell_lines,
    )


def _read_selected_matrix_rows(matrix_path, selected_ids, expected_samples):
    handle, reader = _open_dict_reader(matrix_path)
    try:
        fieldnames = reader.fieldnames or []
        if len(fieldnames) < 2:
            raise ValueError("junction-count matrix has no sample columns")
        id_column = fieldnames[0]
        matrix_columns = fieldnames[1:]
        normalized = [_normalize_sample_name(column) for column in matrix_columns]
        if len(set(normalized)) != len(normalized) or set(normalized) != set(expected_samples):
            raise ValueError(
                "matrix sample columns do not match the manifest; "
                f"observed={normalized}, expected={list(expected_samples)}"
            )
        seen = set()
        selected_rows = {}
        for line_number, row in enumerate(reader, start=2):
            if not row or not any((value or "").strip() for value in row.values()):
                continue
            junction = (row.get(id_column) or "").strip()
            if not junction:
                raise ValueError(f"matrix row {line_number} has no junction identifier")
            if junction in seen:
                raise ValueError(f"duplicate matrix junction: {junction}")
            seen.add(junction)
            if junction in selected_ids:
                selected_rows[junction] = dict(row)
    finally:
        handle.close()
    missing = sorted(selected_ids.difference(selected_rows))
    if missing:
        raise ValueError(f"selected junctions are missing from the count matrix: {missing}")
    return id_column, matrix_columns, selected_rows


def _write_dict_rows(path, fieldnames, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def _format_number(value):
    if value is None:
        return "NA"
    return f"{value:.12g}"


def write_filtered_outputs(matrix_path, selected, sample_order, output_dir, min_delta_psi=0.10):
    selected_ids = {event.junction for event in selected}
    id_column, matrix_columns, matrix_rows = _read_selected_matrix_rows(
        matrix_path, selected_ids, sample_order
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=".corin-filter.", dir=str(output_dir)))
    try:
        count_path = staging / "corin_induced_junction_counts.tsv"
        event_path = staging / "corin_induced_events.tsv"
        qc_path = staging / "corin_filter_qc.json"

        _write_dict_rows(
            count_path,
            [id_column, *matrix_columns],
            [matrix_rows[event.junction] for event in selected],
        )
        event_fields = list(selected.source_fieldnames)
        annotation_fields = ["passing_cell_lines", "passing_cell_line_count"]
        for cell_line in selected.cell_lines:
            annotation_fields.extend(
                [
                    f"{cell_line}_CORIN_mean_PSI",
                    f"{cell_line}_DMSO_mean_PSI",
                    f"{cell_line}_delta_PSI",
                    f"{cell_line}_evaluable",
                    f"{cell_line}_passes",
                ]
            )
        for field in annotation_fields:
            if field in event_fields:
                raise ValueError(f"event table already contains output column: {field}")
            event_fields.append(field)
        event_rows = []
        for event in selected:
            row = dict(event.source_row)
            row["passing_cell_lines"] = ";".join(event.passing_cell_lines)
            row["passing_cell_line_count"] = str(len(event.passing_cell_lines))
            for stat in event.cell_line_stats:
                row[f"{stat.cell_line}_CORIN_mean_PSI"] = _format_number(stat.corin_mean)
                row[f"{stat.cell_line}_DMSO_mean_PSI"] = _format_number(stat.dmso_mean)
                row[f"{stat.cell_line}_delta_PSI"] = _format_number(stat.delta_psi)
                row[f"{stat.cell_line}_evaluable"] = "1" if stat.evaluable else "0"
                row[f"{stat.cell_line}_passes"] = "1" if stat.passes else "0"
            event_rows.append(row)
        _write_dict_rows(event_path, event_fields, event_rows)

        selected_by_cell_line = {
            cell_line: sum(
                1
                for event in selected
                for stat in event.cell_line_stats
                if stat.cell_line == cell_line and stat.passes
            )
            for cell_line in selected.cell_lines
        }

        qc = {
            "status": "PASS",
            "min_delta_psi": min_delta_psi,
            "sample_count": len(matrix_columns),
            "sample_order": matrix_columns,
            "cell_line_count": len(selected.cell_lines),
            "cell_lines": list(selected.cell_lines),
            "input_event_count": selected.input_event_count,
            "events_with_missing_psi_count": selected.events_with_missing_psi_count,
            "excluded_missing_psi_count": selected.excluded_missing_psi_count,
            "selected_count": len(selected),
            "selected_by_cell_line": selected_by_cell_line,
            "selection_rule": (
                "union of cell lines with mean(CORIN PSI)-mean(DMSO PSI) >= threshold "
                "and min(CORIN PSI) > max(DMSO PSI); a cell line is evaluable only "
                "when all four PSI values are present"
            ),
            "matrix": str(matrix_path.resolve()),
        }
        qc_path.write_text(json.dumps(qc, indent=2, sort_keys=True) + "\n")

        for filename in (
            "corin_induced_junction_counts.tsv",
            "corin_induced_events.tsv",
            "corin_filter_qc.json",
        ):
            os.replace(str(staging / filename), str(output_dir / filename))
    finally:
        shutil.rmtree(str(staging), ignore_errors=True)
    return qc


def run(args):
    altanalyze_dir = args.altanalyze_dir.resolve()
    if not altanalyze_dir.is_dir():
        raise NotADirectoryError(f"AltAnalyze directory does not exist: {altanalyze_dir}")
    conditions = read_sample_conditions(args.samples)
    event_path = (
        altanalyze_dir
        / "altanalyze_output"
        / "AltResults"
        / "AlternativeOutput"
        / EVENT_FILENAME
    )
    matrix_path = (
        altanalyze_dir
        / "altanalyze_output"
        / "ExpressionInput"
        / "counts.original.pruned.txt"
    )
    selected = select_corin_events(event_path, conditions, args.min_delta_psi)
    qc = write_filtered_outputs(
        matrix_path,
        selected,
        conditions.sample_names,
        args.output_dir.resolve(),
        min_delta_psi=args.min_delta_psi,
    )
    print(json.dumps(qc, sort_keys=True))
    return FilterResult(
        tuple(qc["sample_order"]),
        qc["selected_count"],
        qc["excluded_missing_psi_count"],
    )


def main():
    try:
        run(parse_args())
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
