#!/usr/bin/env python
"""Prepare an ordered AltAnalyze BAM directory from STAR outputs."""

import argparse
import csv
import shutil
import sys
from pathlib import Path


REQUIRED_COLUMNS = {
    "sample",
    "cell_line",
    "group_id",
    "group",
    "treatment",
    "replicate",
    "srr",
    "gsm",
}
CELL_LINES = ("451Lu", "1205Lu", "WM793", "SKMEL5", "SKMEL24", "SKMEL28")
EXPECTED_SAMPLE_COUNT = 24
EXPECTED_COMPARISONS = tuple((str(index), str(index + 1)) for index in range(1, 12, 2))


def parse_args():
    parser = argparse.ArgumentParser(
        description="Link STAR BAMs under ordered names required by AltAnalyze."
    )
    parser.add_argument("--input-dir", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--samples", required=True, type=Path)
    return parser.parse_args()


def read_samples(path):
    if not path.is_file():
        raise FileNotFoundError(f"sample manifest does not exist: {path}")
    with path.open(newline="") as handle:
        header = handle.readline()
        if not header:
            raise ValueError(f"sample manifest is empty: {path}")
        handle.seek(0)
        delimiter = "\t" if "\t" in header else ","
        reader = csv.DictReader(handle, delimiter=delimiter)
        missing = REQUIRED_COLUMNS.difference(reader.fieldnames or [])
        if missing:
            raise ValueError(
                "sample manifest is missing columns: " + ", ".join(sorted(missing))
            )
        rows = list(reader)

    if len(rows) != EXPECTED_SAMPLE_COUNT:
        raise ValueError(
            f"AltAnalyze Step 5 requires exactly {EXPECTED_SAMPLE_COUNT} samples; "
            f"found {len(rows)}"
        )
    if len({row["sample"] for row in rows}) != len(rows):
        raise ValueError("sample names must be unique")
    if len({row["srr"] for row in rows}) != len(rows):
        raise ValueError("SRR accessions must be unique")
    if len({row["gsm"] for row in rows}) != len(rows):
        raise ValueError("GSM accessions must be unique")

    for cell_index, cell_line in enumerate(CELL_LINES):
        corin_group_id = str(2 * cell_index + 1)
        dmso_group_id = str(2 * cell_index + 2)
        expected_rows = (
            ("corin", "1", corin_group_id),
            ("DMSO", "1", dmso_group_id),
            ("corin", "2", corin_group_id),
            ("DMSO", "2", dmso_group_id),
        )
        for offset, (treatment, replicate, group_id) in enumerate(expected_rows):
            row_index = cell_index * 4 + offset
            row = rows[row_index]
            expected_sample = (
                f"{row_index + 1:02d}_{cell_line}_{treatment}_{replicate}"
            )
            expected = {
                "sample": expected_sample,
                "cell_line": cell_line,
                "group_id": group_id,
                "group": f"{cell_line}_{treatment}",
                "treatment": treatment,
                "replicate": replicate,
            }
            mismatches = [
                f"{key}={row[key]!r} (expected {value!r})"
                for key, value in expected.items()
                if row[key] != value
            ]
            if mismatches:
                raise ValueError(
                    "sample manifest does not match the approved 24-sample "
                    f"cohort design at row {row_index + 2}: "
                    + "; ".join(mismatches)
                )
    return rows


def require_nonempty(path, label):
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"missing or empty {label}: {path}")


def ensure_symlink(link, target):
    if link.is_symlink():
        if link.resolve() == target.resolve():
            return
        raise FileExistsError(f"existing symlink points to the wrong file: {link}")
    if link.exists():
        raise FileExistsError(f"refusing to replace existing path: {link}")
    link.symlink_to(target.resolve())


def run(args):
    input_dir = args.input_dir.resolve()
    output_dir = args.output_dir.resolve()
    if not input_dir.is_dir():
        raise NotADirectoryError(f"STAR input directory does not exist: {input_dir}")
    if not output_dir.is_dir():
        raise NotADirectoryError(f"AltAnalyze output directory does not exist: {output_dir}")
    for generated in (
        output_dir / "altanalyze_output",
        output_dir / "bed",
        output_dir / "bam",
    ):
        if generated.exists():
            raise FileExistsError(
                f"refusing to overwrite prior AltAnalyze output: {generated}"
            )

    rows = read_samples(args.samples)
    bam_dir = output_dir / "bam"
    bam_dir.mkdir(exist_ok=True)
    group_lines = []
    for row in rows:
        source_bam = input_dir / f"{row['srr']}.bam"
        source_bai = input_dir / f"{row['srr']}.bam.bai"
        require_nonempty(source_bam, "STAR BAM")
        require_nonempty(source_bai, "STAR BAM index")
        ensure_symlink(bam_dir / f"{row['sample']}.bam", source_bam)
        ensure_symlink(bam_dir / f"{row['sample']}.bam.bai", source_bai)
        group_lines.append(
            f"{row['sample']}.bed\t{row['group_id']}\t{row['group']}\n"
        )

    (output_dir / "expected_groups.original.txt").write_text("".join(group_lines))
    (output_dir / "expected_comps.original.txt").write_text(
        "".join(f"{corin}\t{dmso}\n" for corin, dmso in EXPECTED_COMPARISONS)
    )
    shutil.copyfile(args.samples, output_dir / "samples.altanalyze.tsv")
    print(f"Prepared {len(rows)} ordered BAMs in {bam_dir}")


def main():
    try:
        run(parse_args())
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
