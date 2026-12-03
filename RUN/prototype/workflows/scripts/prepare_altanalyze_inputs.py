#!/usr/bin/env python
"""Prepare an ordered AltAnalyze BAM directory from STAR outputs."""

import argparse
import csv
import shutil
import sys
from pathlib import Path


REQUIRED_COLUMNS = {
    "sample",
    "group_id",
    "group",
    "treatment",
    "replicate",
    "srr",
    "gsm",
}
EXPECTED_GROUPS = [("1", "exp"), ("2", "ctl"), ("1", "exp"), ("2", "ctl")]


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

    if len(rows) != 4:
        raise ValueError(f"AltAnalyze Step 5 requires exactly 4 samples; found {len(rows)}")
    if len({row["sample"] for row in rows}) != len(rows):
        raise ValueError("sample names must be unique")
    if len({row["srr"] for row in rows}) != len(rows):
        raise ValueError("SRR accessions must be unique")
    if [row["sample"] for row in rows] != sorted(row["sample"] for row in rows):
        raise ValueError("samples must be ordered by the numeric sample-name prefix")

    groups = [(row["group_id"], row["group"]) for row in rows]
    if groups != EXPECTED_GROUPS:
        raise ValueError(
            "AltAnalyze samples must alternate 1/exp and 2/ctl in sorted order"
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
    for generated in (output_dir / "altanalyze_output", output_dir / "bed"):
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
