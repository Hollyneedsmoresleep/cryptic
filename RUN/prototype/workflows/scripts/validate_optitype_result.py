#!/usr/bin/env python
"""Validate and normalize one OptiType HLA class I result."""

import argparse
import csv
import json
import math
import os
import re
import shutil
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path


REQUIRED_COLUMNS = {"A1", "A2", "B1", "B2", "C1", "C2", "Objective"}
ALLELE_PATTERN = re.compile(r"^(?:HLA-)?([ABC])\*([0-9]{2,3}:[0-9]{2,3})$")


@dataclass(frozen=True)
class HlaCall:
    sample: str
    hla_a: tuple
    hla_b: tuple
    hla_c: tuple
    objective: float
    source_result: str

    def as_dict(self):
        return {
            "sample": self.sample,
            "HLA-A": list(self.hla_a),
            "HLA-B": list(self.hla_b),
            "HLA-C": list(self.hla_c),
            "objective": self.objective,
            "source_result": self.source_result,
        }


def parse_args():
    parser = argparse.ArgumentParser(description="Normalize one OptiType result.")
    parser.add_argument("--result", required=True, type=Path)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--output-dir", required=True, type=Path)
    return parser.parse_args()


def normalize_allele(locus, value):
    locus = locus.upper()
    if locus not in {"A", "B", "C"}:
        raise ValueError(f"unsupported HLA locus: {locus}")
    text = (value or "").strip().upper()
    match = ALLELE_PATTERN.fullmatch(text)
    if not match:
        raise ValueError(f"invalid HLA allele for locus {locus}: {value}")
    observed_locus, allele = match.groups()
    if observed_locus != locus:
        raise ValueError(f"HLA allele {value} does not match locus {locus}")
    return f"HLA-{locus}*{allele}"


def parse_optitype_result(path, sample):
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"missing or empty OptiType result: {path}")
    if not sample.strip():
        raise ValueError("sample name must not be empty")
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = reader.fieldnames or []
        missing = REQUIRED_COLUMNS.difference(fieldnames)
        if missing:
            raise ValueError(
                "OptiType result is missing columns: " + ", ".join(sorted(missing))
            )
        try:
            row = next(reader)
        except StopIteration as exc:
            raise ValueError("OptiType result contains no call rows") from exc

    try:
        objective = float((row.get("Objective") or "").strip())
    except ValueError as exc:
        raise ValueError("OptiType Objective must be finite numeric") from exc
    if not math.isfinite(objective):
        raise ValueError("OptiType Objective must be finite numeric")

    return HlaCall(
        sample=sample.strip(),
        hla_a=(normalize_allele("A", row["A1"]), normalize_allele("A", row["A2"])),
        hla_b=(normalize_allele("B", row["B1"]), normalize_allele("B", row["B2"])),
        hla_c=(normalize_allele("C", row["C1"]), normalize_allele("C", row["C2"])),
        objective=objective,
        source_result=str(path.resolve()),
    )


def write_call(call, output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=".optitype-call.", dir=str(output_dir)))
    try:
        json_path = staging / "hla_call.json"
        tsv_path = staging / "hla_call.tsv"
        payload = call.as_dict()
        json_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
        with tsv_path.open("w", newline="") as handle:
            fieldnames = [
                "sample",
                "A1",
                "A2",
                "B1",
                "B2",
                "C1",
                "C2",
                "objective",
                "source_result",
            ]
            writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
            writer.writeheader()
            writer.writerow(
                {
                    "sample": call.sample,
                    "A1": call.hla_a[0],
                    "A2": call.hla_a[1],
                    "B1": call.hla_b[0],
                    "B2": call.hla_b[1],
                    "C1": call.hla_c[0],
                    "C2": call.hla_c[1],
                    "objective": call.objective,
                    "source_result": call.source_result,
                }
            )
        os.replace(str(json_path), str(output_dir / "hla_call.json"))
        os.replace(str(tsv_path), str(output_dir / "hla_call.tsv"))
    finally:
        shutil.rmtree(str(staging), ignore_errors=True)


def main():
    try:
        args = parse_args()
        call = parse_optitype_result(args.result, args.sample)
        write_call(call, args.output_dir.resolve())
        print(json.dumps(call.as_dict(), sort_keys=True))
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
