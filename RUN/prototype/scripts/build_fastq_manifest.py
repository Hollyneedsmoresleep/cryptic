#!/usr/bin/env python
import argparse
import csv
import pathlib
import re
import sys


FIELDS = [
    "run_accession",
    "url_1",
    "md5_1",
    "bytes_1",
    "url_2",
    "md5_2",
    "bytes_2",
]


def as_https(value):
    if value.startswith("ftp://"):
        return "https://" + value[len("ftp://") :]
    if "://" not in value:
        return "https://" + value
    return value


def split_pair(row, field):
    values = row[field].split(";")
    if len(values) != 2 or any(not value for value in values):
        raise ValueError(
            "{0} must contain exactly two values for {1}".format(
                field, row.get("run_accession", "unknown run")
            )
        )
    return values


def convert(report_path, output_path, expected_runs):
    with report_path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"run_accession", "fastq_ftp", "fastq_md5", "fastq_bytes"}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError("ENA report is missing required columns")

        records = []
        for row in reader:
            urls = split_pair(row, "fastq_ftp")
            md5s = split_pair(row, "fastq_md5")
            sizes = split_pair(row, "fastq_bytes")
            if any(not re.fullmatch(r"[0-9a-fA-F]{32}", value) for value in md5s):
                raise ValueError("invalid MD5 for " + row["run_accession"])
            if any(int(value) <= 0 for value in sizes):
                raise ValueError("invalid byte count for " + row["run_accession"])
            records.append(
                {
                    "run_accession": row["run_accession"],
                    "url_1": as_https(urls[0]),
                    "md5_1": md5s[0].lower(),
                    "bytes_1": sizes[0],
                    "url_2": as_https(urls[1]),
                    "md5_2": md5s[1].lower(),
                    "bytes_2": sizes[1],
                }
            )

    records.sort(key=lambda record: record["run_accession"])
    if len(records) != expected_runs:
        raise ValueError(
            "expected {0} runs but found {1}".format(expected_runs, len(records))
        )
    if len({record["run_accession"] for record in records}) != len(records):
        raise ValueError("duplicate run accessions in ENA report")

    output_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = output_path.with_name(output_path.name + ".tmp")
    with temporary.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(records)
    temporary.replace(output_path)
    total_bytes = sum(
        int(record["bytes_1"]) + int(record["bytes_2"]) for record in records
    )
    print(
        "Wrote {0} paired runs ({1:.2f} GiB) to {2}".format(
            len(records), total_bytes / (1024 ** 3), output_path
        )
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--report", required=True, type=pathlib.Path)
    parser.add_argument("--output", required=True, type=pathlib.Path)
    parser.add_argument("--expected-runs", type=int, default=24)
    args = parser.parse_args()
    try:
        convert(args.report, args.output, args.expected_runs)
    except (OSError, ValueError) as error:
        print("ERROR: " + str(error), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
