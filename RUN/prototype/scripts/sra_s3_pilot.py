#!/usr/bin/env python
"""Download one public SRA object from AWS or convert it to paired FASTQ."""

import argparse
import hashlib
import json
import os
import pathlib
import re
import subprocess
import sys
import time
import typing


ACCESSION_PATTERN = re.compile(r"^[SED]RR(?:[0-9]+|TEST)$")


def validate_accession(accession: str) -> None:
    if not ACCESSION_PATTERN.fullmatch(accession):
        raise RuntimeError("invalid run accession: {0}".format(accession))


def pilot_paths(
    work_root: pathlib.Path, accession: str
) -> typing.Dict[str, pathlib.Path]:
    base = work_root / accession
    sra_dir = base / "sra"
    fastq_dir = base / "fastq"
    return {
        "base": base,
        "sra_dir": sra_dir,
        "fastq_dir": fastq_dir,
        "tmp_dir": base / "tmp",
        "sra_part": sra_dir / "{0}.sra.part".format(accession),
        "sra": sra_dir / "{0}.sra".format(accession),
        "download_report": base / "download.json",
        "validation_report": base / "validation.json",
        "mate1": fastq_dir / "{0}_1.fastq".format(accession),
        "mate2": fastq_dir / "{0}_2.fastq".format(accession),
        "mate1_gz": fastq_dir / "{0}_1.fastq.gz".format(accession),
        "mate2_gz": fastq_dir / "{0}_2.fastq.gz".format(accession),
    }


def run_checked(argv: typing.List[str]) -> None:
    subprocess.run(argv, check=True)


def write_json_atomic(path: pathlib.Path, payload: typing.Dict[str, typing.Any]) -> None:
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    os.replace(str(temporary), str(path))


def md5sum(path: pathlib.Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        while True:
            chunk = handle.read(8 * 1024 * 1024)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def fastq_reads(path: pathlib.Path) -> int:
    line_count = 0
    with path.open("rb") as handle:
        for line_count, _line in enumerate(handle, start=1):
            pass
    if line_count == 0 or line_count % 4 != 0:
        raise RuntimeError(
            "invalid four-line FASTQ structure: {0} ({1} lines)".format(
                path, line_count
            )
        )
    return line_count // 4


def require_exact_size(path: pathlib.Path, expected_bytes: int) -> int:
    if not path.is_file():
        raise RuntimeError("required file is missing: {0}".format(path))
    observed_bytes = path.stat().st_size
    if observed_bytes != expected_bytes:
        raise RuntimeError(
            "size mismatch for {0}: expected {1}, observed {2}".format(
                path, expected_bytes, observed_bytes
            )
        )
    return observed_bytes


def download(accession: str, expected_bytes: int, work_root: pathlib.Path) -> None:
    validate_accession(accession)
    paths = pilot_paths(work_root, accession)
    paths["sra_dir"].mkdir(parents=True, exist_ok=True)
    source = "s3://sra-pub-run-odp/sra/{0}/{0}".format(accession)

    if paths["sra"].exists():
        sra_bytes = require_exact_size(paths["sra"], expected_bytes)
        if not paths["download_report"].exists():
            write_json_atomic(
                paths["download_report"],
                {
                    "accession": accession,
                    "download_seconds": 0.0,
                    "s3_source": source,
                    "sra_bytes": sra_bytes,
                },
            )
        return

    if paths["sra_part"].exists():
        raise RuntimeError(
            "incomplete SRA part exists; preserve and inspect it before retry: {0}".format(
                paths["sra_part"]
            )
        )

    started = time.monotonic()
    run_checked(
        [
            "aws",
            "s3",
            "cp",
            source,
            str(paths["sra_part"]),
            "--no-sign-request",
            "--only-show-errors",
        ]
    )
    elapsed = time.monotonic() - started
    sra_bytes = require_exact_size(paths["sra_part"], expected_bytes)
    os.replace(str(paths["sra_part"]), str(paths["sra"]))
    write_json_atomic(
        paths["download_report"],
        {
            "accession": accession,
            "download_seconds": round(elapsed, 3),
            "s3_source": source,
            "sra_bytes": sra_bytes,
        },
    )


def convert(
    accession: str,
    expected_bytes: int,
    work_root: pathlib.Path,
    threads: int,
    input_root: typing.Optional[pathlib.Path] = None,
) -> None:
    validate_accession(accession)
    if threads < 1 or threads > 32:
        raise RuntimeError("threads must be between 1 and 32")

    source_paths = pilot_paths(
        work_root if input_root is None else input_root, accession
    )
    paths = pilot_paths(work_root, accession)
    require_exact_size(source_paths["sra"], expected_bytes)
    if not source_paths["download_report"].is_file():
        raise RuntimeError(
            "required download report is missing: {0}".format(
                source_paths["download_report"]
            )
        )

    output_paths = [
        paths["mate1"],
        paths["mate2"],
        paths["mate1_gz"],
        paths["mate2_gz"],
        paths["validation_report"],
    ]
    existing = [str(path) for path in output_paths if path.exists()]
    if existing:
        raise RuntimeError(
            "conversion output already exists; refusing to overwrite: {0}".format(
                ", ".join(existing)
            )
        )

    paths["fastq_dir"].mkdir(parents=True, exist_ok=True)
    paths["tmp_dir"].mkdir(parents=True, exist_ok=True)
    run_checked(["vdb-validate", str(source_paths["sra"])])

    started = time.monotonic()
    run_checked(
        [
            "fasterq-dump",
            str(source_paths["sra"]),
            "--split-files",
            "--threads",
            str(threads),
            "--temp",
            str(paths["tmp_dir"]),
            "--outdir",
            str(paths["fastq_dir"]),
        ]
    )

    for mate_path in (paths["mate1"], paths["mate2"]):
        if not mate_path.is_file() or mate_path.stat().st_size == 0:
            raise RuntimeError("required FASTQ is missing or empty: {0}".format(mate_path))

    mate1_reads = fastq_reads(paths["mate1"])
    mate2_reads = fastq_reads(paths["mate2"])
    if mate1_reads != mate2_reads:
        raise RuntimeError(
            "unequal paired-read counts: mate 1 has {0}, mate 2 has {1}".format(
                mate1_reads, mate2_reads
            )
        )

    for mate_path in (paths["mate1"], paths["mate2"]):
        run_checked(["pigz", "-p", str(threads), str(mate_path)])
    for gzip_path in (paths["mate1_gz"], paths["mate2_gz"]):
        run_checked(["gzip", "-t", str(gzip_path)])

    conversion_seconds = time.monotonic() - started
    download_report = json.loads(source_paths["download_report"].read_text())
    gzip_paths = (paths["mate1_gz"], paths["mate2_gz"])
    write_json_atomic(
        paths["validation_report"],
        {
            "accession": accession,
            "conversion_seconds": round(conversion_seconds, 3),
            "download_seconds": download_report["download_seconds"],
            "fastq_bytes": {
                path.name: path.stat().st_size for path in gzip_paths
            },
            "fastq_md5": {path.name: md5sum(path) for path in gzip_paths},
            "read_pairs": mate1_reads,
            "sra_bytes": source_paths["sra"].stat().st_size,
        },
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="action", required=True)
    for action in ("download", "convert"):
        subparser = subparsers.add_parser(action)
        subparser.add_argument("--accession", required=True)
        subparser.add_argument("--expected-bytes", required=True, type=int)
        subparser.add_argument("--work-root", required=True, type=pathlib.Path)
        if action == "convert":
            subparser.add_argument("--input-root", type=pathlib.Path)
            subparser.add_argument("--threads", type=int, default=8)
    return parser


def main() -> int:
    args = build_parser().parse_args()
    if args.expected_bytes < 1:
        print("ERROR: expected bytes must be positive", file=sys.stderr)
        return 1
    try:
        if args.action == "download":
            download(args.accession, args.expected_bytes, args.work_root)
        else:
            convert(
                args.accession,
                args.expected_bytes,
                args.work_root,
                args.threads,
                input_root=args.input_root,
            )
    except (OSError, RuntimeError, subprocess.CalledProcessError, ValueError) as error:
        print("ERROR: {0}".format(error), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
