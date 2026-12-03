#!/usr/bin/env python
import argparse
import csv
import hashlib
import os
import pathlib
import subprocess
import sys
import time


def md5sum(path):
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def is_valid(path, expected_bytes, expected_md5):
    return (
        path.is_file()
        and path.stat().st_size == expected_bytes
        and md5sum(path) == expected_md5
    )


def quarantine(path):
    if not path.exists():
        return
    suffix = ".invalid.{0}.{1}".format(os.getpid(), int(time.time()))
    path.replace(path.with_name(path.name + suffix))


def aria2_control_path(partial):
    return partial.with_name(partial.name + ".aria2")


def quarantine_download_state(partial):
    quarantine(partial)
    quarantine(aria2_control_path(partial))


def build_aria2_command(url, partial, connections):
    return [
        "aria2c",
        "--continue=true",
        "--allow-overwrite=true",
        "--auto-file-renaming=false",
        "--max-connection-per-server={0}".format(connections),
        "--split={0}".format(connections),
        "--min-split-size=16M",
        "--file-allocation=none",
        "--connect-timeout=60",
        "--timeout=60",
        "--lowest-speed-limit=1K",
        "--max-tries=8",
        "--retry-wait=30",
        "--summary-interval=60",
        "--dir={0}".format(partial.parent),
        "--out={0}".format(partial.name),
        url,
    ]


def download_one(url, destination, expected_bytes, expected_md5):
    if is_valid(destination, expected_bytes, expected_md5):
        print("VALID existing " + destination.name, flush=True)
        return
    if destination.exists():
        quarantine(destination)

    partial = destination.with_name(destination.name + ".part")
    control = aria2_control_path(partial)
    if partial.exists() and partial.stat().st_size > expected_bytes:
        quarantine_download_state(partial)
    elif control.exists() and not partial.exists():
        quarantine(control)
    print("DOWNLOAD {0} -> {1}".format(url, destination), flush=True)
    attempts = int(os.environ.get("ENA_DOWNLOAD_ATTEMPTS", "6"))
    retry_delay = int(os.environ.get("ENA_DOWNLOAD_RETRY_DELAY", "60"))
    connections = int(os.environ.get("ENA_DOWNLOAD_CONNECTIONS", "8"))
    if attempts < 1 or retry_delay < 0 or connections < 1 or connections > 16:
        raise ValueError(
            "download attempts and connections must be positive, retry delay "
            "non-negative, and connections at most 16"
        )
    command = build_aria2_command(url, partial, connections)
    for attempt in range(1, attempts + 1):
        try:
            subprocess.run(command, check=True)
            break
        except subprocess.CalledProcessError:
            if attempt == attempts:
                raise
            print(
                "RETRY {0}/{1} after HTTP/transfer failure for {2}".format(
                    attempt, attempts, destination.name
                ),
                file=sys.stderr,
                flush=True,
            )
            time.sleep(retry_delay)
    if not is_valid(partial, expected_bytes, expected_md5):
        quarantine_download_state(partial)
        raise ValueError("size or MD5 validation failed for " + destination.name)
    if control.exists():
        control.unlink()
    partial.replace(destination)
    print("VERIFIED " + destination.name, flush=True)


def load_record(manifest, index):
    with manifest.open(newline="") as handle:
        records = list(csv.DictReader(handle, delimiter="\t"))
    if index < 1 or index > len(records):
        raise ValueError(
            "array index {0} is outside manifest range 1-{1}".format(
                index, len(records)
            )
        )
    return records[index - 1]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", required=True, type=pathlib.Path)
    parser.add_argument("--index", required=True, type=int)
    parser.add_argument("--output-dir", required=True, type=pathlib.Path)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    try:
        record = load_record(args.manifest, args.index)
        run = record["run_accession"]
        for mate in (1, 2):
            download_one(
                record["url_{0}".format(mate)],
                args.output_dir / "{0}_{1}.fastq.gz".format(run, mate),
                int(record["bytes_{0}".format(mate)]),
                record["md5_{0}".format(mate)],
            )
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        print("ERROR: " + str(error), file=sys.stderr)
        return 1
    print("COMPLETE " + record["run_accession"], flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
