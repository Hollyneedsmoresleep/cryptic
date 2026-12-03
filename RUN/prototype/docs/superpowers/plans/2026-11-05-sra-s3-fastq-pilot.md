# NCBI S3 FASTQ Pilot Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Download `SRR31136636` from NCBI's public AWS S3 bucket on the cluster and produce a separately isolated, validated pair of compressed FASTQs.

**Architecture:** A focused Python workload exposes `download` and `convert` subcommands. The download runs through cluster-side AWS CLI into an isolated pilot directory; conversion runs through an LSF wrapper with SRA Toolkit 3.4.1, validates pairing and FASTQ structure, compresses with pigz, and writes a machine-readable report.

**Tech Stack:** Python 3 standard library, AWS CLI, SRA Toolkit 3.4.1 (`vdb-validate`, `fasterq-dump`), pigz, LSF.

---

## Repository and path ruling

The authoritative project is not a Git worktree. Use `/Users/ygu2/Documents/project-tmp/cryptic-prototype` only for isolated staging, upload one file at a time to `/rsrch3/scratch/epi/scheet/PROJECTS/GuY/cryptic/RUN/prototype`, and verify each uploaded cluster file immediately. Replace commit steps with explicit upload/readback checkpoints.

## File map

- Create `scripts/sra_s3_pilot.py`: download, conversion, validation, compression, and report orchestration for one accession.
- Create `tests/test_sra_s3_pilot.py`: isolated tests with fake AWS/SRA/pigz executables; no network and no production data.
- Create `scripts/sra_s3_pilot_convert.lsf`: eight-core conversion wrapper with persistent LSF logs.
- Create at runtime `output/sra_s3_pilot/SRR31136636/`: isolated SRA, temporary, FASTQ, and report artifacts.
- Preserve without modification `fastq/*.part`, `fastq/*.aria2`, and invalid ENA artifacts.

### Task 1: Add failing pilot contract tests

**Files:**
- Create: `tests/test_sra_s3_pilot.py`
- Test: `tests/test_sra_s3_pilot.py`

- [ ] **Step 1: Write an isolated test harness**

Create a `unittest.TestCase` that uses `TemporaryDirectory`, invokes `scripts/sra_s3_pilot.py` with `sys.executable`, and prepends a temporary `fake-bin/` directory to `PATH`.

```python
PROJECT = pathlib.Path("/rsrch3/scratch/epi/scheet/PROJECTS/GuY/cryptic/RUN/prototype")
PILOT = PROJECT / "scripts" / "sra_s3_pilot.py"

def run_pilot(self, *args):
    env = os.environ.copy()
    env["PATH"] = f"{self.fake_bin}:{env['PATH']}"
    return subprocess.run(
        [sys.executable, str(PILOT), *map(str, args)],
        text=True,
        capture_output=True,
        env=env,
    )
```

Use these concrete fake-tool helpers so later tests have no undefined fixtures:

```python
def write_executable(self, name, body):
    path = self.fake_bin / name
    path.write_text("#!/usr/bin/env python\n" + body)
    path.chmod(0o755)

def write_fake_aws(self, payload):
    self.aws_payload.write_bytes(payload)
    self.write_executable(
        "aws",
        "import os, pathlib, sys\n"
        "pathlib.Path(os.environ['FAKE_AWS_LOG']).write_text('\\0'.join(sys.argv[1:]))\n"
        "pathlib.Path(sys.argv[4]).write_bytes(pathlib.Path(os.environ['FAKE_AWS_PAYLOAD']).read_bytes())\n",
    )

def install_successful_conversion_tools(self, unequal=False):
    self.write_executable("vdb-validate", "import sys\nsys.exit(0)\n")
    self.write_executable(
        "fasterq-dump",
        "import pathlib, sys\n"
        "args=sys.argv[1:]\n"
        "out=pathlib.Path(args[args.index('--outdir')+1])\n"
        "acc=pathlib.Path(args[0]).stem\n"
        "out.mkdir(parents=True, exist_ok=True)\n"
        "r=b'@r1/1\\nAC\\n+\\nII\\n@r2/1\\nGT\\n+\\nII\\n'\n"
        f"r2={'r[:16]' if unequal else 'r'}\n"
        "(out/f'{acc}_1.fastq').write_bytes(r)\n"
        "(out/f'{acc}_2.fastq').write_bytes(r2)\n",
    )
    self.write_executable(
        "pigz",
        "import gzip, pathlib, sys\n"
        "src=pathlib.Path(sys.argv[-1])\n"
        "gzip.open(str(src)+'.gz','wb').write(src.read_bytes())\n"
        "src.unlink()\n",
    )

def seed_sra(self, accession, payload):
    path = self.work_root / accession / "sra" / f"{accession}.sra"
    path.parent.mkdir(parents=True)
    path.write_bytes(payload)
    (self.work_root / accession / "download.json").write_text(
        json.dumps({"accession": accession, "download_seconds": 1.25, "sra_bytes": len(payload)})
    )
```

`setUp` must define `fake_bin`, `work_root`, `aws_log`, and `aws_payload`; `run_pilot` must export `FAKE_AWS_LOG` and `FAKE_AWS_PAYLOAD` in addition to `PATH`.

- [ ] **Step 2: Test exact-size download and atomic promotion**

The fake `aws` executable must write the payload to the requested destination and record its arguments. Assert the final SRA exists, `.part` is absent, and the command contains the public bucket plus `--no-sign-request`.

```python
def test_download_promotes_only_exact_sized_sra(self):
    payload = b"SRA-PILOT"
    self.write_fake_aws(payload)
    result = self.run_pilot(
        "download", "--accession", "SRRTEST", "--expected-bytes", str(len(payload)),
        "--work-root", self.work_root,
    )
    self.assertEqual(result.returncode, 0, result.stderr)
    final = self.work_root / "SRRTEST" / "sra" / "SRRTEST.sra"
    self.assertEqual(final.read_bytes(), payload)
    self.assertFalse(final.with_suffix(".sra.part").exists())
    argv = self.aws_log.read_text()
    self.assertIn("s3://sra-pub-run-odp/sra/SRRTEST/SRRTEST", argv)
    self.assertIn("--no-sign-request", argv)
```

- [ ] **Step 3: Test incomplete download preservation**

```python
def test_download_keeps_wrong_sized_payload_as_part(self):
    self.write_fake_aws(b"short")
    result = self.run_pilot(
        "download", "--accession", "SRRTEST", "--expected-bytes", "99",
        "--work-root", self.work_root,
    )
    self.assertNotEqual(result.returncode, 0)
    self.assertTrue((self.work_root / "SRRTEST/sra/SRRTEST.sra.part").exists())
    self.assertFalse((self.work_root / "SRRTEST/sra/SRRTEST.sra").exists())
```

- [ ] **Step 4: Test conversion, pairing, compression, and report generation**

Fake `vdb-validate`, `fasterq-dump`, and `pigz`. The fake converter writes two valid four-line FASTQs with equal read counts; fake pigz gzip-compresses each input. Assert both `.fastq.gz` files pass Python `gzip.open`, and `validation.json` records equal counts, sizes, MD5 values, and elapsed seconds.

```python
def test_convert_validates_equal_pairs_and_writes_report(self):
    self.install_successful_conversion_tools()
    self.seed_sra("SRRTEST", b"valid-sra")
    result = self.run_pilot(
        "convert", "--accession", "SRRTEST", "--expected-bytes", "9",
        "--work-root", self.work_root, "--threads", "2",
    )
    self.assertEqual(result.returncode, 0, result.stderr)
    fastq_dir = self.work_root / "SRRTEST" / "fastq"
    for mate in (1, 2):
        with gzip.open(fastq_dir / f"SRRTEST_{mate}.fastq.gz", "rt") as handle:
            self.assertEqual(len(handle.readlines()), 8)
    report = json.loads((self.work_root / "SRRTEST/validation.json").read_text())
    self.assertEqual(report["read_pairs"], 2)
    self.assertEqual(report["download_seconds"], 1.25)
    self.assertEqual(set(report["fastq_md5"]), {"SRRTEST_1.fastq.gz", "SRRTEST_2.fastq.gz"})
```

- [ ] **Step 5: Test unequal mate counts fail before compression**

```python
def test_convert_rejects_unequal_mate_counts(self):
    self.install_successful_conversion_tools(unequal=True)
    self.seed_sra("SRRTEST", b"valid-sra")
    result = self.run_pilot(
        "convert", "--accession", "SRRTEST", "--expected-bytes", "9",
        "--work-root", self.work_root, "--threads", "2",
    )
    self.assertNotEqual(result.returncode, 0)
    self.assertIn("unequal paired-read counts", result.stderr)
    self.assertFalse((self.work_root / "SRRTEST/validation.json").exists())
```

- [ ] **Step 6: Run the focused test and confirm RED**

Run on the cluster:

```bash
cd /rsrch3/scratch/epi/scheet/PROJECTS/GuY/cryptic/RUN/prototype
python -m unittest tests.test_sra_s3_pilot -v
```

Expected: FAIL because `scripts/sra_s3_pilot.py` does not exist.

- [ ] **Step 7: Upload and read back the test file**

Upload only `tests/test_sra_s3_pilot.py`, then verify `python -m py_compile tests/test_sra_s3_pilot.py` on the cluster.

### Task 2: Implement the pilot workload

**Files:**
- Create: `scripts/sra_s3_pilot.py`
- Test: `tests/test_sra_s3_pilot.py`

- [ ] **Step 1: Implement deterministic paths and command execution**

Import `argparse`, `hashlib`, `json`, `os`, `pathlib`, `re`, `subprocess`, `sys`, `time`, and `typing`; Python on the cluster is 3.8.20, so use `typing.Dict` rather than built-in generic types.

```python
def paths(work_root: pathlib.Path, accession: str) -> typing.Dict[str, pathlib.Path]:
    base = work_root / accession
    return {
        "base": base,
        "sra_dir": base / "sra",
        "tmp": base / "tmp",
        "fastq": base / "fastq",
        "sra_part": base / "sra" / f"{accession}.sra.part",
        "sra": base / "sra" / f"{accession}.sra",
        "download_report": base / "download.json",
        "report": base / "validation.json",
    }

def run_checked(argv: list[str]) -> None:
    subprocess.run(argv, check=True)
```

Create only the pilot directories. Reject accessions that do not match `^[SED]RR[0-9]+$`.

- [ ] **Step 2: Implement exact-size S3 download**

```python
def download(accession: str, expected_bytes: int, work_root: pathlib.Path) -> None:
    p = paths(work_root, accession)
    p["sra_dir"].mkdir(parents=True, exist_ok=True)
    if p["sra"].exists():
        if p["sra"].stat().st_size != expected_bytes:
            raise RuntimeError("existing SRA has unexpected size")
        return
    if p["sra_part"].exists():
        raise RuntimeError("incomplete SRA part exists; preserve and inspect it before retry")
    source = f"s3://sra-pub-run-odp/sra/{accession}/{accession}"
    started = time.monotonic()
    run_checked(["aws", "s3", "cp", source, str(p["sra_part"]), "--no-sign-request", "--only-show-errors"])
    actual = p["sra_part"].stat().st_size
    if actual != expected_bytes:
        raise RuntimeError(f"SRA size mismatch: expected {expected_bytes}, observed {actual}")
    os.replace(p["sra_part"], p["sra"])
    p["download_report"].write_text(json.dumps({
        "accession": accession,
        "source": source,
        "sra_bytes": actual,
        "download_seconds": round(time.monotonic() - started, 3),
    }, indent=2, sort_keys=True) + "\n")
```

- [ ] **Step 3: Implement FASTQ structural and pair validation**

```python
def fastq_reads(path: pathlib.Path) -> int:
    lines = 0
    with path.open("rb") as handle:
        for lines, _ in enumerate(handle, 1):
            pass
    if lines == 0 or lines % 4:
        raise RuntimeError(f"invalid four-line FASTQ structure: {path}")
    return lines // 4

def md5sum(path: pathlib.Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()
```

- [ ] **Step 4: Implement conversion, compression, and report**

Run these commands through `run_checked`:

```python
run_checked(["vdb-validate", str(p["sra"])])
run_checked([
    "fasterq-dump", str(p["sra"]), "--split-files",
    "--threads", str(threads), "--temp", str(p["tmp"]), "--outdir", str(p["fastq"]),
])
```

Require both uncompressed mates, calculate counts, and fail if unequal. Compress each using `pigz -p <threads>`, then run `gzip -t` on both compressed files. Write `validation.json` only after every check passes:

```python
report = {
    "accession": accession,
    "sra_bytes": p["sra"].stat().st_size,
    "read_pairs": reads_1,
    "fastq_bytes": {x.name: x.stat().st_size for x in gz_paths},
    "fastq_md5": {x.name: md5sum(x) for x in gz_paths},
    "download_seconds": json.loads(p["download_report"].read_text())["download_seconds"],
    "conversion_seconds": round(time.monotonic() - started, 3),
}
p["report"].write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
```

- [ ] **Step 5: Implement the CLI**

Use `argparse` subcommands `download` and `convert`. Both require `--accession`, `--expected-bytes`, and `--work-root`; `convert` also accepts `--threads` with default 8 and validates `1 <= threads <= 32`. Print errors to stderr and exit nonzero.

- [ ] **Step 6: Upload and verify the workload**

Upload only `scripts/sra_s3_pilot.py`, then run:

```bash
python -m py_compile scripts/sra_s3_pilot.py
python -m unittest tests.test_sra_s3_pilot -v
```

Expected: all pilot tests PASS.

- [ ] **Step 7: Run the full project test suite**

```bash
python -m unittest discover -s tests -p 'test_*.py'
```

Expected: all existing and new tests PASS.

### Task 3: Add the conversion LSF wrapper

**Files:**
- Create: `scripts/sra_s3_pilot_convert.lsf`
- Test: `scripts/sra_s3_pilot_convert.lsf`

- [ ] **Step 1: Write the wrapper**

```bash
#!/bin/bash
#QM Prepared for LSF queue manager
#BSUB -J cryptic:sra_s3_pilot
#BSUB -cwd /rsrch3/scratch/epi/scheet/PROJECTS/GuY/cryptic/RUN/prototype
#BSUB -W 12:00
#BSUB -o /rsrch3/scratch/epi/scheet/PROJECTS/GuY/cryptic/RUN/prototype/logs/sra_s3_pilot.%J.out
#BSUB -e /rsrch3/scratch/epi/scheet/PROJECTS/GuY/cryptic/RUN/prototype/logs/sra_s3_pilot.%J.err
#BSUB -q medium
#BSUB -n 8
#BSUB -M 24
#BSUB -R rusage[mem=24]

set -euo pipefail

root=/rsrch3/scratch/epi/scheet/PROJECTS/GuY/cryptic/RUN/prototype
mkdir -p "$root/logs"
date +'%Y-%m-%d_%T' > "$root/logs/sra_s3_pilot.${LSB_JOBID}.begun"
env >> "$root/logs/sra_s3_pilot.${LSB_JOBID}.begun"
hostname >> "$root/logs/sra_s3_pilot.${LSB_JOBID}.begun"

module load sratoolkit/3.4.1
python "$root/scripts/sra_s3_pilot.py" convert \
  --accession SRR31136636 \
  --expected-bytes 9726033382 \
  --work-root "$root/output/sra_s3_pilot" \
  --threads 8
```

- [ ] **Step 2: Upload and validate the wrapper**

Upload only the LSF file, then run:

```bash
bash -n scripts/sra_s3_pilot_convert.lsf
bqueues -l medium
```

Expected: syntax success; medium maximum runtime at least 720 minutes and memory at least 24 GB.

### Task 4: Run the cluster-side S3 pilot download

**Files:**
- Runtime output: `output/sra_s3_pilot/SRR31136636/sra/SRR31136636.sra`
- Runtime log: `logs/sra_s3_pilot.download.log`

- [ ] **Step 1: Capture preflight state**

Record counts and allocated bytes for existing `fastq/*.part` and `fastq/*.aria2`, plus `df -h` output. Confirm no active process or LSF job is writing the pilot accession.

- [ ] **Step 2: Run the direct cluster download**

```bash
cd /rsrch3/scratch/epi/scheet/PROJECTS/GuY/cryptic/RUN/prototype
/usr/bin/time -v python scripts/sra_s3_pilot.py download \
  --accession SRR31136636 \
  --expected-bytes 9726033382 \
  --work-root output/sra_s3_pilot \
  > logs/sra_s3_pilot.download.log 2>&1
```

Expected: exit 0, exact SRA byte size, no `.sra.part`, and the download duration recorded in the log.

- [ ] **Step 3: Verify isolation**

Repeat the ENA partial/control count and allocated-byte snapshot. Expected: no changes outside the already authorized diagnostic delta for `SRR31136636_1`.

### Task 5: Submit and follow the conversion pilot

**Files:**
- Runtime outputs: `output/sra_s3_pilot/SRR31136636/fastq/SRR31136636_{1,2}.fastq.gz`
- Runtime report: `output/sra_s3_pilot/SRR31136636/validation.json`
- Runtime logs: `logs/sra_s3_pilot.<jobid>.{out,err}`

- [ ] **Step 1: Request fresh submission approval**

Show the user:

```bash
cd /rsrch3/scratch/epi/scheet/PROJECTS/GuY/cryptic/RUN/prototype
bsub < scripts/sra_s3_pilot_convert.lsf
```

Do not submit until the user explicitly approves this command.

- [ ] **Step 2: Submit and capture the job ID**

Run the approved command through `/Users/ygu2/Documents/cluster.sh`. Immediate scheduler rejections caused by queue/resource syntax are corrected and resubmitted using discovered queue limits.

- [ ] **Step 3: Monitor to terminal state**

Wait about two minutes before the first poll, then use `bjobs -a`, the persistent logs, and targeted file sizes. Continue until DONE or EXIT.

- [ ] **Step 4: Verify successful artifacts**

On DONE, run:

```bash
module load sratoolkit/3.4.1
vdb-validate output/sra_s3_pilot/SRR31136636/sra/SRR31136636.sra
gzip -t output/sra_s3_pilot/SRR31136636/fastq/SRR31136636_1.fastq.gz
gzip -t output/sra_s3_pilot/SRR31136636/fastq/SRR31136636_2.fastq.gz
python -m unittest discover -s tests -p 'test_*.py'
```

Read `validation.json` and report both MD5 values, both sizes, paired-read count, download duration, and conversion duration. Confirm production ENA partial/control snapshots remain unchanged.

- [ ] **Step 5: Stop at the scaling gate**

Do not copy pilot FASTQs into `fastq/`, remove pilot intermediates, or start accessions 2–24. Present the pilot evidence and request a new user decision about scaling.
