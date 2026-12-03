# ENA aria2 Download Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Switch the GSE280449 FASTQ downloader from curl to resumable eight-connection aria2 transfers and safely restart the 24-run LSF array.

**Architecture:** Keep the manifest, array wrapper, `.part` convention, and size/MD5 promotion gate unchanged. Replace only the transfer command and aria2 state handling, prove behavior with the existing unittest suite plus a fake-aria2 resume test, then roll the running array over to the verified implementation.

**Tech Stack:** Python 3 standard library, aria2c, unittest, Bash, LSF.

**Spec:** `docs/superpowers/specs/2026-11-04-ena-aria2-download-design.md`

## Global Constraints

- The authoritative target is `/rsrch3/scratch/epi/scheet/PROJECTS/GuY/cryptic/RUN/prototype` over SSH.
- Preserve existing `.part` files and all valid final FASTQs.
- Promote a final FASTQ only after exact byte-size and MD5 validation.
- Use eight aria2 connections per file and retain the array cap of four concurrent elements.
- Do not run Syqada.
- This directory is not a Git worktree, so no commit steps apply.

## Review Focus

- Existing sequential curl partial without an aria2 control file must resume into the same `.part` path.
- An aria2 control file must not remain after successful validation and promotion.
- Invalid or oversized partial data and its control file must be quarantined together.
- Transient nonzero aria2 exits must preserve resumable state and enter the bounded outer retry loop.
- A valid final FASTQ must be skipped without invoking aria2.

---

### Task 1: Pin aria2 resume and command behavior with tests

**Files:**
- Modify: `tests/test_download_ena_pair.py`
- Test: `tests/test_download_ena_pair.py`

**Interfaces:**
- Consumes: `scripts/download_ena_pair.py` command-line interface.
- Produces: regression expectations for `aria2c` flags, `.part` resume, retry, promotion, and control-file cleanup.

- [ ] **Step 1: Add a fake-aria2 resume test**

Create a temporary `aria2c` executable that records argv, appends only missing bytes to an existing `.part`, and exits successfully. Assert `--continue=true`, `--max-connection-per-server=8`, `--split=8`, `--file-allocation=none`, `--auto-file-renaming=false`, the exact output directory/name, valid final promotion, and removal of `.part`/`.aria2` state.

- [ ] **Step 2: Update HTTP integration fixtures for aria2**

Serve both normal mate fixtures over localhost HTTP while retaining the transient-403 handler. Keep assertions for successful pair download, bad-MD5 rejection, idempotent valid finals, and bounded retry recovery.

- [ ] **Step 3: Run the focused suite and verify RED**

Run: `python -m unittest discover -s tests -p "test_download_ena_pair.py"`

Expected: at least the fake-aria2 command/resume test fails because the downloader still invokes curl.

### Task 2: Implement resumable aria2 downloading

**Files:**
- Modify: `scripts/download_ena_pair.py`
- Test: `tests/test_download_ena_pair.py`

**Interfaces:**
- Consumes: manifest URL, expected size/MD5, destination path, `ENA_DOWNLOAD_ATTEMPTS`, `ENA_DOWNLOAD_RETRY_DELAY`, and optional `ENA_DOWNLOAD_CONNECTIONS`.
- Produces: `build_aria2_command(url, partial, connections)` and validated final FASTQs.

- [ ] **Step 1: Build the aria2 command**

Add `build_aria2_command(url, partial, connections)` with resume, exact destination, eight default connections, no preallocation, no auto-renaming, bounded internal retries, and transfer timeouts.

- [ ] **Step 2: Manage aria2 state**

Quarantine `.part` and `.part.aria2` together only when partial state is oversized or validation proves it invalid. Preserve both on transient command failure; remove residual control state after successful validation.

- [ ] **Step 3: Keep the outer retry and integrity gate**

Invoke aria2 through the existing six-attempt outer loop, validate exact bytes and MD5, then atomically promote `.part` to the final name.

- [ ] **Step 4: Run the focused and full suites and verify GREEN**

Run: `python -m unittest discover -s tests -p "test_download_ena_pair.py"`

Expected: all downloader tests pass.

Run: `python -m unittest discover -s tests -p "test_*.py"`

Expected: all project tests pass.

### Task 3: Roll over the LSF array

**Files:**
- Verify: `scripts/download_ena_fastq.lsf`
- Inspect: `logs/ena_fastq.*`
- Produce: resumed downloads under `fastq/`

**Interfaces:**
- Consumes: verified downloader, `fastq_manifest.tsv`, existing `.part` files, and the approved transfer-queue wrapper.
- Produces: one accepted 24-element LSF array capped at four concurrent elements.

- [ ] **Step 1: Verify the wrapper and queue constraints**

Run `bash -n scripts/download_ena_fastq.lsf`, confirm `[1-24]%4`, `transfer`, `48:00`, 4 GB memory, persistent logs, and cluster-visible paths.

- [ ] **Step 2: Kill the obsolete curl array**

Run: `bkill 80276045`

Expected: all remaining elements reach a terminal state while `.part` files remain unchanged.

- [ ] **Step 3: Submit all indices together**

Run: `bsub < scripts/download_ena_fastq.lsf`

Expected: one accepted array job with 24 indices and a `%4` concurrency cap.

- [ ] **Step 4: Perform the initial health check**

After approximately two minutes, inspect array state, persistent logs, `.part` byte growth, aria2 connection summaries, and new error lines. Expected: up to four running elements, no immediate exits, and growing partial bytes.

- [ ] **Step 5: Update ongoing monitoring**

Point the existing hourly heartbeat at the new job ID and keep it active until terminal verification of all 48 FASTQs.
