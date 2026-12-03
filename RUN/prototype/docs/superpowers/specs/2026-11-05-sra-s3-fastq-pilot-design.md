# NCBI S3 FASTQ Pilot Design

## Intent

Replace the throttled ENA transfer path with a one-accession pilot that downloads the public NCBI SRA object from AWS S3 on the cluster and converts it locally into paired compressed FASTQs. The pilot accession is `SRR31136636`.

## Evidence

- The ENA file host stalled or averaged about 30 KiB/s from the cluster and all 24 production array elements exhausted their retries.
- A cluster-side 100 MiB ranged download from the public NCBI S3 object sustained 32,194,534 bytes/s and returned HTTP 206.
- The S3 object `s3://sra-pub-run-odp/sra/SRR31136636/SRR31136636` exists and is 9,726,033,382 bytes.
- The cluster provides AWS CLI and `sratoolkit/3.4.1`.

## Selected Approach

Use AWS CLI with unsigned public access to download the SRA object on the cluster, validate it with `vdb-validate`, convert it with `fasterq-dump --split-files`, and compress the paired outputs with `pigz`.

Alternatives considered:

- NCBI `prefetch` plus `fasterq-dump`: officially supported and resumable, but the source selected by the toolkit and its cluster throughput have not yet been benchmarked.
- ENA direct download with one connection: resumable and compatible with the existing partials, but the measured throughput is too slow for the full dataset.
- Restore the eight-connection ENA array: rejected because concurrent ENA connections caused throttling and complete retry exhaustion.

## Scope and Isolation

- Work only through the cluster at `/rsrch3/scratch/epi/scheet/PROJECTS/GuY/cryptic/RUN/prototype`.
- Pilot only `SRR31136636`; do not launch the remaining 23 accessions.
- Preserve every existing `fastq/*.part`, `fastq/*.aria2`, and invalid-file artifact.
- Keep all pilot data under `output/sra_s3_pilot/SRR31136636/` until the pilot has passed validation and the user approves scaling.
- Keep persistent download and conversion logs under `logs/`.
- Do not run Syqada.

## Data Flow

1. Create `output/sra_s3_pilot/SRR31136636/{sra,tmp,fastq}`.
2. Download the public S3 object to `sra/SRR31136636.sra.part` with AWS CLI using `--no-sign-request`.
3. Require an exact size of 9,726,033,382 bytes, then atomically rename it to `sra/SRR31136636.sra`.
4. Load `sratoolkit/3.4.1` and run `vdb-validate` on the local SRA file.
5. Run `fasterq-dump --split-files` with eight worker threads, the pilot `tmp/` directory, and uncompressed outputs in the pilot `fastq/` directory.
6. Require nonempty `_1.fastq` and `_2.fastq` files, valid four-line FASTQ structure, and equal paired-read counts.
7. Compress both files with `pigz -p 8`, then require `gzip -t` to pass for each `.fastq.gz`.
8. Record file sizes, compressed MD5 values, and paired-read counts in a pilot validation report.

## Execution Model

- Run the S3 download on the cluster side, never through the local mounted mirror.
- Run conversion and compression through an LSF wrapper using the `medium` queue, eight cores, 24 GB memory, a 12-hour limit, and persistent logs.
- Before submission, verify the actual `medium` queue runtime and memory limits and verify sufficient project space for the SRA file, uncompressed FASTQs, temporary conversion data, and compressed outputs.
- Do not remove the SRA file or temporary artifacts automatically during the pilot; cleanup follows only after validation and explicit approval.

## Failure Handling

- A failed or incomplete S3 download remains named `.sra.part` and is never passed to `fasterq-dump`.
- A size mismatch, `vdb-validate` failure, FASTQ structure failure, unequal mate counts, compression failure, or nonzero job exit stops the pilot without touching existing ENA data.
- Do not retry the full cohort automatically after a pilot failure.

## Success Criteria

The pilot succeeds only when:

- the exact SRA object is downloaded and passes `vdb-validate`;
- both paired FASTQs are generated, nonempty, structurally valid, and have equal read counts;
- both compressed FASTQs pass `gzip -t`;
- the validation report records sizes, MD5 values, read counts, download duration, and conversion duration; and
- all existing ENA partial and control files remain unchanged except for the previously authorized one-connection diagnostic progress on `SRR31136636_1`.

Successful completion of the pilot does not authorize scaling to all 24 accessions or installing the new FASTQs into the production `fastq/` directory.
