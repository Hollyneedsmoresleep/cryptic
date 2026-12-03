# ENA aria2 Download Design

## Intent

Replace the unreliable single-connection curl transfer path with resumable, eight-connection aria2 downloads so the 175.82 GiB GSE280449 FASTQ transfer completes materially faster without weakening integrity checks.

## Constraints

- Work only against `/rsrch3/scratch/epi/scheet/PROJECTS/GuY/cryptic/RUN/prototype` through the cluster.
- Preserve existing `.part` files and resume them where possible.
- Keep final-file size and MD5 verification mandatory before promotion to `.fastq.gz`.
- Keep the 24-element LSF array capped at four concurrent elements in the `transfer` queue.
- Skip already valid final FASTQs, quarantine invalid completed data, and retain resumable state after transient failures.
- Do not run Syqada.

## Approaches

- Selected: `aria2c` with eight ranged HTTPS connections per file. A five-minute transfer-queue benchmark averaged 343,775 bytes/s, approximately 3–8 times the observed curl rate per file, while preserving the original ENA FASTQ URLs.
- Rejected: Aspera. The cluster client reached ENA but all available password and private-key combinations failed authentication.
- Deferred: NCBI `prefetch` plus `fasterq-dump` and `pigz`. It avoids ENA but adds conversion, compression, and substantial temporary-storage requirements.

## Implementation

The existing Python downloader will invoke `aria2c` with resume enabled, eight connections, no file preallocation, no automatic renaming, bounded retries, and the existing `.part` destination. Its outer retry loop and validation gate remain. aria2 control files are removed after successful validation and quarantined alongside oversized or invalid partial state.

After regression tests pass, kill LSF array `80276045` and resubmit all 24 indices using the existing transfer-queue wrapper. Existing partials resume and valid final files are skipped.
