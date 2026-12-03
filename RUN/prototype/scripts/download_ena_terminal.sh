#!/bin/bash

set -euo pipefail

worker=${1:?worker number is required}
worker_count=${2:?worker count is required}
root=/rsrch3/scratch/epi/scheet/PROJECTS/GuY/cryptic/RUN/prototype

for ((index=worker; index<=24; index+=worker_count)); do
    python "$root/scripts/download_ena_pair.py" \
        --manifest "$root/fastq_manifest.tsv" \
        --index "$index" \
        --output-dir "$root/fastq"
done

touch "$root/logs/ena_terminal.worker${worker}.complete"
