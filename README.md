# CoREST inhibition and alternative splicing

This repository contains the reproducible pipeline code and configuration used
to process the public RNA-seq cohort [GSE280449](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280449),
which studies CoREST-complex inhibition and alternative splicing in SK-MEL-28
cells.

## Repository layout

- `RUN/prototype/control/`: SyQADA configuration, protocol, and public sample accessions.
- `RUN/prototype/workflows/templates/`: SyQADA task templates for download, FASTQ generation, QC, and STAR alignment.
- `RUN/prototype/scripts/`: helper scripts and LSF wrappers used for ENA/SRA downloads and manifest generation.
- `RUN/prototype/docs/`: design and implementation notes.

## Pipeline outline

1. Download public SRA objects.
2. Convert SRA objects into paired compressed FASTQ files.
3. Run FastQC.
4. Align reads to GRCh38 using STAR two-pass mode while retaining splice-junction output.

## Data policy

Raw sequencing files, reference genomes and annotations, installed tools,
cluster logs, temporary files, and generated analysis outputs are intentionally
excluded from Git. They remain on the cluster under the project directory and
can be regenerated from the public accessions and tracked workflow files.

## Cluster project

The authoritative working directory is:

```text
/rsrch3/scratch/epi/scheet/PROJECTS/GuY/cryptic
```

The workflow currently targets the MD Anderson LSF/SyQADA environment and uses
cluster-specific module and reference paths from `prototype.config`.
