# Prototype RNA Splicing and Neoantigen Tools

This directory contains isolated environments, pinned source trees, stable
launchers, and verification manifests for the GSE280449 prototype analysis.
It is a native cluster installation; no container or shared activated Conda
environment is required.

Add the launchers to a shell or batch job with:

```bash
export PATH=/rsrch3/scratch/epi/scheet/PROJECTS/GuY/cryptic/RUN/prototype/tools/bin:$PATH
```

Do not activate multiple tool environments together. Each launcher initializes
only the environment it owns. Use the wrappers in `tools/bin`; do not call the
environment executables directly.

## Commands

```bash
rmats --help
leafcutter_cluster --help
leafcutter_ds --help
spladder --help
suppa --help
snaf-python -c 'import snaf; print(snaf.__version__)'
netMHCpan -h
iris --help
asneo --help
ts-snad --help
ts-snad 3 --help
```

MAJIQ and VOILA wrappers are present but intentionally return a nonzero
license-pending message until the academic installer is supplied.

Run all installation checks from outside the tools tree with:

```bash
cd /tmp
/rsrch3/scratch/epi/scheet/PROJECTS/GuY/cryptic/RUN/prototype/tools/tests/smoke.sh
```

Readiness states are authoritative in `tools/manifests/versions.tsv`:

- `READY`: installed and smoke-tested.
- `PENDING_LICENSE`: licensed installer is not yet available.
- `CORE_READY_PENDING_RESOURCES`: code works, but required licensed/large data is absent.
- `INSTALLED_GRCH37_ONLY`: installed but incompatible with this GRCh38 cohort.
- `INSTALLED_LONG_READ_REQUIRED`: installed but requires long-read-derived inputs.

The durable verification summary is
`tools/manifests/installation-report.txt`; exact package inventories and source
commits are in `tools/manifests/`.

## CORIN-to-neoantigen workflow

The final three SyQADA tasks connect differential splicing to HLA-aware SNAF
prediction:

- **Step 6, `06-corin-junction-filter/output`:** reads the validated Step 5
  AltAnalyze matrix and event statistics. It keeps a junction only when the
  mean CORIN PSI exceeds the mean DMSO PSI by at least 0.10 and both CORIN
  replicates exceed both DMSO replicates. The primary output is
  `corin_induced_junction_counts.tsv`.
- **Step 7, `07-optitype-hla/output/<sample>`:** reads the four selected paired
  FASTQs from Step 2, runs OptiType 1.3.5 in RNA mode, and normalizes each
  sample's class I call into `hla_call.json` and `hla_call.tsv`.
- **Step 8, `08-snaf-neoantigen/output`:** reads the Step 6 matrix and all four
  Step 7 HLA calls, then runs SNAF 0.7.0 with NetMHCpan 4.2b. At each of HLA-A,
  HLA-B, and HLA-C, the exact unordered allele pair must be supported by at
  least three of four samples. A 2-versus-2 split is an error, and homozygous
  pairs remain homozygous. Key outputs are `consensus_hla.json`,
  `after_prediction.p`, `T_candidates/T_antigen_candidates_all.txt`, and
  `snaf_qc.json`.

Step 6 identifies junctions whose measured splicing pattern is CORIN-induced
in this four-sample experiment. Step 8 predicts peptides and HLA binding from
those junctions. These are computational neoantigen candidates, not evidence
of peptide presentation, T-cell recognition, or experimental validation.

## Resource and license boundaries

- **MAJIQ:** obtain the current academic installer URL through the official
  MAJIQ license process. Record its checksum, install it into a dedicated
  project prefix, run the MAJIQ and VOILA help checks, and only then change the
  status from `PENDING_LICENSE` to `READY`. No placeholder prefix was created.
- **IRIS:** the core IRIS 2.0.1 package is installed. Full operation requires
  the official IRIS reference database (approximately 400 GB) and a separately
  licensed IEDB installation. Provision and validate both resources before
  changing `CORE_READY_PENDING_RESOURCES`; do not create empty placeholders.
- **ASNEO:** the pinned release supports GRCh37/hg19 only. The wrapper rejects
  GRCh38/hg38 inputs. The managed NetMHCpan is wired, but an authorized
  NetCTLpan installation is still required for end-to-end prediction.
- **TS-SNAD:** this is a long-read workflow. Steps 1-2 require SQANTI3-derived
  junction outputs and the external GTEx junction matrix. Step 4 also requires
  `/usr/bin/blastp`, which is absent on this cluster. Bundled examples for Steps
  3 and 5 pass; the current short-read GSE280449 cohort cannot run the complete
  TS-SNAD workflow without those additional inputs and BLASTP.
