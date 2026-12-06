# CORIN-Induced Splicing, HLA Typing, and SNAF Design

Date: 2026-12-03

## Intent

Extend the `prototype` SyQADA workflow after AltAnalyze so that it selects reproducible CORIN-induced splice junctions, infers the SK-MEL-28 HLA class I genotype with OptiType, and runs a full SNAF peptide and HLA-binding prediction analysis.

## Scope

The workflow will add three conceptual stages:

1. Filter AltAnalyze output for CORIN-induced, replicate-consistent junctions.
2. Run OptiType independently on all four RNA-seq samples.
3. Derive a consensus HLA genotype and run SNAF on the filtered junction-count matrix.

This design does not infer patient HLA genotypes, analyze class II HLA binding, select DMSO-induced junctions, or repair the existing arcasHLA environment.

## Selected Approach

All four samples are SK-MEL-28 replicates, so OptiType will type each sample independently from the paired RNA FASTQs. SNAF will use a conservative cell-line consensus rather than trusting a single replicate. This provides replicate validation of the HLA calls while retaining the full four-column expression matrix.

Alternatives considered were typing only one sample, which provides no replication check, and repairing arcasHLA, whose current environment has NumPy ABI incompatibilities. Both were rejected in favor of the installed OptiType module.

## Pipeline Contract

### Step 6: CORIN Junction Filter

Inputs:

- AltAnalyze PSI event annotation table from Step 5.
- AltAnalyze pruned junction-count matrix from Step 5.
- Explicit sample-to-condition mapping for the two CORIN and two DMSO replicates.

Selection rule:

- Compute `mean PSI(CORIN) - mean PSI(DMSO)`.
- Require the difference to be at least `0.10`.
- Require `min PSI(CORIN) > max PSI(DMSO)` so both CORIN replicates exceed both DMSO replicates.
- Join the selected `Examined-Junction` identifiers to the count matrix without changing sample order.

AltAnalyze `dPSI` is treated as a magnitude statistic and is not used to determine direction. On the current validated Step 5 output, this rule selects 2,402 junctions. A direct diagnostic recount found 2,420 events satisfying the strict replicate-order condition before the delta threshold, so the earlier 2,443 expectation was incompatible with the stated rule and has been corrected.

Outputs:

- `corin_induced_junction_counts.tsv`: SNAF-compatible junction counts with all four samples.
- `corin_induced_events.tsv`: selected event annotations and condition-level PSI statistics.
- `corin_filter_qc.json`: thresholds, sample mapping, input counts, selected counts, and join checks.

The step fails on missing or duplicated sample columns, duplicated selected junction identifiers, an empty result, or a non-exact matrix join.

### Step 7: OptiType HLA Typing

Run four independent OptiType RNA jobs, one for each paired FASTQ sample produced by Step 2. Each result must contain two alleles for each class I locus: HLA-A, HLA-B, and HLA-C.

The per-sample OptiType results are preserved as pipeline outputs so calls and confidence metrics can be audited. A missing or malformed result fails the corresponding job.

### Step 8: Consensus HLA and SNAF

Step 8 consumes the Step 6 junction-count matrix and all four Step 7 OptiType results.

For each HLA locus, the unordered two-allele pair must agree in at least three of the four samples. If that threshold is not met for any locus, the task fails instead of guessing. The resulting six class I alleles are assigned to all four matrix columns because the samples are replicates of the same cell line.

The task then runs the full SNAF workflow, including peptide generation and HLA-binding prediction. It will use the managed SNAF reference data and create its own `assets/` working directory. The SNAF launcher must isolate user Python packages and use the pure-Python protobuf implementation to avoid the currently observed TensorFlow/protobuf incompatibility.

Required outputs include:

- A machine-readable and human-readable consensus HLA call.
- The serialized SNAF prediction object.
- SNAF candidate tables, including peptide sequences and class I binding predictions.
- A run QC summary describing input junctions, samples, HLA calls, and candidate counts.

The task fails on inconsistent sample order, an invalid consensus, SNAF import/configuration errors, absent required result tables, or malformed predictions. A valid run that produces zero biological candidates is reported explicitly and is not converted into fabricated candidates.

## Validation Strategy

Implementation will add automated tests for:

- CORIN directionality and replicate-concordance filtering.
- Exact junction-to-matrix joins and stable sample order.
- HLA allele normalization and the three-of-four consensus rule.
- Missing, conflicting, and malformed OptiType results.
- SNAF launcher environment isolation and required-output validation.

A small smoke test will exercise the SNAF handoff before a full cohort run. Pipeline files will be verified on the cluster after each upload. SyQADA execution remains a separate, explicit approval gate after implementation.

## Dependency and Ordering Constraints

- Step 5 must be returned to a successful SyQADA state before downstream submission.
- Step 6 depends on Step 5.
- Step 7 depends on the paired FASTQs from Step 2 and can run independently of Steps 5 and 6 once FASTQs exist.
- Step 8 depends on successful Steps 6 and 7.
- The four-column order in the Step 6 matrix is authoritative and must match the HLA list passed to SNAF.
