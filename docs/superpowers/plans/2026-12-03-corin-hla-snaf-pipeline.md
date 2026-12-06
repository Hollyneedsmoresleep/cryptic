# CORIN HLA SNAF Pipeline Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Extend the prototype SyQADA workflow with reproducible CORIN-induced junction filtering, four-sample OptiType HLA class I typing, consensus HLA calling, and full SNAF peptide/HLA-binding prediction.

**Architecture:** Step 6 is a deterministic Python summary job over the validated AltAnalyze outputs. Step 7 is four independent OptiType generate jobs over the selected paired RNA FASTQs. Step 8 is a Python summary job run through the managed SNAF environment; it derives a conservative HLA consensus from normalized Step 7 JSON records, preserves the Step 6 matrix order, runs SNAF with the managed GTEx/reference data and NetMHCpan, and validates durable outputs.

**Tech Stack:** SyQADA 2.5 protocol/templates, Python 3 standard library plus pandas in the SNAF environment, Bash, OptiType 1.3.5, SNAF 0.7.0, NetMHCpan 4.2b, `unittest`, LSF.

**Spec:** `docs/superpowers/specs/2026-12-03-corin-hla-snaf-pipeline-design.md`

## Global Constraints

- The authoritative project is `/rsrch3/scratch/epi/scheet/PROJECTS/GuY/cryptic`; all inspection, patching, testing, and verification occur on the cluster through SSH.
- The pipeline root is `/rsrch3/scratch/epi/scheet/PROJECTS/GuY/cryptic/RUN/prototype`; cluster scripts invoke `python`, not `python3`.
- Step 6 requires `mean PSI(CORIN) - mean PSI(DMSO) >= 0.10` and `min PSI(CORIN) > max PSI(DMSO)`.
- AltAnalyze `dPSI` is a magnitude only and must never determine CORIN direction.
- The two CORIN and two DMSO replicates come from `control/prototype.altanalyze.samples`; the output matrix retains the exact AltAnalyze sample-column order.
- Step 7 runs OptiType independently for all four selected paired RNA FASTQ samples and preserves every per-sample call.
- Step 8 requires the same unordered two-allele pair at each HLA-A, HLA-B, and HLA-C locus in at least three of four samples; otherwise it fails.
- The six consensus class I alleles are repeated for all four SNAF matrix columns because all samples are SK-MEL-28 replicates.
- SNAF runs with `PYTHONNOUSERSITE=1`, `PROTOCOL_BUFFERS_PYTHON_IMPLEMENTATION=python`, an output-local `assets/` directory, managed `SNAFDATADIR`, and `tools/bin/netMHCpan`.
- A valid zero-candidate SNAF run records zero in QC and emits an empty candidate table with headers; it never fabricates candidates.
- After any SyQADA file patch, stop and obtain fresh explicit approval for each exact SyQADA command before running it.

## Review Focus

- AltAnalyze rows with blank or `NA` PSI values must be excluded and counted in QC; an unexpected non-numeric PSI token must fail Step 6. Task 1 tests both cases.
- Matrix labels with the native `.bed` suffix must map exactly once to manifest sample names while preserving native matrix order. Task 1 tests a permuted native order and an unmapped label.
- OptiType can report homozygous alleles and multiple enumeration rows; duplicate alleles within a locus are valid, and only the first/best result row is normalized. Task 3 tests both cases.
- One discordant OptiType replicate is allowed, but a 2-versus-2 locus split has no three-of-four consensus and must fail. Task 5 tests both cases.
- SNAF may produce no candidates after translation, binding, or tumor-specificity filtering; Step 8 must still distinguish a valid empty result from missing/corrupt outputs. Task 5 tests both paths.

---

### Task 1: Implement the CORIN junction filter

**Files:**

- Create: `RUN/prototype/workflows/scripts/filter_corin_junctions.py`
- Create: `RUN/prototype/workflows/scripts/test_corin_junction_filter.py`

**Interfaces:**

- Consumes: `--altanalyze-dir PATH`, `--samples PATH`, `--output-dir PATH`, and `--min-delta-psi FLOAT` (default `0.10`).
- Produces: `FilterResult(sample_order, selected_count, excluded_missing_psi_count)` internally; `corin_induced_junction_counts.tsv`, `corin_induced_events.tsv`, and `corin_filter_qc.json` on disk.
- Exposes: `read_sample_conditions(path: Path) -> SampleConditions`, `select_corin_events(event_path: Path, conditions: SampleConditions, min_delta_psi: float) -> list[SelectedEvent]`, and `write_filtered_outputs(matrix_path: Path, selected: list[SelectedEvent], sample_order: list[str], output_dir: Path) -> dict`.

- [ ] **Step 1: Write failing directionality and reproducibility tests**

  Add `test_selects_only_directional_replicate_consistent_events` with events that separately pass delta only, concordance only, both rules, and neither rule. Assert that only the row satisfying both rules is written and its appended statistics are `corin_mean=0.80`, `dmso_mean=0.20`, and `delta_psi=0.60`.

- [ ] **Step 2: Run the focused test and confirm the expected failure**

  Run: `cd RUN/prototype && python workflows/scripts/test_corin_junction_filter.py -v`

  Expected: FAIL because `filter_corin_junctions.py` does not exist.

- [ ] **Step 3: Implement sample parsing and event selection**

  Require exactly four unique manifest samples, two case-insensitive `corin` and two case-insensitive `DMSO`. Normalize event-table sample columns by removing one terminal `.bed`; parse PSI as finite values in `[0,1]`; skip and count blank/`NA` rows; fail on other invalid tokens. Select by the two exact global thresholds and reject duplicated selected `Examined-Junction` values.

- [ ] **Step 4: Add failing matrix-order and join tests**

  Add `test_preserves_native_matrix_order_and_exact_join`, `test_rejects_unmapped_matrix_sample`, `test_rejects_duplicate_matrix_junction`, `test_skips_na_psi_and_counts_it`, and `test_rejects_invalid_psi_token`. Assert native order `01,04,02,03`, one-to-one selected-junction joins, and QC counters.

- [ ] **Step 5: Implement exact matrix joining and atomic output writes**

  Resolve the two Step 5 paths beneath `--altanalyze-dir`, require every selected junction exactly once in the matrix, write into an output-local staging directory, then rename complete files into place. The count table retains the matrix's first-column name and exact sample order; the event table retains source columns plus `CORIN_mean_PSI`, `DMSO_mean_PSI`, and `delta_PSI`.

- [ ] **Step 6: Run the complete Step 6 unit test file**

  Run: `cd RUN/prototype && python workflows/scripts/test_corin_junction_filter.py -v`

  Expected: all tests PASS.

- [ ] **Step 7: Commit the filter implementation**

  ```bash
  git add RUN/prototype/workflows/scripts/filter_corin_junctions.py RUN/prototype/workflows/scripts/test_corin_junction_filter.py
  git commit -m "feat: filter reproducible CORIN junctions"
  ```

### Task 2: Wire Step 6 into SyQADA

**Files:**

- Create: `RUN/prototype/workflows/templates/corin-junction-filter.template`
- Modify: `RUN/prototype/control/prototype.protocol`
- Modify: `RUN/prototype/control/prototype.config`
- Create: `RUN/prototype/workflows/scripts/test_corin_snaf_configuration.py`

**Interfaces:**

- Consumes: Step 5 output directory through `{inputdir}`, `{altanalyze_samples}`, and `{corin_min_delta_psi}`.
- Produces: one summary task named `corin-junction-filter` whose validated files live in `06-corin-junction-filter/output`.

- [ ] **Step 1: Write failing Step 6 protocol/template tests**

  Add `test_step_6_is_summary_after_altanalyze`, `test_step_6_template_placeholders_have_configuration`, and `test_step_6_template_requires_all_three_outputs`. Assert `jobgeneration = summary`, `inputdir = altanalyze-splicing`, queue `medium`, and exact output filenames.

- [ ] **Step 2: Run the configuration test and verify it fails**

  Run: `cd RUN/prototype && python workflows/scripts/test_corin_snaf_configuration.py -v`

  Expected: FAIL because Step 6 and its template are absent.

- [ ] **Step 3: Add the Step 6 template and configuration**

  The template invokes `python {project_root}/workflows/scripts/filter_corin_junctions.py` with `{inputdir}`, `{outputdir}`, `{altanalyze_samples}`, and `{corin_min_delta_psi}`, verifies all three outputs are nonempty, then calls `{touch_output}`. Add `corin_min_delta_psi : 0.10` to the config.

- [ ] **Step 4: Add the Step 6 protocol task**

  Append `corin-junction-filter` after Step 5 as a `summary` job on `medium`, `H1`, 4 GB, 1 processor, with `inputdir = altanalyze-splicing`.

- [ ] **Step 5: Run Step 6 tests and existing AltAnalyze regression tests**

  Run: `cd RUN/prototype && python workflows/scripts/test_corin_snaf_configuration.py -v && python workflows/scripts/test_altanalyze_workflow.py -v`

  Expected: all tests PASS.

- [ ] **Step 6: Commit Step 6 wiring**

  ```bash
  git add RUN/prototype/control/prototype.protocol RUN/prototype/control/prototype.config RUN/prototype/workflows/templates/corin-junction-filter.template RUN/prototype/workflows/scripts/test_corin_snaf_configuration.py
  git commit -m "feat: add CORIN junction filter task"
  ```

### Task 3: Implement normalized OptiType calls

**Files:**

- Create: `RUN/prototype/tools/bin/optitype`
- Create: `RUN/prototype/workflows/scripts/validate_optitype_result.py`
- Create: `RUN/prototype/workflows/scripts/test_optitype_hla.py`

**Interfaces:**

- Consumes: two paired FASTQ paths, output directory, and sample prefix through the OptiType wrapper; validator consumes `<sample>_result.tsv` and `--sample SAMPLE`.
- Produces: per-sample `hla_call.json` with `sample`, normalized `HLA-A`/`HLA-B`/`HLA-C` two-allele arrays, `objective`, and `source_result`; also `hla_call.tsv` with one normalized row.
- Exposes: `normalize_allele(locus: str, value: str) -> str` and `parse_optitype_result(path: Path, sample: str) -> HlaCall`.

- [ ] **Step 1: Write failing OptiType parsing tests**

  Add `test_normalizes_first_best_result_row`, `test_allows_homozygous_locus`, `test_rejects_missing_locus_column`, `test_rejects_wrong_locus_prefix`, and `test_rejects_non_numeric_objective`. Assert output alleles use `HLA-A*02:01` form and the second enumeration row is ignored.

- [ ] **Step 2: Run the parser tests and verify failure**

  Run: `cd RUN/prototype && python workflows/scripts/test_optitype_hla.py -v`

  Expected: FAIL because the validator and wrapper do not exist.

- [ ] **Step 3: Implement the OptiType result validator**

  Parse required columns `A1,A2,B1,B2,C1,C2,Objective`; use the first data row; accept equal alleles for homozygous calls; normalize optional leading `HLA-`; require exact locus prefixes; write JSON and TSV atomically.

- [ ] **Step 4: Implement the isolated OptiType wrapper**

  `tools/bin/optitype` loads `optitype/1.3.5`, activates `optitype-1.3.5`, unsets `PYTHONHOME`/`PYTHONPATH`, verifies `OptiTypePipeline.py` resolves inside the managed environment, and `exec`s it with received arguments.

- [ ] **Step 5: Add a fake-executable wrapper test and run all OptiType tests**

  Test that the validator rejects absent/empty result files and that wrapper source contains the pinned module/environment and `exec`. Run: `cd RUN/prototype && python workflows/scripts/test_optitype_hla.py -v`

  Expected: all tests PASS.

- [ ] **Step 6: Commit OptiType normalization**

  ```bash
  git add RUN/prototype/tools/bin/optitype RUN/prototype/workflows/scripts/validate_optitype_result.py RUN/prototype/workflows/scripts/test_optitype_hla.py
  git commit -m "feat: normalize OptiType HLA calls"
  ```

### Task 4: Wire four OptiType jobs into SyQADA

**Files:**

- Create: `RUN/prototype/workflows/templates/optitype-hla.template`
- Modify: `RUN/prototype/control/prototype.protocol`
- Modify: `RUN/prototype/control/prototype.config`
- Modify: `RUN/prototype/workflows/scripts/test_corin_snaf_configuration.py`

**Interfaces:**

- Consumes: `control/prototype.altanalyze.samples` and paired files at `{inputdir}/{sample:srr}/fastq/{sample:srr}_1.fastq.gz` and `_2.fastq.gz` from Step 2.
- Produces: four generated job directories under `07-optitype-hla/output/<sample>/`, each containing the raw OptiType result, `hla_call.json`, and `hla_call.tsv`.

- [ ] **Step 1: Write failing Step 7 wiring tests**

  Add `test_step_7_generates_four_selected_samples`, `test_step_7_reads_paired_fastqs_from_step_2`, and `test_step_7_validates_normalized_outputs`. Assert `jobgeneration = generate`, `inputdir = sra-fastq`, selected sample manifest, and `max_bolus = 4`.

- [ ] **Step 2: Run the wiring tests and verify failure**

  Run: `cd RUN/prototype && python workflows/scripts/test_corin_snaf_configuration.py -v`

  Expected: FAIL because Step 7 is absent.

- [ ] **Step 3: Add the Step 7 template and config path**

  Add `optitype : /rsrch3/scratch/epi/scheet/PROJECTS/GuY/cryptic/RUN/prototype/tools/bin/optitype`. The template verifies both FASTQs, creates `{outputdir}/{sample}`, calls `{optitype} --input READ1 READ2 --rna --outdir SAMPLE_DIR --prefix {sample}`, validates `<sample>_result.tsv`, verifies both normalized call files, then calls `{touch_output}`.

- [ ] **Step 4: Add the Step 7 protocol task**

  Append `optitype-hla` after Step 6 as a generated `medium` task with `H12`, 16 GB, 4 processors, `control/$PROJECT.altanalyze.samples`, `max_bolus = 4`, and `inputdir = sra-fastq`.

- [ ] **Step 5: Run all Step 7 and configuration tests**

  Run: `cd RUN/prototype && python workflows/scripts/test_optitype_hla.py -v && python workflows/scripts/test_corin_snaf_configuration.py -v`

  Expected: all tests PASS.

- [ ] **Step 6: Commit Step 7 wiring**

  ```bash
  git add RUN/prototype/control/prototype.protocol RUN/prototype/control/prototype.config RUN/prototype/workflows/templates/optitype-hla.template RUN/prototype/workflows/scripts/test_corin_snaf_configuration.py
  git commit -m "feat: add four-sample OptiType task"
  ```

### Task 5: Implement consensus HLA calling and the SNAF driver

**Files:**

- Modify: `RUN/prototype/tools/bin/snaf-python`
- Create: `RUN/prototype/workflows/scripts/run_snaf_neoantigen.py`
- Create: `RUN/prototype/workflows/scripts/test_snaf_neoantigen.py`

**Interfaces:**

- Consumes: `--junction-matrix PATH`, `--optitype-dir PATH`, `--samples PATH`, `--snaf-data PATH`, `--netmhcpan PATH`, `--output-dir PATH`, `--cores INT`, and `--consensus-min-support 3`.
- Produces: `consensus_hla.json`, `consensus_hla.tsv`, `after_prediction.p`, SNAF `frequency_stage*.txt`/`burden_stage*.txt`, `T_candidates/T_antigen_candidates_all.txt`, and `snaf_qc.json`.
- Exposes: `load_hla_calls(root: Path, sample_names: list[str]) -> dict[str, HlaCall]`, `derive_consensus(calls: dict[str, HlaCall], min_support: int = 3) -> HlaConsensus`, `align_hlas_to_matrix(matrix_columns: list[str], consensus: HlaConsensus, sample_names: list[str]) -> list[list[str]]`, and `run_snaf(args) -> dict`.

- [ ] **Step 1: Write failing HLA consensus tests**

  Add `test_accepts_three_of_four_exact_pairs`, `test_rejects_two_two_split`, `test_pair_order_is_irrelevant`, `test_preserves_homozygous_pair`, and `test_rejects_missing_sample_call`. Assert the consensus JSON records per-locus support counts and the contributing samples.

- [ ] **Step 2: Run the focused tests and verify failure**

  Run: `cd RUN/prototype && python workflows/scripts/test_snaf_neoantigen.py -v`

  Expected: FAIL because the SNAF driver is absent.

- [ ] **Step 3: Implement consensus and sample-order alignment**

  Load each `<optitype-dir>/<sample>/hla_call.json`; compare sorted allele pairs independently at A/B/C; require support `>=3`; emit alleles in A1,A2,B1,B2,C1,C2 order. Strip one terminal `.bed` only for matching matrix columns to manifest samples, require exact one-to-one coverage, and return one copy of the six consensus alleles per original matrix column.

- [ ] **Step 4: Add failing SNAF orchestration tests with a fake `snaf` module**

  Add `test_initializes_managed_references_and_netmhcpan`, `test_passes_hlas_in_matrix_order`, `test_requires_prediction_pickle_and_candidate_table`, `test_records_valid_zero_candidates`, and `test_rejects_missing_outputs`. The fake records calls to `initialize`, `JunctionCountMatrixQuery`, `run`, and `generate_results` without invoking licensed prediction software.

- [ ] **Step 5: Implement lazy SNAF orchestration and QC**

  Import `snaf` only inside `run_snaf`. Read the filtered matrix with `index_col=0`; create `output/assets`; change the working directory to `output`; call `snaf.initialize(df, db_dir=snaf_data, gtex_mode='count', software_path=netmhcpan, binding_method='netMHCpan', t_min=20, n_max=3)`; construct `JunctionCountMatrixQuery(df, cores=cores, outdir=output)`; call `run(..., strict=False, name='after_prediction.p')` and `generate_results(...)`. Write consensus files before SNAF starts and QC only after output validation.

- [ ] **Step 6: Implement explicit zero-candidate handling**

  When SNAF completes translation/binding with zero candidates, preserve `after_prediction.p`, skip `generate_results`, and create `T_candidates/T_antigen_candidates_all.txt` with the tab-separated header `sample,peptide,uid,junction_count,phase,evidences,hla,binding_affinity,immunogenicity,n_sample,coord,symbol` and no rows. Write `candidate_count: 0` with `status: PASS` in QC. Do not catch import, reference, predictor, or corrupt-output errors as zero-candidate results.

- [ ] **Step 7: Harden the managed SNAF launcher**

  Export `PYTHONNOUSERSITE=1` and `PROTOCOL_BUFFERS_PYTHON_IMPLEMENTATION=python` after unsetting `PYTHONHOME`/`PYTHONPATH`; retain the existing managed-Python and `SNAFDATADIR` guards.

- [ ] **Step 8: Run all SNAF driver tests and an import preflight**

  Run: `cd RUN/prototype && python workflows/scripts/test_snaf_neoantigen.py -v`

  Run: `mkdir -p RUN/prototype/project-tmp/snaf-import-smoke/assets && cd RUN/prototype/project-tmp/snaf-import-smoke && ../../tools/bin/snaf-python -c 'import snaf; print(snaf.__file__)'`

  Expected: all unit tests PASS and import resolves to `/risapps/rhel8/miniforge3/24.5.0-0/envs/snaf-0.7.0/...` without the protobuf descriptor error.

- [ ] **Step 9: Commit the SNAF implementation**

  ```bash
  git add RUN/prototype/tools/bin/snaf-python RUN/prototype/workflows/scripts/run_snaf_neoantigen.py RUN/prototype/workflows/scripts/test_snaf_neoantigen.py
  git commit -m "feat: run SNAF with consensus HLA calls"
  ```

### Task 6: Wire Step 8 and validate the complete static pipeline

**Files:**

- Create: `RUN/prototype/workflows/templates/snaf-neoantigen.template`
- Modify: `RUN/prototype/control/prototype.protocol`
- Modify: `RUN/prototype/control/prototype.config`
- Modify: `RUN/prototype/workflows/scripts/test_corin_snaf_configuration.py`
- Modify: `RUN/prototype/tools/README.md`

**Interfaces:**

- Consumes: Step 7 through `{inputdir}`, Step 6 through `{corin_filter_output}`, `{altanalyze_samples}`, `{snaf_python}`, `{snaf_data}`, and `{netmhcpan}`.
- Produces: one summary task named `snaf-neoantigen` in `08-snaf-neoantigen/output`, with the required consensus, prediction, candidate, and QC files.

- [ ] **Step 1: Write failing Step 8 wiring tests**

  Add `test_step_8_is_summary_after_optitype`, `test_step_8_consumes_step_6_matrix`, `test_step_8_template_placeholders_have_configuration`, and `test_step_8_requires_consensus_prediction_candidates_and_qc`.

- [ ] **Step 2: Run the wiring tests and verify failure**

  Run: `cd RUN/prototype && python workflows/scripts/test_corin_snaf_configuration.py -v`

  Expected: FAIL because Step 8 is absent.

- [ ] **Step 3: Add exact Step 8 configuration paths**

  Add absolute cluster values for `corin_filter_output`, `snaf_python`, `snaf_data`, and `netmhcpan`. Do not use shell `$VAR` syntax in config values because SyQADA 2.5's environment expansion path is broken for invalid dollar expressions.

- [ ] **Step 4: Add the Step 8 template**

  Invoke `{snaf_python} {project_root}/workflows/scripts/run_snaf_neoantigen.py` with the Step 6 matrix, Step 7 root, sample manifest, managed references, NetMHCpan wrapper, `{outputdir}`, 8 cores, and support 3. Require nonempty consensus JSON/TSV, prediction pickle, candidate table (header-only allowed), and QC JSON before `{touch_output}`.

- [ ] **Step 5: Add the Step 8 protocol task**

  Append `snaf-neoantigen` as a `summary` task on `medium`, `H12`, 32 GB, 8 processors, with `inputdir = optitype-hla`.

- [ ] **Step 6: Document the three new steps and interpretation boundary**

  Update `tools/README.md` with input/output locations, the 3-of-4 consensus rule, managed software versions, and the distinction between CORIN-induced junction selection and predicted—not experimentally validated—neoantigens.

- [ ] **Step 7: Run the complete static regression suite**

  Run:

  ```bash
  cd RUN/prototype
  python workflows/scripts/test_altanalyze_workflow.py -v
  python workflows/scripts/test_corin_junction_filter.py -v
  python workflows/scripts/test_optitype_hla.py -v
  python workflows/scripts/test_snaf_neoantigen.py -v
  python workflows/scripts/test_corin_snaf_configuration.py -v
  ```

  Expected: all tests PASS.

- [ ] **Step 8: Run a non-SyQADA real-data Step 6 smoke test**

  Run the filter into `RUN/prototype/project-tmp/corin-snaf-smoke/step6`; assert QC reports 4 samples and 2,402 selected junctions, and compare the matrix header/order to the validated Step 5 matrix. This is an isolated smoke test and must not write into `06-corin-junction-filter/output`.

- [ ] **Step 9: Commit Step 8 wiring and documentation**

  ```bash
  git add RUN/prototype/control/prototype.protocol RUN/prototype/control/prototype.config RUN/prototype/workflows/templates/snaf-neoantigen.template RUN/prototype/workflows/scripts/test_corin_snaf_configuration.py RUN/prototype/tools/README.md
  git commit -m "feat: complete CORIN HLA SNAF workflow"
  ```

### Task 7: Cluster review, smoke job, and SyQADA approval gate

**Files:**

- Create during execution: `RUN/prototype/project-tmp/corin-snaf-smoke/snaf-smoke.lsf`
- Produce during execution: `RUN/prototype/project-tmp/corin-snaf-smoke/logs/` and `output/`

**Interfaces:**

- Consumes: a deterministic five-junction slice of the Step 6 smoke matrix and fixture HLA JSON derived from the consensus logic.
- Produces: cluster smoke logs, `after_prediction.p`, candidate table, and `snaf_qc.json`; no production SyQADA state changes.

- [ ] **Step 1: Review the complete diff against the design**

  Verify every required output, failure condition, threshold, sample mapping, environment guard, and protocol dependency. Confirm `git status --short` contains no unrelated changes.

- [ ] **Step 2: Check current LSF queue constraints before writing the smoke wrapper**

  Inspect the actual `medium` queue runtime and memory constraints, then create a BSUB script with persistent logs, explicit 8-core/32-GB requests within the reported limits, and the cluster paths above.

- [ ] **Step 3: Submit and monitor the five-junction SNAF smoke job**

  Submit the wrapper, wait about two minutes for the first status/log check, then monitor to completion. PASS requires exit 0, managed SNAF import, consensus creation, prediction pickle, candidate table (possibly header-only), and `snaf_qc.json` with `status: PASS`.

- [ ] **Step 4: Run final verification and record evidence**

  Re-run the full static suite, inspect smoke outputs, and record commands/results in the task handoff. Do not claim success from file existence alone.

- [ ] **Step 5: Stop for fresh exact-command approval before SyQADA**

  Present the exact proposed recovery command from the pipeline root:

  ```bash
  syqada-2.5 repend 05-altanalyze-splicing
  ```

  Do not run it until the user explicitly approves that command. After Step 5 is successfully restored, present the exact next `syqada-2.5 resume` command for a separate approval before creating/submitting Steps 6-8.
