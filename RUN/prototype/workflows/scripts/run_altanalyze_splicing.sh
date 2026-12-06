#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 6 ]]; then
    echo "Usage: $0 INPUT_DIR OUTPUT_DIR SAMPLE_FILE RUNTIME_DIR ALTANALYZE_IMAGE CORES" >&2
    exit 64
fi

input_dir=$1
output_dir=$2
sample_file=$3
runtime_dir=$4
altanalyze_image=$5
cores=$6
script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
staging_dir=

cleanup() {
    if [[ -n "$staging_dir" && -d "$staging_dir" ]]; then
        rm -rf -- "$staging_dir"
    fi
}
trap cleanup EXIT

fail() {
    echo "ERROR: $*" >&2
    exit 1
}

[[ -d "$input_dir" ]] || fail "STAR input directory does not exist: $input_dir"
[[ -d "$output_dir" ]] || fail "AltAnalyze output directory does not exist: $output_dir"
[[ -s "$sample_file" ]] || fail "AltAnalyze sample manifest is missing: $sample_file"
[[ "$cores" =~ ^[1-9][0-9]*$ ]] || fail "CORES must be a positive integer: $cores"
command -v python >/dev/null || fail "python is not available"

input_dir=$(readlink -f "$input_dir")
output_dir=$(readlink -f "$output_dir")
sample_file=$(readlink -f "$sample_file")

analysis_outputs_present() {
    [[ -s "$output_dir/expected_groups.original.txt" ]] &&
        [[ -s "$output_dir/expected_comps.original.txt" ]] &&
        [[ -s "$output_dir/samples.altanalyze.tsv" ]] &&
        [[ -s "$output_dir/altanalyze_output/ExpressionInput/groups.original.txt" ]] &&
        [[ -s "$output_dir/altanalyze_output/ExpressionInput/comps.original.txt" ]] &&
        [[ -s "$output_dir/altanalyze_output/ExpressionInput/counts.original.pruned.txt" ]] &&
        [[ -s "$output_dir/altanalyze_output/AltResults/AlternativeOutput/Hs_RNASeq_top_alt_junctions-PSI_EventAnnotation.txt" ]]
}

if analysis_outputs_present; then
    cmp -s "$sample_file" "$output_dir/samples.altanalyze.tsv" ||
        fail "existing AltAnalyze outputs do not match the active sample manifest"
    echo "Existing AltAnalyze outputs found; validating without rerunning AltAnalyze"
    python "$script_dir/validate_altanalyze_outputs.py" \
        --output-dir "$output_dir" \
        --expected-samples 24 \
        --expected-comparisons 6 \
        --qc-out "$output_dir/altanalyze_qc.json"
    echo "AltAnalyze Step 5 completed and validated: $output_dir"
    exit 0
fi

[[ -s "$altanalyze_image" ]] || fail "AltAnalyze image is missing: $altanalyze_image"
command -v samtools >/dev/null || fail "samtools is not available"
command -v apptainer >/dev/null || fail "apptainer is not available"

runtime_complete() {
    [[ -s "$runtime_dir/EnsMart91/ensembl/Hs/Hs_Ensembl_exon.txt" ]] &&
        [[ -s "$runtime_dir/EnsMart91/ensembl/Hs/Hs.bed" ]] &&
        [[ -s "$runtime_dir/Config/ArrayFileInfo.txt" ]]
}

if [[ -e "$runtime_dir" ]]; then
    runtime_complete || fail "AltAnalyze runtime exists but is incomplete: $runtime_dir"
else
    mkdir -p "$(dirname "$runtime_dir")"
    staging_dir=$(mktemp -d "${runtime_dir}.staging.XXXXXX")
    echo "Initializing writable AltAnalyze runtime in $runtime_dir"
    apptainer exec \
        --bind "$staging_dir:/stage" \
        "$altanalyze_image" \
        bash -c 'cp -a /usr/src/app/altanalyze/AltDatabase/EnsMart91 /stage/ && cp -a /usr/src/app/altanalyze/Config /stage/'
    [[ -s "$staging_dir/EnsMart91/ensembl/Hs/Hs_Ensembl_exon.txt" ]] ||
        fail "staged AltAnalyze exon database is missing"
    [[ -s "$staging_dir/EnsMart91/ensembl/Hs/Hs.bed" ]] ||
        fail "staged AltAnalyze junction BED is missing"
    [[ -s "$staging_dir/Config/ArrayFileInfo.txt" ]] ||
        fail "staged AltAnalyze configuration is missing"
    mv "$staging_dir" "$runtime_dir"
    staging_dir=
fi

python "$script_dir/prepare_altanalyze_inputs.py" \
    --input-dir "$input_dir" \
    --output-dir "$output_dir" \
    --samples "$sample_file"

shopt -s nullglob
bams=("$output_dir"/bam/*.bam)
[[ ${#bams[@]} -eq 24 ]] || fail "expected 24 prepared BAMs; found ${#bams[@]}"
for bam in "${bams[@]}"; do
    [[ -s "$bam.bai" ]] || fail "BAM index is missing: $bam.bai"
    samtools quickcheck -v "$bam"
done

echo "Running AltAnalyze on ${#bams[@]} BAMs with $cores cores"
apptainer exec \
    --pwd /mnt \
    --bind "$output_dir:/mnt" \
    --bind "$input_dir:$input_dir:ro" \
    --bind "$script_dir:/workflow:ro" \
    --bind "$runtime_dir/EnsMart91:/usr/src/app/altanalyze/AltDatabase/EnsMart91" \
    --bind "$runtime_dir/Config:/usr/src/app/altanalyze/Config" \
    "$altanalyze_image" bash /workflow/run_altanalyze_core.sh "$cores"

python "$script_dir/validate_altanalyze_outputs.py" \
    --output-dir "$output_dir" \
    --expected-samples 24 \
    --expected-comparisons 6 \
    --qc-out "$output_dir/altanalyze_qc.json"

echo "AltAnalyze Step 5 completed and validated: $output_dir"
