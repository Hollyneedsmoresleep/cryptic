#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
    echo "Usage: $0 CORES" >&2
    exit 64
fi

cores=$1
[[ "$cores" =~ ^[1-9][0-9]*$ ]] || {
    echo "ERROR: CORES must be a positive integer: $cores" >&2
    exit 1
}

export LC_ALL=C
cd /mnt

for required in expected_groups.original.txt expected_comps.original.txt; do
    [[ -s "$required" ]] || {
        echo "ERROR: required AltAnalyze design file is missing: /mnt/$required" >&2
        exit 1
    }
done

shopt -s nullglob
bams=(/mnt/bam/*.bam)
if [[ ${#bams[@]} -ne 24 ]]; then
    echo "ERROR: expected 24 prepared BAMs; found ${#bams[@]}" >&2
    exit 1
fi

run_bam_to_bed() {
    local bam_file=$1
    echo "Extracting junctions and exons from $bam_file"
    python /usr/src/app/altanalyze/import_scripts/BAMtoJunctionBED.py \
        --i "/mnt/bam/$bam_file" \
        --species Hs \
        --r /usr/src/app/altanalyze/AltDatabase/EnsMart91/ensembl/Hs/Hs_Ensembl_exon.txt \
        || return 1
    python /usr/src/app/altanalyze/import_scripts/BAMtoExonBED.py \
        --i "/mnt/bam/$bam_file" \
        --r /usr/src/app/altanalyze/AltDatabase/EnsMart91/ensembl/Hs/Hs.bed \
        --s Hs \
        || return 1
}

export -f run_bam_to_bed
export TMPDIR=/tmp
printf '%s\n' "${bams[@]##*/}" > /mnt/samples.txt
parallel --halt soon,fail=1 -P "$cores" run_bam_to_bed :::: /mnt/samples.txt

mkdir /mnt/bed
bed_files=(/mnt/bam/*.bed)
if [[ ${#bed_files[@]} -lt 24 ]]; then
    echo "ERROR: BAM conversion produced only ${#bed_files[@]} BED files" >&2
    exit 1
fi
mv "${bed_files[@]}" /mnt/bed/
junction_beds=(/mnt/bed/*__junction.bed)
if [[ ${#junction_beds[@]} -ne 24 ]]; then
    echo "ERROR: expected 24 junction BED files; found ${#junction_beds[@]}" >&2
    exit 1
fi
while IFS=$'\t' read -r bed_name _; do
    expected_junction="/mnt/bed/${bed_name%.bed}__junction.bed"
    if [[ ! -s "$expected_junction" ]]; then
        echo "ERROR: missing or empty junction BED: $expected_junction" >&2
        exit 1
    fi
done < /mnt/expected_groups.original.txt

mkdir -p /mnt/altanalyze_output/ExpressionInput
cp /mnt/expected_groups.original.txt \
    /mnt/altanalyze_output/ExpressionInput/groups.original.txt
cp /mnt/expected_comps.original.txt \
    /mnt/altanalyze_output/ExpressionInput/comps.original.txt

python /usr/src/app/altanalyze/AltAnalyze.py \
    --species Hs \
    --platform RNASeq \
    --version EnsMart91 \
    --bedDir /mnt/bed \
    --output /mnt/altanalyze_output \
    --groupdir /mnt/altanalyze_output/ExpressionInput/groups.original.txt \
    --compdir /mnt/altanalyze_output/ExpressionInput/comps.original.txt \
    --expname original \
    --runGOElite no

echo "Pruning the raw junction-count matrix"
python /usr/src/app/prune.py
