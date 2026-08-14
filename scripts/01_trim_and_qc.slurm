#!/usr/bin/env bash
#SBATCH --job-name=trim_virome
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=80G
#SBATCH --time=1-00:00:00
#SBATCH --partition=standard
#SBATCH --output=%x.%j.out

set -euo pipefail

RAW_DIR=$(realpath "${1:?Usage: 01_trim_and_qc.slurm RAW_DIR ADAPTERS_FA [OUTPUT_DIR]}")
ADAPTERS_FA=$(realpath "${2:?Usage: 01_trim_and_qc.slurm RAW_DIR ADAPTERS_FA [OUTPUT_DIR]}")
OUTPUT_DIR=${3:-"${RAW_DIR}/adapter_trimmed"}
THREADS=${SLURM_CPUS_PER_TASK:-16}

command -v bbduk.sh >/dev/null 2>&1 || { echo "bbduk.sh was not found" >&2; exit 1; }
command -v fastqc >/dev/null 2>&1 || { echo "fastqc was not found" >&2; exit 1; }

mkdir -p "${OUTPUT_DIR}" "${OUTPUT_DIR}/fastqc"
shopt -s nullglob
r1_files=("${RAW_DIR}"/*_1.fastq.gz)
(( ${#r1_files[@]} > 0 )) || { echo "No *_1.fastq.gz files found in ${RAW_DIR}" >&2; exit 1; }

trimmed_files=()
for r1 in "${r1_files[@]}"; do
    stem=$(basename "${r1}" _1.fastq.gz)
    r2="${RAW_DIR}/${stem}_2.fastq.gz"
    [[ -f "${r2}" ]] || { echo "Missing mate: ${r2}" >&2; exit 1; }

    out1="${OUTPUT_DIR}/${stem}_1.fastq.gz"
    out2="${OUTPUT_DIR}/${stem}_2.fastq.gz"

    bbduk.sh \
        in1="${r1}" in2="${r2}" \
        out1="${out1}" out2="${out2}" \
        ref="${ADAPTERS_FA}" \
        ktrim=r k=23 mink=8 hdist=1 \
        tpe=t tbo=t barcodefilter=t chastityfilter=t \
        minlen=100 ftm=5 threads="${THREADS}"

    trimmed_files+=("${out1}" "${out2}")
done

fastqc --threads "${THREADS}" --outdir "${OUTPUT_DIR}/fastqc" "${trimmed_files[@]}"
