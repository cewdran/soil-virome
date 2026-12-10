#!/usr/bin/env bash
# Assemble one group of unspiked soil read pairs with the parameters used on Puma.
set -euo pipefail
r1=${1:?Usage: assemble.sh PAIRED_R1 PAIRED_R2 NEW_OUTPUT_DIR}
r2=${2:?Specify the matching R2 input}
out=${3:?Specify a new output directory}
[[ -r "$r1" && -r "$r2" ]] || { echo 'Both paired FASTQ files must be readable.' >&2; exit 1; }
command -v penguin >/dev/null
mkdir -p "$(dirname "$out")"
mkdir "$out"
penguin guided_nuclassemble "$r1" "$r2" "$out/nucleotide_contigs.fasta" "$out/tmp" \
    --threads 16 --split-memory-limit 60G
