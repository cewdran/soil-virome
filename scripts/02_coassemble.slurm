#!/usr/bin/env bash
#SBATCH --job-name=assemble_virome
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=400G
#SBATCH --time=7-00:00:00
#SBATCH --partition=standard
#SBATCH --output=%x.%j.out

set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO_DIR=$(cd "${SCRIPT_DIR}/.." && pwd)
READS_DIR=$(realpath "${1:?Usage: 02_coassemble.slurm READS_DIR OUTPUT_DIR [MANIFEST]}")
OUTPUT_DIR=${2:?Usage: 02_coassemble.slurm READS_DIR OUTPUT_DIR [MANIFEST]}
MANIFEST=${3:-"${REPO_DIR}/config/samples.tsv"}
THREADS=${SLURM_CPUS_PER_TASK:-80}
MEMORY_GB=${SPADES_MEMORY_GB:-400}

if [[ -n "${SPADES_BIN_DIR:-}" ]]; then
    METAVIRAL_SPADES="${SPADES_BIN_DIR}/metaviralspades.py"
    META_SPADES="${SPADES_BIN_DIR}/metaspades.py"
else
    METAVIRAL_SPADES=$(command -v metaviralspades.py)
    META_SPADES=$(command -v metaspades.py)
fi

[[ -x "${METAVIRAL_SPADES}" ]] || { echo "metaviralspades.py was not found" >&2; exit 1; }
[[ -x "${META_SPADES}" ]] || { echo "metaspades.py was not found" >&2; exit 1; }

mkdir -p "${OUTPUT_DIR}/datasets" "${OUTPUT_DIR}/assemblies"
mapfile -t groups < <(awk -F '\t' 'NR > 1 {if (!seen[$1]++) print $1}' "${MANIFEST}")

for group in "${groups[@]}"; do
    dataset="${OUTPUT_DIR}/datasets/${group}.yaml"
    python "${4:-${SCRIPT_DIR}/make_spades_dataset.py}" \
        --manifest "${MANIFEST}" \
        --group "${group}" \
        --reads-dir "${READS_DIR}" \
        --output "${dataset}"

    "${METAVIRAL_SPADES}" \
        --dataset "${dataset}" \
        -o "${OUTPUT_DIR}/assemblies/${group}_viral" \
        -t "${THREADS}" -m "${MEMORY_GB}"

    "${META_SPADES}" \
        --dataset "${dataset}" \
        -o "${OUTPUT_DIR}/assemblies/${group}_meta" \
        -t "${THREADS}" -m "${MEMORY_GB}"
done
