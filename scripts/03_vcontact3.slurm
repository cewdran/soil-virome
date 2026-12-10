#!/usr/bin/env bash
#SBATCH --job-name=vcontact3_virome
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=200G
#SBATCH --time=2-00:00:00
#SBATCH --partition=standard
#SBATCH --output=%x.%j.out

set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO_DIR=$(cd "${SCRIPT_DIR}/.." && pwd)
ASSEMBLY_DIR=$(realpath "${1:?Usage: 03_vcontact3.slurm ASSEMBLY_DIR OUTPUT_DIR DB_PATH [MANIFEST] [DB_VERSION]}")
OUTPUT_DIR=${2:?Usage: 03_vcontact3.slurm ASSEMBLY_DIR OUTPUT_DIR DB_PATH [MANIFEST] [DB_VERSION]}
DB_PATH=$(realpath "${3:?Usage: 03_vcontact3.slurm ASSEMBLY_DIR OUTPUT_DIR DB_PATH [MANIFEST] [DB_VERSION]}")
MANIFEST=${4:-"${REPO_DIR}/config/samples.tsv"}
DB_VERSION=${5:-232}
THREADS=${SLURM_CPUS_PER_TASK:-40}

command -v seqkit >/dev/null 2>&1 || { echo "seqkit was not found" >&2; exit 1; }
command -v vcontact3 >/dev/null 2>&1 || { echo "vcontact3 was not found" >&2; exit 1; }

MERGED_DIR="${OUTPUT_DIR}/merged_contigs"
VCONTACT_DIR="${OUTPUT_DIR}/vcontact3"
mkdir -p "${MERGED_DIR}" "${VCONTACT_DIR}"
mapfile -t groups < <(awk -F '\t' 'NR > 1 {if (!seen[$1]++) print $1}' "${MANIFEST}")

exports=(cytoscape)
if [[ "$(vcontact3 run --help)" == *profiles* ]]; then exports+=(profiles); fi

for group in "${groups[@]}"; do
    viral_contigs="${ASSEMBLY_DIR}/${group}_viral/contigs.fasta"
    meta_contigs="${ASSEMBLY_DIR}/${group}_meta/contigs.fasta"
    [[ -f "${viral_contigs}" ]] || { echo "Missing ${viral_contigs}" >&2; exit 1; }
    [[ -f "${meta_contigs}" ]] || { echo "Missing ${meta_contigs}" >&2; exit 1; }

    combined="${MERGED_DIR}/${group}.fasta"
    renamed="${MERGED_DIR}/${group}.renamed.fasta"
    cat "${viral_contigs}" "${meta_contigs}" > "${combined}"
    seqkit rename "${combined}" -o "${renamed}"
    mv "${renamed}" "${combined}"

    for domain in eukaryotes prokaryotes; do
        vcontact3 run \
            --max-iterations 50 \
            --pyrodigal-gv \
            --nucleotide "${combined}" \
            --output "${VCONTACT_DIR}/${group}_${domain}" \
            --db-path "${DB_PATH}" \
            --db-version "${DB_VERSION}" \
            --exports "${exports[@]}" \
            --target-rank family genus \
            --db-domain "${domain}" \
            --threads "${THREADS}"
    done
done
