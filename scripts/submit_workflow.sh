#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO_DIR=$(cd "${SCRIPT_DIR}/.." && pwd)

RAW_DIR=${1:?Usage: submit_workflow.sh RAW_DIR ADAPTERS_FA VCONTACT_DB_PATH OUTPUT_ROOT}
ADAPTERS_FA=${2:?Usage: submit_workflow.sh RAW_DIR ADAPTERS_FA VCONTACT_DB_PATH OUTPUT_ROOT}
VCONTACT_DB_PATH=${3:?Usage: submit_workflow.sh RAW_DIR ADAPTERS_FA VCONTACT_DB_PATH OUTPUT_ROOT}
OUTPUT_ROOT=${4:?Usage: submit_workflow.sh RAW_DIR ADAPTERS_FA VCONTACT_DB_PATH OUTPUT_ROOT}
MANIFEST="${REPO_DIR}/config/samples.tsv"

mkdir -p "${OUTPUT_ROOT}"

trim_job=$(sbatch --parsable \
    "${SCRIPT_DIR}/01_trim_and_qc.slurm" \
    "${RAW_DIR}" "${ADAPTERS_FA}" "${OUTPUT_ROOT}/adapter_trimmed")

assembly_job=$(sbatch --parsable --dependency="afterok:${trim_job}" \
    "${SCRIPT_DIR}/02_coassemble.slurm" \
    "${OUTPUT_ROOT}/adapter_trimmed" "${OUTPUT_ROOT}" "${MANIFEST}" "${SCRIPT_DIR}/make_spades_dataset.py")

vcontact_job=$(sbatch --parsable --dependency="afterok:${assembly_job}" \
    "${SCRIPT_DIR}/03_vcontact3.slurm" \
    "${OUTPUT_ROOT}/assemblies" "${OUTPUT_ROOT}" "${VCONTACT_DB_PATH}" "${MANIFEST}" 232)

printf 'trim_job=%s\nassembly_job=%s\nvcontact_job=%s\n' \
    "${trim_job}" "${assembly_job}" "${vcontact_job}"
