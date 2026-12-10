#!/bin/bash -l
#SBATCH --job-name=sv_recover_plot
#SBATCH --account=dinusha1
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=02:00:00
set -eo pipefail
umask 077
if type module >/dev/null 2>&1; then module load python/3.11/3.11.4; fi
unset PYTHONHOME PYTHONPATH
export MPLCONFIGDIR="${SLURM_TMPDIR:-/tmp}/soil_report_mpl_${SLURM_JOB_ID:-$$}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "${SLURM_SUBMIT_DIR:-$PWD}"
exec python3 recover.py "${1:-/xdisk/dinusha1/dinusha1/Soil_PenguiN_Final_Taxonomy_25026436.zip}" "${2:-/xdisk/dinusha1/dinusha1/Soil_PenguiN_Taxonomy_25026436_Recovered.zip}"
