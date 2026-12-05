#!/bin/bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --job-name=sbl_asr_branch
#SBATCH --output=asr_branch_%j.out
#
# Per-branch state changes from the saved stochastic maps (03_asr_branch_changes.R), all three main families.
# Submit from scripts/hpc/06_asr/ after 02_run_asr_architecture.sh:  sbatch 04_run_asr_branch_changes.sh
# Needs an R with ape and phytools: set SBL_HPC_RSCRIPT (default Rscript).

set -euo pipefail
SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
for env_file in "${SCRIPT_DIR}/../../../config/hpc.env" "${SCRIPT_DIR}/../hpc.env"; do
    if [[ -f "${env_file}" ]]; then set -a; source "${env_file}"; set +a; fi
done
: "${SBL_HPC_BASE:?Set SBL_HPC_BASE}"
RSCRIPT="${SBL_HPC_RSCRIPT:-Rscript}"
OUT="${SBL_HPC_BASE}/06_structure_and_ecology/asr_architecture"
for fam in PF00144 PF00905 PF13354; do
    "${RSCRIPT}" "${SCRIPT_DIR}/03_asr_branch_changes.R" "${fam}" "${OUT}"
done
