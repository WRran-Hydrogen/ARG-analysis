#!/bin/bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
#SBATCH --job-name=sbl_asr_sens
#SBATCH --output=asr_sens_%A_%a.out
#
# Hidden-partner sensitivity of the architecture ASR (scripts/local_analysis/10_asr_rescan_sensitivity_2026.R), one main
# family per array task (1-3). Run after 02_run_asr_architecture.sh (it compares with <family>_transitions.tsv).
# Needs in $SBL_HPC_BASE/06_structure_and_ecology/asr_architecture/: <family>_asr_tree.nwk, <family>_tip_states.tsv,
# <family>_tip_states_rescan.tsv (scripts/local_analysis/09_rescan_unannotated_regions_2026.py).
# Submit from scripts/hpc/06_asr/:  sbatch --array=1-3 05_run_asr_rescan_sensitivity.sh [nsim]
# Needs an R with ape and phytools: set SBL_HPC_RSCRIPT (default Rscript).

set -euo pipefail
SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
for env_file in "${SCRIPT_DIR}/../../../config/hpc.env" "${SCRIPT_DIR}/../hpc.env"; do
    if [[ -f "${env_file}" ]]; then set -a; source "${env_file}"; set +a; fi
done
: "${SBL_HPC_BASE:?Set SBL_HPC_BASE}"
RSCRIPT="${SBL_HPC_RSCRIPT:-Rscript}"
NSIM="${1:-100}"
FAMILIES=(PF00144 PF00905 PF13354)
fam="${FAMILIES[$((SLURM_ARRAY_TASK_ID - 1))]}"
export SBL_ASR_DIR="${SBL_HPC_BASE}/06_structure_and_ecology/asr_architecture"

echo "[$(date -Is)] ${fam}: nsim=${NSIM}"
"${RSCRIPT}" "${SCRIPT_DIR}/10_asr_rescan_sensitivity_2026.R" "${NSIM}" "${SLURM_CPUS_PER_TASK:-16}" "${fam}"
echo "[$(date -Is)] ${fam}: done"
