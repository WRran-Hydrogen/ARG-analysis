#!/bin/bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=1-00:00:00
#SBATCH --job-name=sbl_asr_arch
#SBATCH --output=asr_arch_%A_%a.out
#
# Ancestral-state reconstruction of SBL protein architecture, one main family per array task (1-3).
# Tip states (08_asr_architecture_tips_2026.py) are expected in $SBL_HPC_BASE/06_structure_and_ecology/asr_architecture/.
# Submit from scripts/hpc/06_asr/:  sbatch --array=1-3 02_run_asr_architecture.sh [nsim] [models]
# Needs an R with ape and phytools: set SBL_HPC_RSCRIPT (default Rscript).

set -euo pipefail
SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
for env_file in "${SCRIPT_DIR}/../../../config/hpc.env" "${SCRIPT_DIR}/../hpc.env"; do
    if [[ -f "${env_file}" ]]; then set -a; source "${env_file}"; set +a; fi
done
: "${SBL_HPC_BASE:?Set SBL_HPC_BASE}"
RSCRIPT="${SBL_HPC_RSCRIPT:-Rscript}"
NSIM="${1:-200}"
MODELS="${2:-ER,SYM}"
FAMILIES=(PF00144 PF00905 PF13354)
fam="${FAMILIES[$((SLURM_ARRAY_TASK_ID - 1))]}"
OUT="${SBL_HPC_BASE}/06_structure_and_ecology/asr_architecture"
TREE="${SBL_HPC_BASE}/03_alignment_and_trees/trees/${fam}/${fam}.primary.rooted.treefile"

echo "[$(date -Is)] ${fam}: nsim=${NSIM} models=${MODELS}"
"${RSCRIPT}" "${SCRIPT_DIR}/01_asr_architecture.R" "${fam}" "${OUT}/${fam}_tip_states.tsv" "${TREE}" "${OUT}" "${NSIM}" "${MODELS}"
echo "[$(date -Is)] ${fam}: done"
