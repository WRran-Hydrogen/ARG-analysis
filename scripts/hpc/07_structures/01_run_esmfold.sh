#!/bin/bash
#SBATCH --partition=gpu
#SBATCH --qos=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --job-name=sbl_esmfold
#SBATCH --output=esmfold_%A_%a.out
#
# ESMFold models for every main_text curated viral SBL domain of PF00144 / PF00905 / PF13354,
# built by scripts/local_analysis/45_build_esmfold_jobs_2026.py. One array task per shard;
# sequences go round-robin to shards, and a shard skips any .pdb it already wrote, so a task that
# hits the wall clock can simply be resubmitted.
#
# Model: facebook/esmfold_v1 (HF transformers EsmForProteinFolding), staged on the cluster because
# hali has no outbound internet; the frozen ESM-2 3B language model inside it runs in fp16.
# Environment: the PEFT-SP prediction env (torch 2.0.1+cu117, transformers 4.29.0), which already
# has everything EsmForProteinFolding needs; nothing is installed into it.
#
# Usage: sbatch --array=0-15 01_run_esmfold.sh [n_shards]   (n_shards defaults to the array size)

set -euo pipefail
SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
for env_file in "${SCRIPT_DIR}/../../../config/hpc.env" "${SCRIPT_DIR}/../hpc.env"; do
    if [[ -f "${env_file}" ]]; then set -a; source "${env_file}"; set +a; fi
done
: "${SBL_HPC_BASE:?Set SBL_HPC_BASE}"

BASE="${SBL_HPC_BASE}/structures_2026"
PYTHON="${SBL_HPC_ESMFOLD_PYTHON:-${SBL_HPC_BASE}/localisation_2026/peft_sp/env/bin/python}"
MODEL_DIR="${SBL_HPC_ESMFOLD_MODEL:-${BASE}/esmfold_v1}"
FAA="${BASE}/esmfold_input/esmfold_input.faa"
OUT="${BASE}/esmfold_models"
WORKER="${SCRIPT_DIR}/esmfold_worker.py"
SHARD="${SLURM_ARRAY_TASK_ID:-0}"
N_SHARDS="${1:-${SLURM_ARRAY_TASK_COUNT:-1}}"

# No outbound internet on the compute nodes: never let transformers try the hub.
export HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1
export TOKENIZERS_PARALLELISM=false
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"

echo "[$(date -Is)] shard ${SHARD}/${N_SHARDS} on $(hostname)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true
mkdir -p "${OUT}"
"${PYTHON}" "${WORKER}" "${FAA}" "${MODEL_DIR}" "${OUT}" "${SHARD}" "${N_SHARDS}"
echo "[$(date -Is)] shard ${SHARD}: done"
