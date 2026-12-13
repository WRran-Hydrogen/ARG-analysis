#!/bin/bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=1-00:00:00
#SBATCH --job-name=sbl_anc_fel
# Ancient HGT, step 6: HyPhy FEL on one deep viral clade (one line of fel_deep_tasks.tsv, written by
# 12_deep_clade_fel.py). Submit from scripts/hpc/04_hgt_inference/:
#   n=$(($(wc -l < <ANC>/fel_deep_tasks.tsv) - 1))
#   sbatch --array=1-${n} 13_run_deep_fel.sh <ANC>/fel_deep_tasks.tsv
#   then: python 12_deep_clade_fel.py --summarize

set -euo pipefail
SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
for env_file in "${SCRIPT_DIR}/../../../config/hpc.env" "${SCRIPT_DIR}/../hpc.env"; do
    if [[ -f "${env_file}" ]]; then set -a; source "${env_file}"; set +a; fi
done
TASKS="$1"
HYPHY="${SBL_HPC_HYPHY:-hyphy}"
CPUS="${SLURM_CPUS_PER_TASK:-16}"

line=$(awk -F'\t' -v n="$((SLURM_ARRAY_TASK_ID + 1))" 'NR==n' "${TASKS}")
line="${line%$'\r'}"
[[ -n "${line}" ]] || { echo "No task line $((SLURM_ARRAY_TASK_ID + 1)) in ${TASKS}" >&2; exit 1; }
IFS=$'\t' read -r set_id family set_group track n_seqs n_codons med_ds iss iss_cs iss_ca set_dir <<< "${line}"

cd "${set_dir}"
echo "[$(date -Is)] FEL ${set_id} (${family}, n=${n_seqs}, codons=${n_codons})"
if [[ ! -s "fel.json" ]]; then
    "${HYPHY}" CPU="${CPUS}" fel --alignment codon.fna --tree tree.nwk --output fel.json
fi
echo "[$(date -Is)] ${set_id}: done"
