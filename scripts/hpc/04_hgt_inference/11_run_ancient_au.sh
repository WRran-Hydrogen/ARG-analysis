#!/bin/bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=3-00:00:00
#SBATCH --job-name=sbl_anc_au
#SBATCH --output=anc_au_%A_%a.out
#
# Ancient HGT, step 5: AU test of one deep-clade hypothesis (one line of ancient_au_test_tasks.tsv,
# written by 10_ancient_hgt_analysis.py). Same scheme as 03_run_au_test.sh, under the backbone model:
# LG+C60+F+G with the PMSF site frequencies of the backbone tree (-fs).
#   1. Constrained ML search (-g constraint tree).
#   2. AU test (RELL, 10,000 replicates) of the unconstrained backbone tree against the constrained tree.
#   usage (from scripts/hpc/04_hgt_inference/): sbatch --array=1-N 11_run_ancient_au.sh <ancient_au_test_tasks.tsv>

set -euo pipefail
SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
for env_file in "${SCRIPT_DIR}/../../../config/hpc.env" "${SCRIPT_DIR}/../hpc.env"; do
    if [[ -f "${env_file}" ]]; then set -a; source "${env_file}"; set +a; fi
done
: "${SBL_HPC_BASE:?Set SBL_HPC_BASE}"
TASKS="$1"
IQTREE="${SBL_HPC_IQTREE:-iqtree2}"
CPUS="${SLURM_CPUS_PER_TASK:-32}"

line=$(awk -F'\t' -v n="$((SLURM_ARRAY_TASK_ID + 1))" 'NR==n' "${TASKS}")
line="${line%$'\r'}"
[[ -n "${line}" ]] || { echo "No task line $((SLURM_ARRAY_TASK_ID + 1)) in ${TASKS}" >&2; exit 1; }
IFS=$'\t' read -r test_id family aln model sitefreq ml_tree constraint _rest <<< "${line}"
prefix="$(dirname "${constraint}")/${test_id}"

if [[ -s "${prefix}.au.iqtree" ]] && grep -q "p-AU" "${prefix}.au.iqtree"; then
    echo "Already done: ${prefix}.au.iqtree"; exit 0
fi

echo "[$(date -Is)] ${test_id}: constrained search (${model}, -fs ${sitefreq})"
if [[ ! -s "${prefix}.constr.treefile" ]]; then
    "${IQTREE}" -s "${aln}" -m "${model}" -fs "${sitefreq}" -g "${constraint}" -T "${CPUS}" --seed 20261125 \
        --prefix "${prefix}.constr" -redo
fi

cat "${ml_tree}" "${prefix}.constr.treefile" > "${prefix}.candidates.nwk"
echo "[$(date -Is)] ${test_id}: AU test"
# -te: model parameters are fitted on the backbone ML tree, not on a parsimony starting tree
"${IQTREE}" -s "${aln}" -m "${model}" -fs "${sitefreq}" -te "${ml_tree}" -z "${prefix}.candidates.nwk" -n 0 -zb 10000 -au \
    -T "${CPUS}" --seed 20261125 --prefix "${prefix}.au" -redo
echo "[$(date -Is)] ${test_id}: done"
