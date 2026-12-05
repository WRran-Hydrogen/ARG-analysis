#!/bin/bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=2-00:00:00
#SBATCH --job-name=sbl_branch_sel
#SBATCH --output=branch_sel_%A_%a.out
#
# Branch-level selection tests, one array task per (set, analysis) line of branch_hpc_tasks.tsv.
# Sets are built locally by scripts/local_analysis/23_build_branch_selection_sets_2026.R and copied to
# ${SBL_HPC_BASE}/05_selection_pressure/branch_sets/<set_id>/. Same HyPhy options as the local runner
# scripts/local_analysis/24_run_branch_selection_hyphy_2026.sh:
#   absrel              aBSREL on the {Tested} branches of tree_absrel.nwk, --srv Yes, --multiple-hits Double+Triple
#   busted_<class>      BUSTED on the {Foreground} branches of tree_busted_<class>.nwk, --srv Yes, --error-sink Yes
#   gard                GARD nucleotide GTR + GDD, Faster mode; gard.status = complete / timeout / error_rc<N>
#
# Usage: sbatch --array=0-<n-1> 06_run_branch_selection.sh <branch_hpc_tasks.tsv>   (n = task lines, no header)

set -euo pipefail
SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
for env_file in "${SCRIPT_DIR}/../../../config/hpc.env" "${SCRIPT_DIR}/../hpc.env"; do
    if [[ -f "${env_file}" ]]; then set -a; source "${env_file}"; set +a; fi
done
: "${SBL_HPC_BASE:?Set SBL_HPC_BASE}"
TASKS="$1"
HYPHY="${SBL_HPC_HYPHY:-hyphy}"
CPUS="${SLURM_CPUS_PER_TASK:-16}"
GARD_TIMEOUT="${GARD_TIMEOUT:-36h}"

line=$(awk -F'\t' -v n="$((SLURM_ARRAY_TASK_ID + 1))" 'NR==n' "${TASKS}")
line="${line%$'\r'}"
[[ -n "${line}" ]] || { echo "No task line $((SLURM_ARRAY_TASK_ID + 1)) in ${TASKS}" >&2; exit 1; }
IFS=$'\t' read -r set_id analysis <<< "${line}"
cd "${SBL_HPC_BASE}/05_selection_pressure/branch_sets/${set_id}"
echo "[$(date -Is)] ${set_id} ${analysis} on $(hostname), ${CPUS} CPUs"

case "${analysis}" in
absrel)
    [[ -s absrel.json ]] || "${HYPHY}" CPU="${CPUS}" absrel --alignment codon.fna --tree tree_absrel.nwk \
        --branches Tested --srv Yes --multiple-hits Double+Triple --output absrel.json > absrel.log 2>&1 ;;
busted_*)
    cls="${analysis#busted_}"
    [[ -s "busted_${cls}.json" ]] || "${HYPHY}" CPU="${CPUS}" busted --alignment codon.fna \
        --tree "tree_busted_${cls}.nwk" --branches Foreground --srv Yes --error-sink Yes \
        --output "busted_${cls}.json" > "busted_${cls}.log" 2>&1 ;;
gard)
    if [[ ! -s gard.status ]]; then
        rc=0
        timeout "${GARD_TIMEOUT}" "${HYPHY}" CPU="${CPUS}" ENV="TOLERATE_NUMERICAL_ERRORS=1;" gard --type nucleotide \
            --model GTR --rv GDD --rate-classes 3 --mode Faster --alignment codon.fna --output gard.json \
            --output-lf gard.bf > gard.log 2>&1 || rc=$?
        if [[ ${rc} -eq 0 && -s gard.json ]]; then echo complete > gard.status
        elif [[ ${rc} -eq 124 ]]; then echo timeout > gard.status
        else echo "error_rc${rc}" > gard.status; fi
    fi ;;
*) echo "unknown analysis ${analysis}" >&2; exit 1 ;;
esac
echo "[$(date -Is)] ${set_id} ${analysis}: done"
