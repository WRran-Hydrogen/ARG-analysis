#!/bin/bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=1-00:00:00
#SBATCH --job-name=sbl_arch_sel
#SBATCH --output=arch_sel_%A_%a.out
#
# Architecture-stratified selection tests (Fig. 3), one array task per (set, analysis) line of a task list.
# Sets are built locally by scripts/local_analysis/16_build_architecture_selection_sets_2026.R and copied to
# ${SBL_HPC_BASE}/05_selection_pressure/architecture_sets/<set_id>/ (codon.fna, tree.nwk with {Test} / {Reference}
# branches). Same HyPhy options as the local runner scripts/local_analysis/18_run_architecture_hyphy_2026.sh:
#   relax         RELAX Test vs Reference, --models Minimal --srv Yes (relax.json, relax.log)
#   contrast_fel  Contrast-FEL with branch sets Test and Reference (contrast_fel.json, contrast_fel.log)
# Finished outputs are skipped. The summary (scripts/local_analysis/19_summarize_architecture_hyphy_2026.R) also reads
# relax.log for RELAX's flat-likelihood warning, so copy the logs back with the JSON files.
#
# Usage (from scripts_hpc/05_selection/):
#   sbatch --array=0-<n-1> 07_run_architecture_selection.sh <architecture_hpc_tasks.tsv>
#   task list: set_id <TAB> analysis, one line per task, no header
#   RELAX_EXTRA="--starting-points 10" sbatch ...   extra RELAX options (exported to the job)

set -euo pipefail
SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
for env_file in "${SCRIPT_DIR}/../../../config/hpc.env" "${SCRIPT_DIR}/../hpc.env"; do
    if [[ -f "${env_file}" ]]; then set -a; source "${env_file}"; set +a; fi
done
: "${SBL_HPC_BASE:?Set SBL_HPC_BASE}"
TASKS="$1"
HYPHY="${SBL_HPC_HYPHY:-hyphy}"
CPUS="${SLURM_CPUS_PER_TASK:-16}"
read -r -a RELAX_EXTRA_ARR <<< "${RELAX_EXTRA:-}"

line=$(awk -F'\t' -v n="$((SLURM_ARRAY_TASK_ID + 1))" 'NR==n' "${TASKS}")
line="${line%$'\r'}"
[[ -n "${line}" ]] || { echo "No task line $((SLURM_ARRAY_TASK_ID + 1)) in ${TASKS}" >&2; exit 1; }
IFS=$'\t' read -r set_id analysis <<< "${line}"
cd "${SBL_HPC_BASE}/05_selection_pressure/architecture_sets/${set_id}"
[[ -s codon.fna && -s tree.nwk ]] || { echo "${set_id}: no codon.fna / tree.nwk" >&2; exit 1; }
echo "[$(date -Is)] ${set_id} ${analysis} on $(hostname), ${CPUS} CPUs"

case "${analysis}" in
relax)
    [[ -s relax.json ]] || "${HYPHY}" CPU="${CPUS}" relax --alignment codon.fna --tree tree.nwk --test Test \
        --reference Reference --models Minimal --srv Yes ${RELAX_EXTRA_ARR[@]+"${RELAX_EXTRA_ARR[@]}"} \
        --output relax.json > relax.log 2>&1 ;;
contrast_fel)
    [[ -s contrast_fel.json ]] || "${HYPHY}" CPU="${CPUS}" contrast-fel --alignment codon.fna --tree tree.nwk \
        --branch-set Test --branch-set Reference --output contrast_fel.json > contrast_fel.log 2>&1 ;;
*) echo "unknown analysis ${analysis}" >&2; exit 1 ;;
esac
echo "[$(date -Is)] ${set_id} ${analysis}: done"
