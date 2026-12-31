#!/bin/bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=1-00:00:00
#SBATCH --job-name=sbl_ncldv_sp10
#SBATCH --output=ncldv_sp10_%A_%a.out
#
# Ten-start RELAX audit of the NCLDV PF00144 sets.
#
# Why this exists: the architecture sets of Figure 3 were re-audited with
# --starting-points 10 (Methods 4.6, Slurm job 5511446) because RELAX's K is known to
# be sensitive to the optimiser's starting point.  The NCLDV sets never got that
# treatment -- RELAX_EXTRA was empty on every invocation of
# scripts/local_analysis/64_run_ncldv_hyphy_2026.sh -- so every K reported for the
# giant-virus panel rests on a single fit.  unreliable_K is False on all of them, but
# that flag is not the same check.
#
# This writes relax_sp10_<run_id>.json BESIDE the single-start relax_<run_id>.json and
# never touches it: the audit is a comparison, so both fits have to survive.
#
# Usage (from the directory holding this script on the cluster):
#   sbatch --array=0-<n-1> 01_run_ncldv_relax_sp10.sh ncldv_sp10_tasks.tsv
#   task list: set_id <TAB> run_id <TAB> test <TAB> reference, one line per task, no header

set -uo pipefail
SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
for env_file in "${SCRIPT_DIR}/../../../config/hpc.env" "${SCRIPT_DIR}/hpc.env"; do
    if [[ -f "${env_file}" ]]; then set -a; source "${env_file}"; set +a; fi
done
: "${SBL_HPC_BASE:?Set SBL_HPC_BASE}"
TASKS="$1"
HYPHY="${SBL_HPC_HYPHY:-${HOME}/micromamba/bin/hyphy}"
CPUS="${SLURM_CPUS_PER_TASK:-16}"
STARTS="${STARTS:-10}"

line=$(awk -F'\t' -v n="$((SLURM_ARRAY_TASK_ID + 1))" 'NR==n' "${TASKS}")
line="${line%$'\r'}"
[[ -n "${line}" ]] || { echo "No task line $((SLURM_ARRAY_TASK_ID + 1)) in ${TASKS}" >&2; exit 1; }
IFS=$'\t' read -r set_id run_id test ref <<< "${line}"

d="${SBL_HPC_BASE}/09_revision_panels_2026/ncldv_pf00144/sets/${set_id}"
cd "${d}" || { echo "missing ${d}" >&2; exit 1; }
[[ -s codon.fna && -s tree.nwk ]] || { echo "${set_id}: no codon.fna / tree.nwk" >&2; exit 1; }

out="relax_sp10_${run_id}.json"
log="relax_sp10_${run_id}.log"
[[ -s "${out}" ]] && { echo "[skip] ${set_id} ${run_id} already done"; exit 0; }

echo "[$(date -Is)] ${set_id} ${run_id} (${test} vs ${ref}) on $(hostname), ${CPUS} CPUs, ${STARTS} starts"
"${HYPHY}" CPU="${CPUS}" relax --alignment codon.fna --tree tree.nwk \
    --test "${test}" --reference "${ref}" --models Minimal --srv Yes \
    --starting-points "${STARTS}" --output "${out}" > "${log}" 2>&1
st=$?
echo "[$(date -Is)] done ${set_id} ${run_id} exit=${st}"
[[ ${st} -eq 0 && -s "${out}" ]] || exit 1
