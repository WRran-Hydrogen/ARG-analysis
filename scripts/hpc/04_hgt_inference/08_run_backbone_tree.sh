#!/bin/bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=7-00:00:00
#SBATCH --job-name=sbl_anc_tree
#SBATCH --output=anc_tree_%A_%a.out
#
# Ancient HGT, step 3: backbone trees (one line of backbone_tree_tasks.tsv per array task).
#   guide   LG+F+G ML tree, the PMSF guide tree
#   ufboot  LG+C60+F+G PMSF (site frequencies from the guide tree) + UFBoot 1000 (--bnni) / SH-aLRT 1000
#   tbe     LG+C60+F+G PMSF + 100 nonparametric bootstrap replicates summarised as transfer bootstrap
#           expectation (TBE; Lemoine et al. 2018), the support measure suited to deep nodes of large trees
# ufboot and tbe both need the guide tree; 09_submit_ancient_hgt.sh runs them after it.
#   usage (from scripts/hpc/04_hgt_inference/): sbatch --array=1-N 08_run_backbone_tree.sh <guide|ufboot|tbe> <tasks.tsv>

set -euo pipefail
SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
for env_file in "${SCRIPT_DIR}/../../../config/hpc.env" "${SCRIPT_DIR}/../hpc.env"; do
    if [[ -f "${env_file}" ]]; then set -a; source "${env_file}"; set +a; fi
done
: "${SBL_HPC_BASE:?Set SBL_HPC_BASE}"
MODE="$1"
TASKS="$2"
IQTREE="${SBL_HPC_IQTREE:-iqtree2}"
CPUS="${SLURM_CPUS_PER_TASK:-32}"

line=$(awk -F'\t' -v n="$((SLURM_ARRAY_TASK_ID + 1))" 'NR==n' "${TASKS}")
line="${line%$'\r'}"
[[ -n "${line}" ]] || { echo "No task line $((SLURM_ARRAY_TASK_ID + 1)) in ${TASKS}" >&2; exit 1; }
IFS=$'\t' read -r name aln outgroup <<< "${line}"
outdir="$(dirname "${aln}")/trees"
mkdir -p "${outdir}"
guide="${outdir}/${name}.guide"

case "${MODE}" in
    guide)
        prefix="${guide}"
        args=(-m "LG+F+G")
        ;;
    ufboot)
        prefix="${outdir}/${name}.c60"
        args=(-m "LG+C60+F+G" -ft "${guide}.treefile" -B 1000 --bnni -alrt 1000)
        ;;
    tbe)
        prefix="${outdir}/${name}.c60_tbe"
        args=(-m "LG+C60+F+G" -ft "${guide}.treefile" -b 100 --tbe)
        ;;
    *)
        echo "Unknown mode ${MODE} (guide|ufboot|tbe)" >&2; exit 1
        ;;
esac

if [[ -s "${prefix}.treefile" && -s "${prefix}.iqtree" ]] && grep -q "Total wall-clock time used" "${prefix}.iqtree"; then
    echo "Already done: ${prefix}.treefile"; exit 0
fi
if [[ "${MODE}" != "guide" && ! -s "${guide}.treefile" ]]; then
    echo "Guide tree missing: ${guide}.treefile" >&2; exit 1
fi

echo "[$(date -Is)] ${name} ${MODE}: ${aln} (${CPUS} CPUs) ${args[*]}"
"${IQTREE}" -s "${aln}" "${args[@]}" -T "${CPUS}" --seed 20261125 --prefix "${prefix}" -redo
echo "[$(date -Is)] ${name} ${MODE}: done"
