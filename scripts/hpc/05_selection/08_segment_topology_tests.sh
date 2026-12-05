#!/bin/bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --job-name=sbl_seg_topo
#SBATCH --output=seg_topo_%A_%a.out
#
# Topology test of the GARD segments of one branch set (one array task per line of segment_topology_tasks.tsv).
# The segments are the <set>_seg<k> directories present (k need not be consecutive: a segment shorter than the
# 40-codon minimum is not built, e.g. PF13354_Branch has seg1 and seg3). At least two are required.
# Inputs from scripts/local_analysis/26_prepare_segment_topology_tests_2026.R in
# ${SBL_HPC_BASE}/05_selection_pressure/branch_sets/<set>_seg<k>/: seg.faa, constraint.nwk.
# For each segment:
#   ml       IQ-TREE ML tree (ModelFinder, UFBoot 1000)
#   constr   ML tree under the constraint (viral tips of the set monophyletic)
#   au       AU test (10,000 RELL replicates) of the segment's alignment against: its ML tree, its constrained tree and
#            the ML tree of every other segment, under the segment's best model. au_candidates.labels names the
#            candidate trees in order (own_ml, viral_constrained, then the other segments' set ids).
# Reading: a constrained tree rejected (AU p < 0.05) means the segment does not support the viral recruitment clade;
# another segment's tree rejected means the two segments have conflicting histories.
#
# Usage: sbatch --array=0-<n-1> 08_segment_topology_tests.sh <segment_topology_tasks.tsv>

set -euo pipefail
SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
for env_file in "${SCRIPT_DIR}/../../../config/hpc.env" "${SCRIPT_DIR}/../hpc.env"; do
    if [[ -f "${env_file}" ]]; then set -a; source "${env_file}"; set +a; fi
done
: "${SBL_HPC_BASE:?Set SBL_HPC_BASE}"
IQTREE="${SBL_HPC_IQTREE:-iqtree2}"
CPUS="${SLURM_CPUS_PER_TASK:-8}"
set_id=$(awk -v n="$((SLURM_ARRAY_TASK_ID + 1))" 'NR==n' "$1" | tr -d '\r')
B="${SBL_HPC_BASE}/05_selection_pressure/branch_sets"
echo "[$(date -Is)] ${set_id}"

shopt -s nullglob
segs=()
for d in "${B}/${set_id}"_seg*/; do segs+=("$(basename "${d}")"); done
shopt -u nullglob
if (( ${#segs[@]} < 2 )); then
    echo "${set_id}: ${#segs[@]} segment directories, need at least 2" >&2
    exit 1
fi
echo "segments: ${segs[*]}"

best_model() { grep -m1 "^Best-fit model" ml.iqtree | sed 's/.*: //; s/ chosen.*//'; }

for s in "${segs[@]}"; do
    cd "${B}/${s}"
    [[ -s seg.faa && -s constraint.nwk ]] || { echo "${s}: seg.faa / constraint.nwk missing" >&2; exit 1; }
    [[ -s ml.treefile ]] || "${IQTREE}" -s seg.faa -m MFP -B 1000 -T "${CPUS}" --prefix ml --redo -quiet
    [[ -s constr.treefile ]] || "${IQTREE}" -s seg.faa -m "$(best_model)" -g constraint.nwk -B 1000 -T "${CPUS}" \
        --prefix constr --redo -quiet
done
for s in "${segs[@]}"; do
    cd "${B}/${s}"
    others=()
    for o in "${segs[@]}"; do [[ "${o}" == "${s}" ]] || others+=("${o}"); done
    cat ml.treefile constr.treefile > au_candidates.trees
    for o in "${others[@]}"; do cat "${B}/${o}/ml.treefile" >> au_candidates.trees; done
    printf '%s\n' own_ml viral_constrained "${others[@]}" > au_candidates.labels
    "${IQTREE}" -s seg.faa -m "$(best_model)" -z au_candidates.trees -te ml.treefile -n 0 -zb 10000 -au -T "${CPUS}" \
        --prefix au --redo -quiet
done
echo "[$(date -Is)] ${set_id}: done"
