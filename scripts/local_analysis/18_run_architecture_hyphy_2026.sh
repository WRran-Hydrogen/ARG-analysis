#!/usr/bin/env bash
# Architecture-stratified selection tests (run in WSL / Linux with HyPhy >= 2.5 on PATH).
#
# For every set directory given (default: all sets in architecture_selection_tasks{,_shallow,_contrast}.tsv), with
# codon.fna and a tree.nwk whose branches are tagged {Test} / {Reference} (untagged branches: unclassified nuisance)
# (scripts/local_analysis/16_build_architecture_selection_sets_2026.R):
#   RELAX        Test vs Reference, synonymous rate variation on (relax.json): K < 1 relaxed, K > 1 intensified.
#   Contrast-FEL per-site omega difference between the two branch sets (contrast_fel.json).
# Finished outputs are skipped, so the script can be rerun after an interruption.
#
# Usage: bash scripts/local_analysis/18_run_architecture_hyphy_2026.sh [set_dir ...]
#        CPUS=16 HYPHY=hyphy  (environment overrides)
#        RELAX_EXTRA="--starting-points 10"  extra RELAX options, e.g. more random starts for small or unstable sets

set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
SETS="${ROOT}/results/reanalysis_2026/05_selection_pressure/architecture_sets"
HYPHY="${HYPHY:-hyphy}"
CPUS="${CPUS:-$(nproc)}"
read -r -a RELAX_EXTRA_ARR <<< "${RELAX_EXTRA:-}"

if [[ $# -eq 0 ]]; then
    mapfile -t dirs < <(for t in "${SETS}"/architecture_selection_tasks*.tsv; do
        awk -F'\t' 'NR > 1 { print $1 }' "${t}"; done | tr -d '\r' | sed "s|^|${SETS}/|")
else
    dirs=("$@")
fi

for d in "${dirs[@]}"; do
    d="$(cd "${ROOT}" && realpath -m "${d}")"
    [[ -s "${d}/codon.fna" && -s "${d}/tree.nwk" ]] || { echo "skip ${d}: no codon.fna / tree.nwk" >&2; continue; }
    cd "${d}"
    echo "[$(date -Is)] $(basename "${d}")"
    if [[ ! -s relax.json ]]; then
        "${HYPHY}" CPU="${CPUS}" relax --alignment codon.fna --tree tree.nwk --test Test --reference Reference \
            --models Minimal --srv Yes "${RELAX_EXTRA_ARR[@]}" --output relax.json > relax.log 2>&1 || echo "  RELAX failed (see relax.log)"
    fi
    if [[ ! -s contrast_fel.json ]]; then
        "${HYPHY}" CPU="${CPUS}" contrast-fel --alignment codon.fna --tree tree.nwk --branch-set Test \
            --branch-set Reference --output contrast_fel.json > contrast_fel.log 2>&1 || echo "  Contrast-FEL failed (see contrast_fel.log)"
    fi
done
echo "[$(date -Is)] all done"
