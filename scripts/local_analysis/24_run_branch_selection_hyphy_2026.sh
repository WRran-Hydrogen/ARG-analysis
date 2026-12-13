#!/usr/bin/env bash
# Branch-level selection tests (run in WSL / Linux with HyPhy >= 2.5 on PATH) on the sets of
# scripts/local_analysis/23_build_branch_selection_sets_2026.R. Stages, each over all sets before the next starts:
#   absrel  aBSREL on the Recruitment, Gain and Control branches (tree_absrel.nwk, {Tested}): per-branch test for
#           episodic diversifying selection; synonymous rate variation and double + triple hits on, to curb the false
#           positives of long, saturated branches (absrel.json)
#   busted  BUSTED on each branch class separately (tree_busted_<class>.nwk, {Foreground}): any episodic
#           diversifying selection on that class; synonymous rate variation and an error-sink class
#           (busted_<class>.json)
#   gard    GARD recombination screen of the codon alignment (nucleotide GTR + GDD rate variation, Faster mode;
#           gard.json, gard.status = complete / timeout / error_rc<N>)
# Finished outputs are skipped, so the script can be rerun after an interruption.
#
# Usage: bash scripts/local_analysis/24_run_branch_selection_hyphy_2026.sh [set_dir ...]
#        CPUS=16 HYPHY=hyphy STAGES="absrel busted gard" GARD_TIMEOUT=4h  (environment overrides)

set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
SETS="${ROOT}/results/reanalysis_2026/05_selection_pressure/branch_sets"
HYPHY="${HYPHY:-hyphy}"
CPUS="${CPUS:-$(nproc)}"
STAGES="${STAGES:-absrel busted gard}"
GARD_TIMEOUT="${GARD_TIMEOUT:-4h}"

if [[ $# -eq 0 ]]; then
    mapfile -t dirs < <(awk -F'\t' 'NR > 1 { print $1 }' "${SETS}/branch_selection_tasks.tsv" | tr -d '\r' |
        sed "s|^|${SETS}/|")
else
    dirs=("$@")
fi

for stage in ${STAGES}; do
    for d in "${dirs[@]}"; do
        d="$(cd "${ROOT}" && realpath -m "${d}")"
        [[ -s "${d}/codon.fna" ]] || { echo "skip ${d}: no codon.fna" >&2; continue; }
        cd "${d}"
        case "${stage}" in
        absrel)
            if [[ ! -s absrel.json ]]; then
                echo "[$(date -Is)] absrel $(basename "${d}")"
                "${HYPHY}" CPU="${CPUS}" absrel --alignment codon.fna --tree tree_absrel.nwk --branches Tested \
                    --srv Yes --multiple-hits Double+Triple --output absrel.json > absrel.log 2>&1 ||
                    echo "  aBSREL failed (see absrel.log)"
            fi ;;
        busted)
            for cls in recruitment gain control; do
                [[ -s "tree_busted_${cls}.nwk" && ! -s "busted_${cls}.json" ]] || continue
                echo "[$(date -Is)] busted ${cls} $(basename "${d}")"
                "${HYPHY}" CPU="${CPUS}" busted --alignment codon.fna --tree "tree_busted_${cls}.nwk" \
                    --branches Foreground --srv Yes --error-sink Yes --output "busted_${cls}.json" \
                    > "busted_${cls}.log" 2>&1 || echo "  BUSTED ${cls} failed (see busted_${cls}.log)"
            done ;;
        gard)
            if [[ ! -s gard.status ]]; then
                echo "[$(date -Is)] gard $(basename "${d}")"
                rc=0
                timeout "${GARD_TIMEOUT}" "${HYPHY}" CPU="${CPUS}" ENV="TOLERATE_NUMERICAL_ERRORS=1;" gard \
                    --type nucleotide --model GTR --rv GDD --rate-classes 3 --mode Faster --alignment codon.fna \
                    --output gard.json --output-lf gard.bf > gard.log 2>&1 || rc=$?
                if [[ ${rc} -eq 0 && -s gard.json ]]; then echo complete > gard.status
                elif [[ ${rc} -eq 124 ]]; then echo timeout > gard.status
                else echo "error_rc${rc}" > gard.status; fi
            fi ;;
        *) echo "unknown stage ${stage}" >&2 ;;
        esac
    done
done
echo "[$(date -Is)] all done"
