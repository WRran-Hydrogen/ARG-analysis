#!/usr/bin/env bash
# RELAX and Contrast-FEL on the NCLDV PF00144 sets of 63_build_ncldv_selection_sets_2026.R.
# One tree per set, tagged {NCLDV} {Phage} {Bacterial}; each contrast reuses that one alignment and
# topology, so the partitioned MG94xREV fit RELAX reports first gives the gene-wide omega of all
# three pools in one go. A finished output is skipped, so the script can be stopped and rerun.
# Outputs: <set>/relax_<run_id>.{json,log}, <set>/contrast_fel_<run_id>.{json,log}
# Usage: bash scripts/local_analysis/64_run_ncldv_hyphy_2026.sh [set_id ...]   CPUS=2 RELAX_EXTRA=...

set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
SETS="${ROOT}/results/reanalysis_2026/09_revision_panels_2026/ncldv_pf00144/sets"
HYPHY="${HYPHY:-${ROOT}/.pixi/envs/default/bin/hyphy}"
CPUS="${CPUS:-$(nproc)}"
RELAX_EXTRA="${RELAX_EXTRA-}"
read -r -a RELAX_EXTRA_ARR <<< "${RELAX_EXTRA}"
TIMING="${SETS}/../hyphy_run_timing.tsv"
[[ -s "${TIMING}" ]] || printf 'set_id\trun_id\tanalysis\ttest\treference\tstarted\tseconds\tstatus\n' > "${TIMING}"

CONTRASTS=("NCLDVvsPhage NCLDV Phage" "NCLDVvsBact NCLDV Bacterial" "PhageVsBact Phage Bacterial")
sets=("$@"); [[ ${#sets[@]} -eq 0 ]] && sets=(PF00144_NCLDV_shallow PF00144_NCLDV)

run_one() {  # analysis set_id run_id test reference
    local analysis="$1" sid="$2" rid="$3" test="$4" ref="$5" d out log t0 t1 st
    # ONLY_RUN restricts the queue to one contrast, so the jobs can be ordered by priority
    [[ -n "${ONLY_RUN:-}" && "${rid}" != "${ONLY_RUN}" ]] && return
    d="${SETS}/${sid}"
    [[ -s "${d}/codon.fna" && -s "${d}/tree.nwk" ]] || { echo "skip ${sid}: no inputs" >&2; return; }
    if [[ "${analysis}" == relax ]]; then out="${d}/relax_${rid}.json"; log="${d}/relax_${rid}.log"
    else out="${d}/contrast_fel_${rid}.json"; log="${d}/contrast_fel_${rid}.log"; fi
    [[ -s "${out}" ]] && { echo "[skip] ${sid} ${analysis} ${rid}"; return; }
    t0=$(date +%s); echo "[$(date -Is)] start ${sid} ${analysis} ${rid} (${test} vs ${ref})"
    if [[ "${analysis}" == relax ]]; then
        "${HYPHY}" CPU="${CPUS}" relax --alignment "${d}/codon.fna" --tree "${d}/tree.nwk" \
            --test "${test}" --reference "${ref}" --models Minimal --srv Yes \
            "${RELAX_EXTRA_ARR[@]}" --output "${out}" > "${log}" 2>&1
    else
        "${HYPHY}" CPU="${CPUS}" contrast-fel --alignment "${d}/codon.fna" --tree "${d}/tree.nwk" \
            --branch-set "${test}" --branch-set "${ref}" --output "${out}" > "${log}" 2>&1
    fi
    st=$?; t1=$(date +%s)
    [[ ${st} -eq 0 && -s "${out}" ]] && st="ok" || st="FAILED(${st})"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${sid}" "${rid}" "${analysis}" "${test}" "${ref}" \
        "$(date -Is -d @${t0})" "$((t1 - t0))" "${st}" >> "${TIMING}"
    echo "[$(date -Is)] done  ${sid} ${analysis} ${rid}  $((t1 - t0))s  ${st}"
}

for sid in "${sets[@]}"; do
    for spec in "${CONTRASTS[@]}"; do read -r rid t r <<< "${spec}"; run_one relax "${sid}" "${rid}" "${t}" "${r}"; done
done
for sid in "${sets[@]}"; do
    run_one cfel "${sid}" "NCLDVvsPhage" "NCLDV" "Phage"
    run_one cfel "${sid}" "NCLDVvsBact" "NCLDV" "Bacterial"
    run_one cfel "${sid}" "PhageVsBact" "Phage" "Bacterial"
done
echo "[$(date -Is)] ncldv hyphy finished"
