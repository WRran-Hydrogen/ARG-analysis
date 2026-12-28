#!/usr/bin/env bash
# =============================================================================
# RELAX and Contrast-FEL on the two PF00905 saturation tiers built by script 67.
#
# Same model settings as every other selection run in this revision and in the
# published analysis -- `--models Minimal --srv Yes`, one optimiser starting
# point -- so the tiers are comparable to the full set and to each other. A tier
# whose K lands at the boundary is re-audited afterwards with
# RELAX_EXTRA="--starting-points 3", the convention of Methods 4.6; the default
# here is empty.
#
# Both tiers carry the full 28-tip bacterial outgroup, so the anchoring branch
# class RELAX needs is intact by construction. That is the whole point of the
# tiers, and it is what the script 59 shallow tier for this set lacked.
#
# Finished outputs are skipped, so the script is safe to re-run.
#
# Usage:
#   CPUS=2 bash scripts/local_analysis/68_run_pf00905_saturation_hyphy_2026.sh
#   ONLY_SET=PF00905_CompletePBP_Carrier_sat_tight ONLY_ANALYSIS=relax bash ...
# =============================================================================
set -uo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
HYPHY="${ROOT}/.pixi/envs/default/bin/hyphy"
BASE="${ROOT}/results/reanalysis_2026/09_revision_panels_2026/carrier_saturation"
SETS="${BASE}/sets"
TIMING="${BASE}/hyphy_run_timing.tsv"
CPUS="${CPUS:-2}"
RELAX_EXTRA="${RELAX_EXTRA-}"
read -r -a RELAX_EXTRA_ARR <<< "${RELAX_EXTRA}"

[[ -x "${HYPHY}" ]] || { echo "no hyphy at ${HYPHY}" >&2; exit 1; }
mkdir -p "${BASE}"
[[ -s "${TIMING}" ]] || printf 'set_id\trun_id\tanalysis\ttest\treference\tstarted\tseconds\tstatus\n' > "${TIMING}"

# set_id run_id test reference
CONTRASTS=(
    "PF00905_CompletePBP_Carrier_sat_tight IntVsFree Integrated Free"
    "PF00905_CompletePBP_Carrier_sat_broad IntVsFree Integrated Free"
)

run_one() {  # analysis set_id run_id test reference
    local analysis="$1" sid="$2" rid="$3" test="$4" ref="$5"
    [[ -n "${ONLY_SET:-}" && "${sid}" != "${ONLY_SET}" ]] && return
    [[ -n "${ONLY_ANALYSIS:-}" && "${analysis}" != "${ONLY_ANALYSIS}" ]] && return
    local d="${SETS}/${sid}"
    [[ -s "${d}/codon.fna" && -s "${d}/tree.nwk" ]] || { echo "skip ${sid}: no inputs" >&2; return; }
    local out log t0 t1 st
    if [[ "${analysis}" == relax ]]; then out="${d}/relax_${rid}.json"; log="${d}/relax_${rid}.log"
    else out="${d}/contrast_fel_${rid}.json"; log="${d}/contrast_fel_${rid}.log"; fi
    [[ -s "${out}" ]] && { echo "[skip] ${sid} ${analysis} ${rid}"; return; }
    t0=$(date +%s)
    echo "[$(date -Is)] start ${sid} ${analysis} ${rid} (${test} vs ${ref})"
    if [[ "${analysis}" == relax ]]; then
        "${HYPHY}" CPU="${CPUS}" relax --alignment "${d}/codon.fna" --tree "${d}/tree.nwk" \
            --test "${test}" --reference "${ref}" --models Minimal --srv Yes \
            "${RELAX_EXTRA_ARR[@]}" --output "${out}" > "${log}" 2>&1
    else
        "${HYPHY}" CPU="${CPUS}" contrast-fel --alignment "${d}/codon.fna" --tree "${d}/tree.nwk" \
            --branch-set "${test}" --branch-set "${ref}" --output "${out}" > "${log}" 2>&1
    fi
    st=$?
    t1=$(date +%s)
    [[ ${st} -eq 0 && -s "${out}" ]] && st="ok" || st="FAILED(${st})"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${sid}" "${rid}" "${analysis}" "${test}" "${ref}" \
        "$(date -Is -d @${t0})" "$((t1 - t0))" "${st}" >> "${TIMING}"
    echo "[$(date -Is)] done  ${sid} ${analysis} ${rid}  $((t1 - t0))s  ${st}"
}

for spec in "${CONTRASTS[@]}"; do
    IFS=' ' read -r sid rid tst ref <<< "${spec}"
    run_one relax "${sid}" "${rid}" "${tst}" "${ref}"
done
for spec in "${CONTRASTS[@]}"; do
    IFS=' ' read -r sid rid tst ref <<< "${spec}"
    run_one contrast-fel "${sid}" "${rid}" "${tst}" "${ref}"
done
echo "[$(date -Is)] saturation runs drained"
