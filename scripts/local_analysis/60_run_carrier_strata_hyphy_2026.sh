#!/usr/bin/env bash
# Carrier-stratified RELAX and Contrast-FEL (HyPhy >= 2.5 on PATH; HyPhy 2.5.93(MP) here, the version
# of Sections 4.5-4.6 and 4.10). The sets of 59_build_carrier_strata_selection_sets_2026.R carry one
# tree per architecture set with the branch tags {Integrated} {Free} {MixedCarrier} {Bacterial}
# {SBLonly}, so every contrast below reuses one alignment and one topology and differs only in which
# two tags are compared. The partitioned MG94xREV fit that RELAX reports first gives the gene-wide
# omega of EVERY tag, so one run per set already yields the two-stratum omega table.
#
# Runs are queued in priority order, and a finished output is skipped, so the script can be stopped
# and rerun. Outputs: <set>/relax_<run_id>.{json,log} and <set>/contrast_fel_<run_id>.{json,log}.
#
# Usage: bash scripts/local_analysis/60_run_carrier_strata_hyphy_2026.sh [stage ...]
#        stages: relax_direct relax_vs_ref cfel_direct cfel_vs_ref   (default: all, in that order)
#        ONLY_RUN=IntVsFree   restrict to one contrast, so a queue can be ordered by priority
#        CPUS=3 ONLY_SET=PF13354_Hydrolytic_Carrier   one stream per architecture set, run in parallel
#        RELAX_EXTRA=""  1 starting point, as the published architecture sets were fitted; a set whose
#        K lands near the boundary is reaudited afterwards with --starting-points 10, as in Section 4.6
#        item 10, and the fit with the highest logL_alt is the one kept.

set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
SETS="${ROOT}/results/reanalysis_2026/09_revision_panels_2026/carrier_strata/sets"
HYPHY="${HYPHY:-${ROOT}/.pixi/envs/default/bin/hyphy}"
CPUS="${CPUS:-$(nproc)}"
RELAX_EXTRA="${RELAX_EXTRA-}"
read -r -a RELAX_EXTRA_ARR <<< "${RELAX_EXTRA}"
TIMING="${SETS}/../hyphy_run_timing.tsv"
[[ -s "${TIMING}" ]] || printf 'set_id\trun_id\tanalysis\ttest\treference\tstarted\tseconds\tstatus\n' > "${TIMING}"

# The contrast list is read from carrier_strata_contrasts.tsv, which
# 59_build_carrier_strata_selection_sets_2026.R writes, so a set added there (the shallow tiers, for
# instance) is picked up without editing this script. IntVsFree is the "direct" stage; every other
# run_id is the published test restricted to one stratum, the "vs_ref" stage.
CONTRAST_TSV="${SETS}/../carrier_strata_contrasts.tsv"
mapfile -t ALL_CONTRASTS < <(awk -F'\t' 'NR>1 && $1!="" {print $1"\t"$2"\t"$3"\t"$4}' "${CONTRAST_TSV}")
RELAX_DIRECT=(); RELAX_VS_REF=(); CFEL_DIRECT=(); CFEL_VS_REF=()
for line in "${ALL_CONTRASTS[@]}"; do
    IFS=$'\t' read -r sid rid tst ref <<< "${line}"
    spec="${sid} ${rid} ${tst} ${ref}"
    if [[ "${rid}" == "IntVsFree" ]]; then RELAX_DIRECT+=("${spec}"); CFEL_DIRECT+=("${spec}")
    else RELAX_VS_REF+=("${spec}"); CFEL_VS_REF+=("${spec}"); fi
done

run_one() {  # analysis set_id run_id test reference
    local analysis="$1" sid="$2" rid="$3" test="$4" ref="$5"
    [[ -n "${ONLY_SET:-}" && "${sid}" != "${ONLY_SET}" ]] && return
    [[ -n "${ONLY_RUN:-}" && "${rid}" != "${ONLY_RUN}" ]] && return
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

run_stage() {
    local name="$1"; shift
    local -n arr="$1"
    local analysis="relax"; [[ "${name}" == cfel* ]] && analysis="contrast-fel"
    for spec in "${arr[@]}"; do
        read -r sid rid test ref <<< "${spec}"
        run_one "${analysis/contrast-fel/cfel}" "${sid}" "${rid}" "${test}" "${ref}"
    done
}

stages=("$@")
[[ ${#stages[@]} -eq 0 ]] && stages=(relax_direct relax_vs_ref cfel_direct cfel_vs_ref)
for s in "${stages[@]}"; do
    echo "===== stage ${s} ====="
    case "${s}" in
        relax_direct) for spec in "${RELAX_DIRECT[@]}"; do read -r a b c e <<< "${spec}"; run_one relax "$a" "$b" "$c" "$e"; done ;;
        relax_vs_ref) for spec in "${RELAX_VS_REF[@]}"; do read -r a b c e <<< "${spec}"; run_one relax "$a" "$b" "$c" "$e"; done ;;
        cfel_direct)  for spec in "${CFEL_DIRECT[@]}";  do read -r a b c e <<< "${spec}"; run_one cfel  "$a" "$b" "$c" "$e"; done ;;
        cfel_vs_ref)  for spec in "${CFEL_VS_REF[@]}";  do read -r a b c e <<< "${spec}"; run_one cfel  "$a" "$b" "$c" "$e"; done ;;
        *) echo "unknown stage ${s}" >&2 ;;
    esac
done
echo "[$(date -Is)] all requested stages finished"
