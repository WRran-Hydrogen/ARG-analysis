#!/usr/bin/env bash
# Ten-start RELAX audit of the NCLDV PF00144 sets, run locally.
#
# Why this exists as a separate script rather than RELAX_EXTRA on script 64: script 64
# writes relax_<run_id>.json, which are the archived single-start fits.  Those must not
# be touched, so this writes relax_sp10_<run_id>.json beside them and never opens the
# originals.  Identical HyPhy invocation otherwise -- same binary, same Minimal models,
# same --srv Yes -- so the only difference between the two files for a run is the number
# of optimiser starting points.
#
# The runs are ordered so the claims that carry the paper finish first.  Finished outputs
# are skipped, so the script is safe to re-run after an interruption.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
HYPHY="${HYPHY:-${ROOT}/.pixi/envs/default/bin/hyphy}"
CPUS="${CPUS:-$(nproc)}"
STARTS="${STARTS:-10}"
SETS="${ROOT}/results/reanalysis_2026/09_revision_panels_2026/ncldv_pf00144/sets"
TIMING="${SETS}/../hyphy_sp10_run_timing.tsv"
[[ -f "${TIMING}" ]] || printf 'set_id\trun_id\tanalysis\ttest\treference\tstarts\tstarted\tseconds\tstatus\n' > "${TIMING}"

# set_id run_id test reference  -- load-bearing contrasts first
TASKS=(
  "PF00144_NCLDV_tiponly NCLDVvsBact  NCLDV Bacterial"
  "PF00144_NCLDV         NCLDVvsBact  NCLDV Bacterial"
  "PF00144_NCLDV_tiponly PhageVsBact  Phage Bacterial"
  "PF00144_NCLDV_tiponly NCLDVvsPhage NCLDV Phage"
  "PF00144_NCLDV         NCLDVvsPhage NCLDV Phage"
  "PF00144_NCLDV_shallow NCLDVvsPhage NCLDV Phage"
)

for spec in "${TASKS[@]}"; do
    read -r sid rid test ref <<< "${spec}"
    d="${SETS}/${sid}"
    out="${d}/relax_sp10_${rid}.json"
    log="${d}/relax_sp10_${rid}.log"
    if [[ -s "${out}" ]]; then echo "[$(date -Is)] skip ${sid}/${rid} (already done)"; continue; fi
    if [[ ! -s "${d}/codon.fna" || ! -s "${d}/tree.nwk" ]]; then
        echo "[$(date -Is)] MISSING inputs for ${sid}; skipping"; continue
    fi
    echo "[$(date -Is)] start ${sid}/${rid}  ${test} vs ${ref}  starts=${STARTS} cpus=${CPUS}"
    t0=$(date +%s); started=$(date -Is); status=ok
    "${HYPHY}" CPU="${CPUS}" relax --alignment "${d}/codon.fna" --tree "${d}/tree.nwk" \
        --test "${test}" --reference "${ref}" --models Minimal --srv Yes \
        --starting-points "${STARTS}" --output "${out}" > "${log}" 2>&1 || status=failed
    t1=$(date +%s)
    printf '%s\t%s\trelax\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "${sid}" "${rid}" "${test}" "${ref}" "${STARTS}" "${started}" "$((t1-t0))" "${status}" >> "${TIMING}"
    echo "[$(date -Is)] ${status} ${sid}/${rid} in $((t1-t0))s"
done
echo "[$(date -Is)] ALL_SP10_RUNS_FINISHED"
