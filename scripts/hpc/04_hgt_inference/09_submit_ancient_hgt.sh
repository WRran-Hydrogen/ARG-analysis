#!/bin/bash
# Ancient-HGT driver (run from scripts/hpc/04_hgt_inference/):
#   06 host and bacterial lineages -> 10 on the primary trees (deep clades, whose viral members 07 adds to
#   the backbone) -> 07 backbone alignments -> 08 guide trees -> 08 C60 UFBoot trees and
#   08 C60 TBE trees -> 10 analysis (after the UFBoot trees; again after the TBE trees) -> 11 AU tests
#   -> 10 --summarize-au.
# Set SBL_HPC_IMGVR_HOST_TABLE (colon-separated IMG/VR host / sequence-information tables) first; without
# it the host-concordance tests are skipped. The primary-tree part alone needs no new trees:
#   python 06_parse_host_lineages.py && python 10_ancient_hgt_analysis.py --tree-sets primary
#   bash 09_submit_ancient_hgt.sh [extra sbatch options for the first job, e.g. --dependency=afterok:<jobid>]

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
for env_file in "${SCRIPT_DIR}/../../../config/hpc.env" "${SCRIPT_DIR}/../hpc.env"; do
    if [[ -f "${env_file}" ]]; then set -a; source "${env_file}"; set +a; fi
done
: "${SBL_HPC_BASE:?Set SBL_HPC_BASE}"
P4="${SBL_HPC_HGT_DIR:-${SBL_HPC_BASE}/04_hgt_inference}"
ANC="${SBL_HPC_ANCIENT_DIR:-${P4}/ancient_hgt}"
LOGS="${ANC}/logs"
TASKS="${ANC}/backbone/backbone_tree_tasks.tsv"
N_FAMILIES=4
mkdir -p "${LOGS}"
cd "${SCRIPT_DIR}"
PY="${SBL_HPC_PYTHON:-python}"
[[ -n "${SBL_HPC_IMGVR_HOST_TABLE:-}" ]] || echo "WARNING: SBL_HPC_IMGVR_HOST_TABLE not set; host tests will be skipped" >&2

lin=$(sbatch --parsable "$@" --partition=compute --cpus-per-task=1 --mem=32G --time=04:00:00 \
    --job-name=sbl_anc_lin --output="${LOGS}/anc_lin_%j.out" \
    --wrap="set -e; cd ${SCRIPT_DIR}; ${PY} -u 06_parse_host_lineages.py; ${PY} -u 10_ancient_hgt_analysis.py --tree-sets primary")
aln=$(sbatch --parsable --dependency=afterok:${lin} --partition=compute --cpus-per-task=16 --mem=32G --time=12:00:00 \
    --job-name=sbl_anc_aln --output="${LOGS}/anc_aln_%j.out" \
    --wrap="cd ${SCRIPT_DIR}; ${PY} -u 07_build_backbone_alignments.py")
guide=$(sbatch --parsable --dependency=afterok:${aln} --array=1-${N_FAMILIES} --time=1-00:00:00 \
    --output="${LOGS}/anc_guide_%A_%a.out" 08_run_backbone_tree.sh guide "${TASKS}")
ufb=$(sbatch --parsable --dependency=afterok:${guide} --array=1-${N_FAMILIES} --time=4-00:00:00 \
    --output="${LOGS}/anc_ufb_%A_%a.out" 08_run_backbone_tree.sh ufboot "${TASKS}")
tbe=$(sbatch --parsable --dependency=afterok:${guide} --array=1-${N_FAMILIES} --time=7-00:00:00 \
    --output="${LOGS}/anc_tbe_%A_%a.out" 08_run_backbone_tree.sh tbe "${TASKS}")
ana=$(sbatch --parsable --dependency=afterok:${ufb} --partition=compute --cpus-per-task=2 --mem=32G --time=12:00:00 \
    --job-name=sbl_anc_ana --output="${LOGS}/anc_ana_%j.out" \
    --wrap="cd ${SCRIPT_DIR}; ${PY} -u 10_ancient_hgt_analysis.py")
# AU tests: the dispatcher reads the task count written by the analysis job
disp=$(sbatch --parsable --dependency=afterok:${ana} --partition=compute --cpus-per-task=1 --mem=1G --time=00:10:00 \
    --job-name=sbl_anc_au_disp --output="${LOGS}/anc_au_disp_%j.out" \
    --wrap="set -euo pipefail; cd ${SCRIPT_DIR}
n=\$((\$(wc -l < ${ANC}/ancient_au_test_tasks.tsv) - 1))
if [[ \${n} -lt 1 ]]; then echo 'no AU tasks'; exit 0; fi
au=\$(sbatch --parsable --array=1-\${n} --output=${LOGS}/anc_au_%A_%a.out 11_run_ancient_au.sh ${ANC}/ancient_au_test_tasks.tsv)
sm=\$(sbatch --parsable --dependency=afterany:\${au} --partition=compute --cpus-per-task=1 --mem=4G --time=00:30:00 --job-name=sbl_anc_au_sum --output=${LOGS}/anc_au_sum_%j.out --wrap=\"cd ${SCRIPT_DIR}; ${PY} -u 10_ancient_hgt_analysis.py --summarize-au\")
echo \"au_array=\${au} (\${n} tests) summary=\${sm}\"")
# second analysis pass with TBE support once the bootstrap trees exist (does not rewrite the AU tasks' results)
ana2=$(sbatch --parsable --dependency=afterany:${tbe}:${disp} --partition=compute --cpus-per-task=2 --mem=32G --time=12:00:00 \
    --job-name=sbl_anc_ana_tbe --output="${LOGS}/anc_ana_tbe_%j.out" \
    --wrap="cd ${SCRIPT_DIR}; ${PY} -u 10_ancient_hgt_analysis.py")
echo "lineages=${lin} alignments=${aln} guide=${guide} c60_ufboot=${ufb} c60_tbe=${tbe} analysis=${ana} au_dispatch=${disp} analysis_tbe=${ana2}"
