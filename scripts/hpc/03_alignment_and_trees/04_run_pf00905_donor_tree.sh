#!/bin/bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=32
#SBATCH --mem=48G
#SBATCH --time=4-00:00:00
#SBATCH --job-name=sbl_pf00905_donor
#SBATCH --output=logs/pf00905_donor_%j.out
#
# PF00905 donor tree: the test the primary tree cannot run.
#
# None of the 105 bacterial nr85 representatives that have themselves lost the SXXK nucleophile is
# among the 1,500 bacterial tips of PF00905.primary.rooted.treefile, so on that tree a bacterial
# loss cannot be reconstructed even if one happened, and "the virus acquired a gene whose
# nucleophile was already gone" would be rejected by sampling rather than by evidence. This tree
# adds all 105 of them, their nearest bacterial relatives, the named Bacteroidota class B
# pseudo-PBP donor-side anchor clade, every viral loss lineage and the viral nr85 representatives
# of the primary tree (1,161 tips; built by scripts/local_analysis/48_pf00905_nucleophile_trait_tips_2026.py).
#
# Model and support settings follow the PF00905 primary tree (BIC-best Q.pfam+R10) so the two are
# comparable; ModelFinder is not rerun. Resubmitting continues from the .ckp.gz checkpoint.
#
# Wall clock: the first submission (job 5308756, 2026-12-07) was given 1 day and timed out inside the
# tree search, at iteration 100 of 1,161 tips with IQ-TREE estimating 20 h 38 m still to go and better
# trees still being found (iterations 75, 78, 83, 87). 300 alignment columns over 1,161 taxa parallelise
# poorly across 32 threads, so the limit is 4 days, not 1.
#
# Usage: from the uploaded pseudo_pbp_origin_2026/ directory, mkdir -p logs && sbatch 04_run_pf00905_donor_tree.sh
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
for env_file in ./hpc.env ../config/hpc.env; do [[ -f "$env_file" ]] && { set -a; source "$env_file"; set +a; }; done
IQTREE="${SBL_HPC_IQTREE:-iqtree2}"
command -v "$IQTREE" >/dev/null || { echo "no $IQTREE on PATH; set SBL_HPC_IQTREE" >&2; exit 1; }

aln=alignments/donor_tree.hmm_out.fa
prefix=trees/PF00905.donor
mkdir -p trees
if [[ -s ${prefix}.treefile && -s ${prefix}.iqtree ]]; then echo "already done: ${prefix}.treefile"; exit 0; fi
echo "[$(date -Is)] PF00905 donor tree, $(grep -c '^>' "$aln") tips, threads=${SLURM_CPUS_PER_TASK:-32}"
"$IQTREE" --version | head -1
"$IQTREE" -s "$aln" -m "Q.pfam+R10" -B 1000 --bnni -alrt 1000 \
  -T "${SLURM_CPUS_PER_TASK:-32}" --seed 20261207 --prefix "$prefix"
echo "[$(date -Is)] done"
