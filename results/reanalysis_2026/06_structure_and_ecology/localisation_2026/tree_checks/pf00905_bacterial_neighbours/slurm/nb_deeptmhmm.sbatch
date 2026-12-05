#!/bin/bash
#SBATCH --job-name=dtm_nb
#SBATCH --partition=compute
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=/gpfs/scratch/hcb24wcu/sbl_reanalysis/localisation_2026/pf00905_neighbours/logs/deeptmhmm_%j.log
# DeepTMHMM 1.0 (same academic install and env as job 5243924), CPU.
set -euo pipefail
N=/gpfs/scratch/hcb24wcu/sbl_reanalysis/localisation_2026/pf00905_neighbours
INSTALL=/gpfs/home/hcb24wcu/Mock_lab/yao/xueqiong_tm/DeepTMHMM
PY=/gpfs/home/hcb24wcu/micromamba/envs/DEEPTMHMM/bin/python3
OUT=$N/deeptmhmm/run
rm -rf "$OUT"; mkdir -p $N/deeptmhmm
cd "$INSTALL"
"$PY" predict.py --fasta "$N/neighbours_input.faa" --output-dir "$OUT"
rm -rf "$OUT/embeddings"
