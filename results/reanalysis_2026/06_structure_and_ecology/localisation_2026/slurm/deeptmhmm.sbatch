#!/bin/bash
#SBATCH --job-name=deeptmhmm_loc
#SBATCH --partition=compute
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=/gpfs/scratch/hcb24wcu/sbl_reanalysis/localisation_2026/logs/deeptmhmm_%j.log
# DeepTMHMM 1.0 (academic local package) on CPU; must run from the install dir (relative model paths).
set -euo pipefail
B=/gpfs/scratch/hcb24wcu/sbl_reanalysis/localisation_2026
INSTALL=/gpfs/home/hcb24wcu/Mock_lab/yao/xueqiong_tm/DeepTMHMM
PY=/gpfs/home/hcb24wcu/micromamba/envs/DEEPTMHMM/bin/python3
OUT=$B/deeptmhmm/run
rm -rf "$OUT"   # predict.py refuses an existing output dir
cd "$INSTALL"
start=$(date +%s)
"$PY" predict.py --fasta "$B/localisation_input.faa" --output-dir "$OUT"
echo "runtime_s=$(( $(date +%s) - start ))"
