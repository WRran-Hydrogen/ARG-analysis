#!/bin/bash
#SBATCH --job-name=peftsp_loc
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --qos=gpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=80G
#SBATCH --time=12:00:00
#SBATCH --output=/gpfs/scratch/hcb24wcu/sbl_reanalysis/localisation_2026/logs/peft_sp_%j.log
# PEFT-SP (LoRA on ESM2-3B, released checkpoint test_0_valid_1 as in the repo's run_prediction.sh).
# predict.py truncates to the first 70 aa (args_maker default --max_length 70) and takes no kingdom input.
set -euo pipefail
B=/gpfs/scratch/hcb24wcu/sbl_reanalysis/localisation_2026
P=$B/peft_sp
PY=$P/env/bin/python
OUT=${OUT:-$B/peft_sp/out}; mkdir -p "$OUT"
nvidia-smi -L || true
# two-line FASTA (predict.py reads header/sequence by alternating lines)
awk '/^>/{if(s)print s; print; s=""; next}{s=s $0}END{print s}' $B/localisation_input.faa > $OUT/input_2line.faa
start=$(date +%s)
"$PY" $B/slurm/peft_sp_run.py $OUT/input_2line.faa $OUT/prediction_raw.csv \
  --model_architecture esm2_t36_3B_UR50D \
  --model_filename $P/model/ESM2-3B/test_0_valid_1/model.pt \
  --constrain_crf --average_per_kingdom --sp_region_labels \
  --prompt_method NoPrompt --prompt_len 0 \
  --num_end_lora_layers 35 --num_lora_r 8 --num_lora_alpha 8
echo "runtime_s=$(( $(date +%s) - start ))"
"$PY" $B/slurm/peft_sp_postprocess.py $OUT/input_2line.faa $OUT/prediction_raw.csv $OUT/peft_sp_predictions.tsv
