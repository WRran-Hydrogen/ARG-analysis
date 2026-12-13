#!/bin/bash
#SBATCH --partition=compute
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=3-00:00:00
#SBATCH --job-name=sbl_v2_anchor_tree
#SBATCH --array=1-3
#SBATCH --output=logs/v2_tree_%A_%a.out
#
# 加入 70 条功能锚点后重建三个家族的主树（v2）。资源设置和原 02_run_iqtree.sh 一致。
# 用法：在 v2_anchors/ 目录下（上传到集群后的文件夹名）执行  mkdir -p logs && sbatch run_iqtree_v2.sh
#
# 输入：alignments/<PF>.v2.hmm_out.fa，即原主树输入集（combined_tree_dom + sister-PRE 外群）加上 ANCHOR|*，
#       用官方 Pfam HMM 做 hmmalign，只保留 match state（和 01_build_alignments.py 的 hmm 轨道一致）。
# 模型：沿用原 primary.hmm_out 主树的 BIC 最优模型。支持度为 UFBoot 1000 + --bnni 和 SH-aLRT 1000。
# 中断后直接重新 sbatch 即可，IQ-TREE 会从 .ckp.gz 检查点续跑（脚本里没有加 -redo）。
set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"

# 和原流程一样，可以从 hpc.env 读取 SBL_HPC_IQTREE。集群用 module 或 conda 的话，在下面取消注释并按实际情况修改：
for env_file in ./hpc.env ../config/hpc.env; do [[ -f "$env_file" ]] && { set -a; source "$env_file"; set +a; }; done
# module load iqtree/2.4.0
# source ~/miniconda3/etc/profile.d/conda.sh && conda activate sbl
IQTREE="${SBL_HPC_IQTREE:-iqtree2}"
command -v "$IQTREE" >/dev/null || { echo "找不到 $IQTREE：请设置 SBL_HPC_IQTREE，或取消上面 module/conda 一行的注释" >&2; exit 1; }

FAMS=(PF00144 PF00905 PF13354)
MODELS=("Q.pfam+I+R10" "Q.pfam+R10" "Q.pfam+R10")
i=$((SLURM_ARRAY_TASK_ID-1)); fam=${FAMS[$i]}; model=${MODELS[$i]}
aln=alignments/${fam}.v2.hmm_out.fa
prefix=trees/${fam}/${fam}.v2.hmm_out
mkdir -p trees/${fam}
if [[ -s ${prefix}.treefile && -s ${prefix}.iqtree ]]; then echo "已完成：${prefix}.treefile"; exit 0; fi
echo "[$(date -Is)] ${fam} model=${model} threads=${SLURM_CPUS_PER_TASK:-16} $($IQTREE --version | head -1)"
"$IQTREE" -s "$aln" -m "$model" -B 1000 --bnni -alrt 1000 \
  -T "${SLURM_CPUS_PER_TASK:-16}" --seed 20261121 --prefix "$prefix"
echo "[$(date -Is)] ${fam} done"
