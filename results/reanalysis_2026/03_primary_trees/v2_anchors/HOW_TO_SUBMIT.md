# 在 HPC 上提交 v2 树

1. **上传**：把整个 `trees_v2_anchors` 文件夹传到集群，例如
   `scp -r trees_v2_anchors <用户名>@<集群地址>:$SBL_HPC_BASE/`
2. **检查 IQ-TREE**：登录后先确认能找到 IQ-TREE（原流程要求 ≥ 2.4.0）：`iqtree2 --version`。
   如果需要 `module load` 或 conda，在 `run_iqtree_v2.sh` 第 19–20 行取消注释并修改；
   也可以把原来的 `hpc.env` 复制到这个文件夹里，脚本会读取其中的 `SBL_HPC_IQTREE`。
3. **提交**：
   ```
   cd $SBL_HPC_BASE/trees_v2_anchors
   mkdir -p logs
   sbatch run_iqtree_v2.sh        # 作业数组 1-3：PF00144 / PF00905 / PF13354
   squeue -u $USER                # 查看作业状态
   tail -f logs/v2_tree_*_1.out   # 查看 PF00144 的日志
   ```
   分区名沿用原脚本的 `compute`；如果你的集群分区名不同，改第 2 行。
4. **预计时间**：原主树在 16 核上约 11 小时（包括 ModelFinder）。这次固定了模型，应该会更快。中断后重新 `sbatch` 即可从检查点续跑。
5. **拿回结果**：每个家族的 `trees/<PF>/` 下需要拿回 `.treefile`、`.contree` 和 `.iqtree` 三个文件，放回你电脑上的 `SBL_research/results/reanalysis_2026/03_primary_trees/v2_anchors/trees/`，或者直接发给我，我来做功能群划分和病毒/NCLDV 的落位统计。
