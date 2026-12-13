# 参考锚点（PF00144 / PF00905 / PF13354）—— 第二版

更新于 2026-12-03。**请使用 v2 文件**；v1（`anchor_candidates.tsv`、`recommended_anchors_46.faa`）仅作存档保留。

## 文件
- `recommended_anchors_v2.faa`：70 条推荐锚点的全长序列。序列 ID 格式为 `家族|功能群|accession`，可以直接和 GTDB 背景合并后建树。
- `anchor_candidates_v2.tsv`：全部候选。每条带 `anchor_group`（推荐时所属的功能群）、`name_check`（BLDB 或常用名）、PDB 和 AlphaFold 信息。
- `build_anchor_table_v2.py` 和 `inputs_v2/`：用来重现结果；功能群和名单都在脚本里的字典 `G` 中。

## 功能群与锚点数量（20 个功能群，每个 2–5 条）
**PF00144（35 条）**
- AmpC：4
- DD-肽酶/R61-like：4
- D-氨肽酶/D-酰胺酶：3
- family VIII 酯酶：5（EstB、EstU1、EstCE1、Arthrobacter EstA、LipL）
- FmtA 类酯酶：2
- 真菌 statin 酯酶/酰基转移酶：3
- NylB：2
- 真核 LACTB：3
- 真菌多聚甘氨酸水解酶：2
- 古菌 Pab87：3
- 噬菌体编码的对照：2（Bxb1 小尾蛋白，有 PDB 9D93；分枝杆菌噬菌体 DD-羧肽酶）
- 有结构但功能未定：2

**PF00905（21 条）**
- class A PBP：4
- class B PBP：5
- 拟杆菌门 class B PBP（pseudo-PBP 供体一侧）：5
- BlaR1/MecR1：2
- class D OXA：5（含拟杆菌门 *Chitinophaga* 的 blaOXA，有 PDB 8EP6）

**PF13354（14 条）**
- A1 革兰氏阴性菌：5
- A1 革兰氏阳性菌/放线菌：3
- A2（PER/VEB/CfxA 型）：4
- 噬菌体编码的对照：2

## 本版改动
1. **EstU1**：不在 UniProt 中，取自 NCBI AFU54388.1，对应 PDB 4IVK。
2. **拟杆菌门供体**：从 GTDB 背景中选出。在 `PF00905_asr_tree.nwk` 上，*Paludibacter* 和 *Azobacteroides* 两条位于病毒 VC001 clade（n2163）内部，另外 3 条是 clade 外按枝长最近的序列，分属 Schleiferiaceae、Lentimicrobiaceae 和 Flavobacteriaceae。5 条都是完整的 class B PBP（PBP_dimer + PASTA）。
3. **4 条待核对的 PBP**：*B. subtilis* PBP4 (P40750) 和 PBP2D (P70997) 含转糖基酶结构域，归为 class A。PBP4B (O32032) 和 PBP-H (Q796K8) 是单功能转肽酶，归为 class B。
4. **BLDB 核对**：按 GenPept ID 匹配，直接对上的有 EC-1 (P00811)、ACT/P99 (P05364)、OXA-23、BlaP-1 (P00808)、TEM、CfxA 家族 (P30899)。另外 YbxI 在 BLDB 中名为 BSD-1，属 class D。TEM/SHV/CTX-M/KPC/GES/OXA-48 等大家族在 BLDB 的单独页面上，这里使用的是和 BLDB 一致的标准名称。
5. **需要注意**：
   - SJ46 噬菌体的 β-内酰胺酶序列是 CTX-M 样的。
   - phiX174 和 f1 在 UniProt 中的 "β-lactamase" 条目来自克隆载体，已排除。
   - Gordonia 噬菌体卷尺蛋白（2228 aa）只应截取 PF13354 结构域区段建树。
   - E2NI36 是否属于 CepA 家族需要序列比对确认。
   - A2 分组按 Philippon 的分类，需要在树上确认。
6. 有 15 条 UniProt 锚点没有实验结构，结构比对时用 `AF-<accession>-F1`。5 条 GTDB 序列不在 AlphaFold 数据库中，需要自己预测。
