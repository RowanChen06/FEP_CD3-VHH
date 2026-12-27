# FEP_CD3-VHH

每个 Framework 独立管理 CD3–VHH 复合物和游离 VHH。点选项目名可查看 0–13 步目录、结构来源和每组比较的入口。

| Framework | 父代 | 子代总数 | RFD4 保留 | 与父代同序列 | 额外重复 | 待评估的序列差异 |
|---|---|---:|---:|---:|---:|---:|
| [ADI-98218_seed_10086](ADI-98218_seed_10086/) | [p246](ADI-98218_seed_10086/0_initial_CIF/p246/parent/) | 36 | 22 | 9 | 0 | [13](ADI-98218_seed_10086/transformation_manifest.csv) |
| [h-NbBCII10](h-NbBCII10/) | [p602](h-NbBCII10/0_initial_CIF/p602/parent/) | 36 | 33 | 22 | 2 | [9](h-NbBCII10/transformation_manifest.csv) |

**当前进度**　已建目录、索引和比较计划。去重仅在同一父代的保留样本内按 VHH 的 H 链序列进行。尚未运行 MD 或 FEP，表中没有亲和力结论。

## 检查一个设计

1. 从各项目的 `design_manifest.csv` 按 `design_id` 查原始样本及对应的 `canonical_id`。第 0 步保留所有样本的独立记录。
2. 在第 1–9 步的 `CD3-VHH` 和 `VHH` 目录下，按 `endpoint_subdir` 找到复合物和游离态各自的端点。
3. 从 `transformation_manifest.csv` 选择比较。在第 10–12 步按 `relative_dir` 找两条路径，最后到第 13 步查看汇总。

三个比较分区分别支持父代间、父子代间和子代间比较。每个 Framework 本轮只纳入一个父代，因此仅登记父子代比较。跨家族或跨 Framework 的相对值需要共同参考或经过验证的连接路径才能比较。

## 数据来源

CD3 原件来自[原仓库的抗原文件](https://github.com/RowanChen06/FEP_CD3-VHH/blob/3ab36d93515b98c5f17472a436124c6dfecec88b/0_initial_CIF/CD3_ecto_D22-105_E23-126.cif)，两个项目各自保存字节相同的副本。VHH 结构来自 [RFD4 归档 9b10d7a](https://github.com/RowanChen06/rfd4-CD3-VHH/tree/9b10d7aba4052eac8589577569c7fe4e6f0abd83)。GitHub 中每个设计的第 0 步 README 提供三个固定版本的链接，`structure_sources.csv` 记录路径和 SHA-256。空目录以 `.gitkeep` 保留。
