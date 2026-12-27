# ADI 第 3 步 · pH 7.35 的 HIS 复核结果

[编辑主表](his_review.csv) · [逐结构明细](his_details.csv) · [异常与提示](his_exceptions.csv) · [操作说明](README.md) · [主计算证据](his_evidence/pdb/) · [对照结果与原始记录摘录](his_evidence/controls.json)

**本轮已完成 [28 份 LEaP 输入 PDB](stage3_handoff.csv)。** 14 个设计共 28 份 PDB，15 份含 HIS，另 13 份游离态标为 `NO_HIS`。44 条 HIS 记录包括 CD3 的 42 条和 VHH 的 2 条。逐结构计算给出了 31 条 HIE 候选，13 条因咪唑环移动而留空。主表共 5 项，3 个 CD3 位点分别统一确认，S105H 两支独立确认。5 项均由助手按授权在 `manual_state` 填入 `HIE`，`confirmed` 为 `YES`。逐行理由见 `note`。

## S105H 的两支如何选择

在 [`p246_f025_rep11`](../0_initial_CIF/p246/offspring/f025_rep11/) 中，H 链同时有 `S56T` 和 `S105H`。在确认表中筛选 `site_label=S105H` 即可看到两行。**保留第 2 步重原子坐标的固定微观态 FEP，首选复合物 HIE、游离态 HIE。** 中性状态的依据强于区分 HID 与 HIE 的依据。

| 体系 | PROPKA pKa | 估算 HIP 占比 | Reduce 4.17 默认结果 | 原始证据 |
|---|---:|---:|---|---|
| CD3–VHH | 5.62 | 1.83% | HIE，未翻环 | [pKa](his_evidence/pdb/cc4edd7ab7d2f892887681f8b3787a4b1d23381ab6fdad93c233252ed5d8a52d/input.pka) · [Reduce](his_evidence/pdb/cc4edd7ab7d2f892887681f8b3787a4b1d23381ab6fdad93c233252ed5d8a52d/reduce.pdb) |
| 游离 VHH | 5.90 | 3.43% | HIE，未翻环 | [pKa](his_evidence/pdb/940fd056fa749ce3cc6fb2360a8bd9fdfccd3b6ec02edf6b789170afbbda21c5/input.pka) · [Reduce](his_evidence/pdb/940fd056fa749ce3cc6fb2360a8bd9fdfccd3b6ec02edf6b789170afbbda21c5/reduce.pdb) |

- **电荷。** 结合态减游离态的 ΔpKa 为 −0.28，两支 pKa 均低于 7.35。按单个位点的 Henderson–Hasselbalch 关系估算，HIP 在两支都是少数。PROPKA 的埋藏指标从游离态的 0% 增至复合物的 18%，去溶剂化分项从 −0.40 变为 −0.69，数值变化与 pKa 小幅下降相符。单帧预测无法证明结合时发生质子交换。
- **氢键。** HIE 的 NE2 带氢，ND1 可受氢。两支均有 Tyr32–OH···ND1(His105) 候选，O···N 3.022 Å、H···N 2.182 Å、O–H···N 178.0°。Ser107 的 OG 距 ND1 约 3.47 Å，未达到本次候选氢键的方向和氢距离条件。复合物中 His105 咪唑环重原子距 CD3 最近约 7.75 Å，未见该环直接与抗原形成氢键。
- **不确定性。** 两支 H 链起始坐标相同。分别评估能检验去掉抗原后的静电环境差别，不能替代游离态构象采样。主计算的 Reduce `USER MOD` 均为 `X`，表示翻环方向不确定。这个标签与环氮的质子化选择是两件事。主表已将两行都标为 `REDUCE_UNCERTAIN`，原始信号仍可在明细的 `reduce_category` 查看。

### H105 对 Reduce 参数的敏感性

使用同一批输入、同一版 Reduce 和同一份字典，只改变翻环选项及探针半径。下表是两支分别得到的结果。探针半径是 Reduce 的接触评分参数。

| 探针半径 | Reduce 选项 | 复合物 | 游离态 | 与第 2 步咪唑环的关系 |
|---|---|---|---|---|
| 0.00 Å | `-BUILD`，主计算 | HIE | HIE | 保持原位，类别 X |
| 0.00 Å | `-NOFLIP` | HIE | HIE | 保持原位，类别 X |
| 0.25 Å | `-BUILD -RADius0.25` | HIE | HIE | 均翻环，环重原子最大位移约 2.30 Å，类别 F |
| 0.25 Å | `-NOFLIP -RADius0.25` | HID | HID | 保持原位，类别 X |

旧探针设置下，限制翻环会使两支同时偏向 HID。若后续评估对 H105 很敏感，可把 HID/HID 作为成对的敏感性对照。不要把翻环后的 HIE 直接视为原坐标上的同一氢键网络，也不要据此推断结合自由能排序。

## 还要重点复核哪些位点

| CD3 位点 | 14 个复合物的 pKa 范围 | 建议复核方式 |
|---|---|---|
| D89 | 3.04–3.23 | **G2 已填 HIE。** Reduce 将两种朝向标记为有碰撞（C）。其中 13 个体系翻环，建议栏留空。仅 `p246_f035_rep9` 未翻环并给出 HIE，同样有碰撞。禁止翻环时 14 个体系都给出 HIE，但碰撞仍在。原始环与 E 链 Val38 的 CG2 最近可到 2.57 Å，选定模板不会消除该接触。 |
| E61 | 5.48–5.62 | 14 行均建议 HIE，Reduce 标记 K，保留原朝向。 |
| E81 | 6.53–6.63 | 14 行均建议 HIE 且带 `NEAR_PH`。估算 HIP 占比约 13%–16%，本轮统一采用 HIE，微观态选择仍有不确定性。 |

[异常与提示](his_exceptions.csv) 共 30 行。第 1 条数据是 `p246_f035_rep9` 的 D89，属于唯一的 `STRUCTURE_EXCEPTION`。另有 27 条 `SITE_WARNING`（其余 13 条 D89 和 14 条 E81）及 2 条 `INDIVIDUAL_REVIEW`（两支 H105）。这 30 行不需要额外填写。异常结构也受这个 CD3 位点的统一决定约束。

## 本轮写入结果

[主表](his_review.csv) 的 G2–G6 和 H2–H6 记录实际采用的模板及确认状态。3 项 CD3 决定用于 14 个复合物，S105H 的两支各有独立决定，均采用中性 HIE。`p246_f025_rep11` 的 S56T 和 S105H 按这套模板合计侧链电荷变化为 0。[复合物](CD3-VHH/p246/offspring/f025_rep11/leap.pdb)与[游离态](VHH/p246/offspring/f025_rep11/leap.pdb)都保留原始重原子坐标。

## 计算与证据

- 第 2 步输入来自 [8b4a346](https://github.com/RowanChen06/FEP_CD3-VHH/commit/8b4a3462f5839ca7745382c7bc9142391ab0c268)。第 3 步调用 `--all --suggest --ph 7.35 --verify-all --jobs 4`。Python 3.12.14、PROPKA 3.5.1、[Reduce 4.17（6749e64）](https://github.com/rlabduke/reduce/commit/6749e64de95fd37bc552014c03a0ababba8a8ef3)。主表只使用正常退出且通过校验的结果。
- 首次试算时 AmberTools 提供的 Reduce 4.10 在复合物返回非零退出码。4.17 修复了相关的退出码判断，本次在云工作区用该版官方源码编译并统一重跑。4.10 的试算未纳入表格。两版默认探针半径不同，已在 4.17 上单独对照。未更改服务器全局配置。
- `his_evidence/pdb/<evidence_id>/` 保留主计算的输入、输出、命令行和校验值。`his_evidence/reviews/<review_id>.json` 是读表时的只读参照。`controls.json` 保留额外对照的选项、摘要、关键原始行和文件哈希。所有 Reduce 坐标只用于检查。第 3 步正式输出使用第 2 步的原始重原子坐标。
- 已有确认表可以直接复核，当前不需要重复运行 `--suggest`。上述估算依赖模型、氢键取向和程序对端基的识别。真实溶液占比、结合自由能与亲和力仍需另行评估。
