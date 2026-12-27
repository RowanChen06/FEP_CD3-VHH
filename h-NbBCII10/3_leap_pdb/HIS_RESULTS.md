# h-NbBCII10 第 3 步 · pH 7.35 的 HIS 复核结果

[主表](his_review.csv) · [逐结构明细](his_details.csv) · [异常与提示](his_exceptions.csv) · [补充对照](his_evidence/controls.json) · [20 份 LEaP 输入](README.md#按设计查看-leap-输入)

本批次有 10 个复合物、10 个游离态。11 份含 HIS，各自运行 PROPKA 和 Reduce。9 份游离态为 `NO_HIS`。32 条 HIS 记录中，26 条初始候选为 HIE，6 条因翻环未给出候选。按授权由助手代填 5 项决定，在原始重原子坐标上统一选用 HIE。所有原始警告和候选均保留。

## E105H 的电荷与氢键

[`p602_f035_rep11`](../0_initial_CIF/p602/offspring/f035_rep11/) 仅有 E105H。两支起点均来自同一份 RFD4 结构，重原子坐标相同，分别计算以考察移除抗原后的环境变化。

| 体系 | PROPKA pKa | 估算 HIP 占比 | 本轮模板 | 原始结果 |
|---|---:|---:|---|---|
| [复合物](CD3-VHH/p602/offspring/f035_rep11/leap.pdb) | 6.09 | 5.21% | HIE | [pKa](his_evidence/pdb/851685824ed98e3d57380d91480fe8535d8eeb41ac6495fe68da9d13c03ceb81/input.pka) · [Reduce](his_evidence/pdb/851685824ed98e3d57380d91480fe8535d8eeb41ac6495fe68da9d13c03ceb81/reduce.pdb) |
| [游离 VHH](VHH/p602/offspring/f035_rep11/leap.pdb) | 6.14 | 5.81% | HIE | [pKa](his_evidence/pdb/ab50799435366aff46c3666c9dcff74db24167a6a3e0565b1df17505336b07c7/input.pka) · [Reduce](his_evidence/pdb/ab50799435366aff46c3666c9dcff74db24167a6a3e0565b1df17505336b07c7/reduce.pdb) |

pKa 的复合物值减游离态值为 −0.05。按单个位点的 Henderson–Hasselbalch 关系估算，pH 7.35 时两支均以中性态为主。相对父代常规 GLU⁻，E105H 转为 HIE 时**两支的侧链电荷都增加 1 e**。后续 FEP 设计需考虑带电转化。

- 在原始坐标上，两个环氮到其他残基最近的 N/O/S 距离约为 4.20 Å，3.5 Å 内未见可直接区分 HID 和 HIE 的极性邻居。复合物中咪唑环重原子到 CD3 最近约 7.69 Å。
- Reduce 4.17 默认探针和 `-NOFLIP` 分别给出 HIE/HIE，环朝向类别为 X。将探针半径改为 0.25 Å 后，允许或禁止翻环都给出 HID/HID，类别为 K。这四组对照没有改变该环的重原子坐标。两支均采用主计算的 HIE，互变异构体选择仍有不确定性。若该比较对模板敏感，HID/HID 可用作独立对照。
- 静态预测无法确定溶液中的真实占比或结合自由能。两态的近似 pKa 不能证明质子化不随结合改变。

## CD3 的三项决定

| 位点 | 10 个复合物的 pKa | 选择依据 |
|---|---|---|
| D89 | 2.99–3.21 | 倾向中性。主计算有 6 份翻环，固定原朝向时 10 份均为 HIE。仍有碰撞标记 C，原始环与 E 链 Val38 的 CG2 最近约 2.61 Å |
| E61 | 5.45–5.63 | 10 份均为 HIE，NE2 供氢方向与 E 链 Ser93 主链氧相容 |
| E81 | 5.74–5.90 | 10 份均为 HIE，ND1 可接受 E 链 Thr48 供氢。估算 HIP 占比约 2.4%–3.4% |

[12 条提示](his_exceptions.csv) 包括 D89 的 4 条结构差异、6 条位点警告及 H105 的两条独立复核记录。D89 未翻环的 4 份为 `p602`、`p602_f025_rep8`、`p602_f035_rep6` 和 `p602_f035_rep10`。每份结构独立计算后，再按本框架的同一 CD3 位点汇总。

## 证据与局限

主计算使用 Python 3.12.14、PROPKA 3.5.1 和 [Reduce 4.17](https://github.com/rlabduke/reduce/commit/6749e64de95fd37bc552014c03a0ababba8a8ef3)。[主计算目录](his_evidence/pdb/) 保留输入、命令、输出及校验值。[补充对照](his_evidence/controls.json) 保留原始注释摘录与输出摘要，复用主计算结果，针对 D89 与 E105H 额外核对禁止翻环和探针半径的影响。

[第 2 步](../2_pdb/README.md) 的 14 个零占有率原子在每个体系中均保留。它们距最近 HIS 环重原子约 13.61 Å，距 H105 环至少 18.80 Å。Reduce 取向调整时忽略这些原子，远程静电影响仍有不确定性。所有 LEaP 输入均使用第 2 步坐标，短接触仍需在后续建模中检查。
