# 第 2 步 · ADI 二硫键复核与 PDB 编号

[项目总览](../README.md) · [转换脚本](cif_to_pdb.py) · [逐文件检查表](stage2_handoff.csv) · [第 3 步操作](../3_leap_pdb/README.md)

已完成父代 p246 和 13 个代表子代的转换。14 份复合物和 14 份游离 VHH 均通过第 2 步文件校验和第 3 步的 PDB 解析、编号及二硫键记录检查。第 3 步已运行 PROPKA 和 Reduce，见 [HIS 建议表](../3_leap_pdb/his_review.csv)。[28 份 LEaP 输入 PDB](../3_leap_pdb/stage3_handoff.csv) 已逐一核验。

## 本次采用的配对

[主表 · 18 项](disulfide_review.csv) · [异常 · 29 条](disulfide_exceptions.csv) · [逐结构明细 · 84 条](disulfide_details.csv)

本轮 18 项均由助手按授权填入 `KEEP` 和 `YES`，理由见 I 列。原有 PDB 和 HIS 证据均已保留。以下行号含表头，排序后可按样本与配对定位。

| 行 | 预期配对 | Sγ–Sγ 范围（Å） | 参考距离（Å） | 提醒 |
|---|---|---:|---:|---|
| 2 | CD3 D37–D73 | 1.6705–1.7834 | 1.7945 | 14/14 偏短，参考坐标也略短 |
| 3 | CD3 D93–D96 | 1.5887–1.8693 | 1.7789 | 13/14 偏短，优先查看 `p246_f025_rep2` |
| 4 | CD3 E49–E98 | 2.0088–2.1811 | 2.0172 | 0/14 异常 |
| 5 | CD3 E119–E122 | 1.7773–2.0320 | 1.9956 | 2/14 偏短 |
| 6–19 | VHH H22–H95 | 2.1349–2.2103 | — | 0/28 异常，每个设计确认一次 |

[参考 CD3](../0_initial_CIF/CD3/CD3_ecto_D22-105_E23-126.cif) 只提供坐标，未显式标注二硫键。两支 VHH 的原始坐标一致。明细中同时保留了两端键角和 χ₃。29 条提醒均为距离低于 1.80 Å，按距离由短到长列出。每对的两个 Sγ 互为最近邻。D93–D96 和 E119–E122 的 CXXC 模体沿用氧化成键假设，距离本身无法确定氧化态。D37–D73 的 χ₃ 为 44.35°–55.60°，后续最小化后应复查距离与角度。

## 操作

从仓库根目录执行。生成建议、检查决定和写入结构是三个独立操作。每个操作都使用本项目的清单及输出目录。

```bash
# 基于第 1 步 CIF 生成复核表，不写 PDB
./run_fep.sh ADI-98218_seed_10086 2 --all --suggest

# 只读复查，待确认、HOLD、来源变化或只读列有误均返回非零状态
./run_fep.sh ADI-98218_seed_10086 2 --all --check-review --verify-all
```

**只编辑 `disulfide_review.csv` 的 G、H、I 三列。** 接受 F 列的 `KEEP` 时 G 列留空，H 列逐项从 `PENDING` 改为 `YES`。需要暂停时 G 列填 `HOLD`，I 列可写理由。共享键的决定应用于整批 CD3，VHH 的决定应用于该设计的两支。确认仅保留预定连接，不能解除距离超限或更改配对。

- `--all` 沿用第 1 步按父代筛选后的代表设计。建议先完成整个 Framework 的评估再确认。使用 `--design ID` 追加或复查单个设计时，原有共享配对的成员仍会核对。即使指定 `--system`，复核也检查两支。
- `--verify-all` 会从 CIF 重新核算几何。否则在核对来源、配对和只读数据后复用已测数值。重复建议保留依据未变的人工选择。三张表请一起归档。
- 全部相关决定通过后才可另行执行第 2 步 `--run`。已有且核验一致的 `system.pdb` 和 `residue_map.csv` 会跳过，不覆盖已有文件。`--status` 只检查已有产物，不能代替人工确认。第 3 步生成 HIS 建议、写 LEaP PDB 和第 4 步建模前也会核对二硫键决定。
- [本阶段调用脚本](review_disulfides.py) 通过[公共入口](../fep_common.py) 调用[根目录二硫键子程序](../../disulfide_review/)。项目配对来自 [residues.py](../residues.py)，转换仍由 [cif_to_pdb.py](cif_to_pdb.py) 完成。

## 逐个检查

每个端点目录含 `system.pdb`、`residue_map.csv` 和 `pdb.complete.json`。复合物含 308 个残基条目，包括 D、E 链的两个 NME。游离态为 118 个 H 链残基。两支 H 链的原子、编号和坐标完全一致。`amber_resseq` 留空，等第 4 步回填。

| 设计 | H 链突变 | CD3–VHH | 游离 VHH |
|---|---|---|---|
| p246 | 父代 | [PDB](CD3-VHH/p246/parent/system.pdb) · [编号](CD3-VHH/p246/parent/residue_map.csv) | [PDB](VHH/p246/parent/system.pdb) · [编号](VHH/p246/parent/residue_map.csv) |
| p246_f015_rep3 | S27N S28N | [PDB](CD3-VHH/p246/offspring/f015_rep3/system.pdb) · [编号](CD3-VHH/p246/offspring/f015_rep3/residue_map.csv) | [PDB](VHH/p246/offspring/f015_rep3/system.pdb) · [编号](VHH/p246/offspring/f015_rep3/residue_map.csv) |
| p246_f015_rep11 | S27T | [PDB](CD3-VHH/p246/offspring/f015_rep11/system.pdb) · [编号](CD3-VHH/p246/offspring/f015_rep11/residue_map.csv) | [PDB](VHH/p246/offspring/f015_rep11/system.pdb) · [编号](VHH/p246/offspring/f015_rep11/residue_map.csv) |
| p246_f025_rep1 | I51V D58N | [PDB](CD3-VHH/p246/offspring/f025_rep1/system.pdb) · [编号](CD3-VHH/p246/offspring/f025_rep1/residue_map.csv) | [PDB](VHH/p246/offspring/f025_rep1/system.pdb) · [编号](VHH/p246/offspring/f025_rep1/residue_map.csv) |
| p246_f025_rep2 | S27D S56D | [PDB](CD3-VHH/p246/offspring/f025_rep2/system.pdb) · [编号](CD3-VHH/p246/offspring/f025_rep2/residue_map.csv) | [PDB](VHH/p246/offspring/f025_rep2/system.pdb) · [编号](VHH/p246/offspring/f025_rep2/residue_map.csv) |
| p246_f025_rep5 | S30D D31S | [PDB](CD3-VHH/p246/offspring/f025_rep5/system.pdb) · [编号](CD3-VHH/p246/offspring/f025_rep5/residue_map.csv) | [PDB](VHH/p246/offspring/f025_rep5/system.pdb) · [编号](VHH/p246/offspring/f025_rep5/residue_map.csv) |
| p246_f025_rep7 | S27D S105D | [PDB](CD3-VHH/p246/offspring/f025_rep7/system.pdb) · [编号](CD3-VHH/p246/offspring/f025_rep7/residue_map.csv) | [PDB](VHH/p246/offspring/f025_rep7/system.pdb) · [编号](VHH/p246/offspring/f025_rep7/residue_map.csv) |
| p246_f025_rep8 | S27T S28D T102S S105N | [PDB](CD3-VHH/p246/offspring/f025_rep8/system.pdb) · [编号](CD3-VHH/p246/offspring/f025_rep8/residue_map.csv) | [PDB](VHH/p246/offspring/f025_rep8/system.pdb) · [编号](VHH/p246/offspring/f025_rep8/residue_map.csv) |
| p246_f025_rep11 | S56T S105H | [PDB](CD3-VHH/p246/offspring/f025_rep11/system.pdb) · [编号](CD3-VHH/p246/offspring/f025_rep11/residue_map.csv) | [PDB](VHH/p246/offspring/f025_rep11/system.pdb) · [编号](VHH/p246/offspring/f025_rep11/residue_map.csv) |
| p246_f035_rep5 | S27N S105D | [PDB](CD3-VHH/p246/offspring/f035_rep5/system.pdb) · [编号](CD3-VHH/p246/offspring/f035_rep5/residue_map.csv) | [PDB](VHH/p246/offspring/f035_rep5/system.pdb) · [编号](VHH/p246/offspring/f035_rep5/residue_map.csv) |
| p246_f035_rep8 | S27D S28T | [PDB](CD3-VHH/p246/offspring/f035_rep8/system.pdb) · [编号](CD3-VHH/p246/offspring/f035_rep8/residue_map.csv) | [PDB](VHH/p246/offspring/f035_rep8/system.pdb) · [编号](VHH/p246/offspring/f035_rep8/residue_map.csv) |
| p246_f035_rep9 | S27D D31S | [PDB](CD3-VHH/p246/offspring/f035_rep9/system.pdb) · [编号](CD3-VHH/p246/offspring/f035_rep9/residue_map.csv) | [PDB](VHH/p246/offspring/f035_rep9/system.pdb) · [编号](VHH/p246/offspring/f035_rep9/residue_map.csv) |
| p246_f035_rep10 | S27N T52D G54A S56W Y99L T102N | [PDB](CD3-VHH/p246/offspring/f035_rep10/system.pdb) · [编号](CD3-VHH/p246/offspring/f035_rep10/residue_map.csv) | [PDB](VHH/p246/offspring/f035_rep10/system.pdb) · [编号](VHH/p246/offspring/f035_rep10/residue_map.csv) |
| p246_f035_rep11 | S27D D31S A103S S105D | [PDB](CD3-VHH/p246/offspring/f035_rep11/system.pdb) · [编号](CD3-VHH/p246/offspring/f035_rep11/residue_map.csv) | [PDB](VHH/p246/offspring/f035_rep11/system.pdb) · [编号](VHH/p246/offspring/f035_rep11/residue_map.csv) |

## 进入第 3 步前

- 14 个复合物均含 D89、E61、E81 三个 HIS。只有 `p246_f025_rep11` 还带 H105，两支均已识别到 S105H。15 份 PDB 含 HIS，另 13 份游离态无 HIS。第 3 步保留 [44 条逐结构 HIS 记录](../3_leap_pdb/his_details.csv)，汇总为 [5 项人工决定](../3_leap_pdb/his_review.csv)。
- [逐文件检查表](stage2_handoff.csv) 的 `stage3_input_check=PASS` 表示输入能被读取和对应，不代表已经完成质子化判断、能量最小化或物理合理性验收。表中的文件路径相对本 Framework 根目录。
- 按[项目现有几何提醒范围](../rfd4.py)，14 个复合物中有 29 处 Sγ–Sγ 距离低于 1.80 Å，涉及 D37–D73（14 处）、D93–D96（13 处）和 E119–E122（2 处）。最短为 `p246_f025_rep2` 的 D93–D96，约 1.589 Å。所有配对按原方案保留。
- `p246_f025_rep1` 的 E34–E35 和 H106–H107 肽键 C–N 距离分别约为 1.149 Å 和 1.137 Å，均低于 1.15 Å。后者在两支中都有。这些几何提醒在第 1 步的 `source.json` 中已有记录。建议在建模及最小化后复查。
- 生成环境为 Python 3.12.14、Gemmi 0.7.5。以第 1 步 CIF 为基准，45,552 条原子记录的单坐标分量最大舍入误差小于 0.0005 Å。

在仓库根目录可只读复核本步。

```bash
./run_fep.sh ADI-98218_seed_10086 2 --all --status --verify-all
```
