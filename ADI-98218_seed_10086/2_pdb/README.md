# 第 2 步 · ADI 的 PDB 和残基编号

[项目总览](../README.md) · [转换脚本](cif_to_pdb.py) · [逐文件检查表](stage2_handoff.csv) · [第 3 步操作](../3_leap_pdb/README.md)

已完成父代 p246 和 13 个代表子代的转换。14 份复合物和 14 份游离 VHH 均通过第 2 步文件校验和第 3 步的 PDB 解析、编号及二硫键记录检查。第 3 步已运行 PROPKA 和 Reduce，见 [HIS 建议表](../3_leap_pdb/his_review.csv)。尚未生成 LEaP PDB。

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
