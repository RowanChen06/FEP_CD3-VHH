# ADI-98218_seed_10086 第 4 步

[建模入口](run_leap_build.py) · [编号核对](fill_amber_resseq.py) · [共享建模配置](../../simulation_config.toml) · [检查规则和汇总字段](../../leap_build/README.md)

本步读取[第 3 步的 LEaP 输入](../3_leap_pdb/stage3_handoff.csv)，沿用确认过的二硫键、HIS 模板与 NME 封端。[检查模板](inspect.leap.in) 用于获取 LEaP 内部编号，[建模模板](build.leap.in) 分别用于探测水盒和正式建模。并发由 [server.env](../../server.env) 中的 `FEP_CPU_JOBS` 管理。

在仓库根目录预览，或核查已有第 4 步完成记录。以下命令都不会调用 tleap。

```bash
./run_fep.sh ADI-98218_seed_10086 4 --all --dry-run
./run_fep.sh ADI-98218_seed_10086 4 --all --status --verify-all
```

可先查看本目录的 `build_summary.csv` 和 `build_warnings.csv`。按 `endpoint` 定位到单个体系，核对 `initial_ions.csv`、`residue_map.csv`、`build_provenance.json` 与原始日志。复合物和游离态分别写入 [CD3-VHH](CD3-VHH/) 和 [VHH](VHH/)。

## 本批结果

**28/28 个体系完成建模，14 个复合物和 14 个游离 VHH 均通过独立文件核验。** 全批汇总中父本的两支显示 `SKIP`，它们在本次正式运行开始时先建好，随后通过完整校验并被复用。其余 26 支显示 `BUILT`。尚未最小化、运行 MD 或计算结合自由能。

[逐结构交接表](stage4_handoff.csv) · [程序汇总](build_summary.csv) · [原始警告](build_warnings.csv) · [短接触定位](contact_review.csv) · [离子复核](ion_review.csv)

- 本批由云端 CPU 运行 AmberTools 24.8 的 tleap。程序、加载文件和 SHA-256 见各体系的 `build_provenance.json`。使用 ff14SB、TIP3P、截角八面体水盒，缓冲距离为 14 Å。先补反离子再加 0.154 mol/L NaCl。两支均沿用已确认的 pH 7.35 组氨酸模板。
- 以 ParmEd 4.3.1 独立读取 `system.prmtop` 和 `system.inpcrd`，核对周期盒、原子数、二硫键、肽键、HIS 氢原子、末端、盐对及总电荷。第 3 步全部重原子刚性叠合后的最大偏差为 0.00000009 Å，最大净电荷残差为 1.9e-07 e。
- `file_check=PASS` 表示独立读取和数据一致性核验通过。`quality=REVIEW` 保留了 LEaP 警告和几何提醒。全部 28 个体系都含末端名称转换提示，另有下列实际几何或初始位置问题，建议在下一阶段对照检查。
- 所有设计的复合物溶质净电荷减去游离态溶质净电荷均为 −13 e。8 个子代与父本电荷不同，两支的变化量逐一一致。进行相应 FEP 前需明确净电荷变化的处理方案。

### 水盒与离子

| 体系 | 总原子数 | 水分子数 | 背景盐对 | 实际背景 NaCl 浓度（mol/L） | 最近周期镜像距离（Å） |
| --- | ---: | ---: | ---: | ---: | ---: |
| 复合物 | 70891–71203 | 22030–22132 | 73–74 | 0.153097–0.155044 | 41.761–41.973 |
| 游离态 | 29130–30825 | 9113–9679 | 31–32 | 0.151818–0.155880 | 40.482–42.394 |

背景盐按晶胞体积取整，不计额外用于中和的离子。最近周期镜像距离取溶质重原子与非零周期镜像之间的最短距离。最小离子–溶质距离为 3.4490 Å，最小离子–离子距离为 2.6969 Å。

### 复核重点

| 类别 | 涉及体系数 | 记录条数 |
| --- | ---: | ---: |
| 二硫键几何 | 14 | 29 |
| C–N 键长 | 2 | 3 |
| HIS 跨链短接触 | 9 | 9 |
| 界面离子 | 1 | 1 |

- 最短二硫键为 `p246_f025_rep2`（CD3-VHH）的 D93-D96，距离 1.5887 Å。最短的异常肽键见 `p246_f025_rep1`（CD3-VHH）的 H106–H107 C–N 1.1373 Å。原始几何保留。请在最小化前核查这些位置，最小化后复测。
- D89 环与 E38 重原子的最近距离为 2.5705–2.9022 Å。子代 `p246_f025_rep11`（S56T、S105H）的 H105 两支均为 HIE，两支的溶质净电荷均与相应父本一致。
- LEaP 报告 128 条近接触，其中 14 条位于 CD3–VHH 界面。最近的一处为 `p246_f015_rep11`（CD3-VHH）的 D33.HG21 与 D60.HB2，相距 0.9790 Å。短接触表已将编号换回原始 PDB，H 表示氢，X 表示重原子。
- 1 个复合物有离子同时靠近 CD3 和 VHH，详情见[离子复核表](ion_review.csv)。判定范围为两侧重原子各 5.0 Å，仅表示初始位置。父本 `p246` 的 Na⁺（Amber 原子 4726）分别距 CD3 和 VHH 最近重原子 4.8749 Å 和 3.5946 Å。

### 各设计文件入口

点击电荷数值进入对应体系目录。电荷为补离子前的溶质电荷，单位为 e。Δq 为同支子代减父本。短二硫键阈值为 1.80 Å。

| 设计 | 突变 | 复合物 | 游离态 | Δq | 短二硫键数（复合 / 游离） | 界面 Na⁺ / Cl⁻ |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `p246` | 父本 | [-13](CD3-VHH/p246/parent/) | [+0](VHH/p246/parent/) | +0 | 3 / 0 | 1 / 0 |
| `p246_f015_rep3` | S27N、S28N | [-13](CD3-VHH/p246/offspring/f015_rep3/) | [+0](VHH/p246/offspring/f015_rep3/) | +0 | 2 / 0 | 0 / 0 |
| `p246_f015_rep11` | S27T | [-13](CD3-VHH/p246/offspring/f015_rep11/) | [+0](VHH/p246/offspring/f015_rep11/) | +0 | 2 / 0 | 0 / 0 |
| `p246_f025_rep1` | I51V、D58N | [-12](CD3-VHH/p246/offspring/f025_rep1/) | [+1](VHH/p246/offspring/f025_rep1/) | +1 | 2 / 0 | 0 / 0 |
| `p246_f025_rep2` | S27D、S56D | [-15](CD3-VHH/p246/offspring/f025_rep2/) | [-2](VHH/p246/offspring/f025_rep2/) | -2 | 2 / 0 | 0 / 0 |
| `p246_f025_rep5` | S30D、D31S | [-13](CD3-VHH/p246/offspring/f025_rep5/) | [+0](VHH/p246/offspring/f025_rep5/) | +0 | 2 / 0 | 0 / 0 |
| `p246_f025_rep7` | S27D、S105D | [-15](CD3-VHH/p246/offspring/f025_rep7/) | [-2](VHH/p246/offspring/f025_rep7/) | -2 | 2 / 0 | 0 / 0 |
| `p246_f025_rep8` | S27T、S28D、T102S、S105N | [-14](CD3-VHH/p246/offspring/f025_rep8/) | [-1](VHH/p246/offspring/f025_rep8/) | -1 | 2 / 0 | 0 / 0 |
| `p246_f025_rep11` | S56T、S105H | [-13](CD3-VHH/p246/offspring/f025_rep11/) | [+0](VHH/p246/offspring/f025_rep11/) | +0 | 1 / 0 | 0 / 0 |
| `p246_f035_rep5` | S27N、S105D | [-14](CD3-VHH/p246/offspring/f035_rep5/) | [-1](VHH/p246/offspring/f035_rep5/) | -1 | 2 / 0 | 0 / 0 |
| `p246_f035_rep8` | S27D、S28T | [-14](CD3-VHH/p246/offspring/f035_rep8/) | [-1](VHH/p246/offspring/f035_rep8/) | -1 | 2 / 0 | 0 / 0 |
| `p246_f035_rep9` | S27D、D31S | [-13](CD3-VHH/p246/offspring/f035_rep9/) | [+0](VHH/p246/offspring/f035_rep9/) | +0 | 3 / 0 | 0 / 0 |
| `p246_f035_rep10` | S27N、T52D、G54A、S56W、Y99L、T102N | [-14](CD3-VHH/p246/offspring/f035_rep10/) | [-1](VHH/p246/offspring/f035_rep10/) | -1 | 2 / 0 | 0 / 0 |
| `p246_f035_rep11` | S27D、D31S、A103S、S105D | [-14](CD3-VHH/p246/offspring/f035_rep11/) | [-1](VHH/p246/offspring/f035_rep11/) | -1 | 2 / 0 | 0 / 0 |

`system.prmtop` 和 `system.inpcrd` 配对使用。`solvated.pdb` 用于查看，大体系中的 PDB 编号可能回绕。交接表和接触表内的路径相对于本目录。核查具体位点时使用 `residue_map.csv` 对照 PDB、LEaP 与 Amber 编号。
