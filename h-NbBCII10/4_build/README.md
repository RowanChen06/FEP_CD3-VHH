# h-NbBCII10 第 4 步

[建模入口](run_leap_build.py) · [编号核对](fill_amber_resseq.py) · [共享建模配置](../../simulation_config.toml) · [检查规则和汇总字段](../../leap_build/README.md)

本步读取[第 3 步的 LEaP 输入](../3_leap_pdb/stage3_handoff.csv)，沿用确认过的二硫键、HIS 模板与 NME 封端。[检查模板](inspect.leap.in) 用于获取 LEaP 内部编号，[建模模板](build.leap.in) 分别用于探测水盒和正式建模。并发由 [server.env](../../server.env) 中的 `FEP_CPU_JOBS` 管理。

在仓库根目录预览，或核查已有第 4 步完成记录。以下命令都不会调用 tleap。

```bash
./run_fep.sh h-NbBCII10 4 --all --dry-run
./run_fep.sh h-NbBCII10 4 --all --status --verify-all
```

可先查看本目录的 `build_summary.csv` 和 `build_warnings.csv`。按 `endpoint` 定位到单个体系，核对 `initial_ions.csv`、`residue_map.csv`、`build_provenance.json` 与原始日志。复合物和游离态分别写入 [CD3-VHH](CD3-VHH/) 和 [VHH](VHH/)。

## 本批结果

**20/20 个体系完成建模，10 个复合物和 10 个游离 VHH 均通过独立文件核验。** 全批汇总中父本的两支显示 `SKIP`，它们在本次正式运行开始时先建好，随后通过完整校验并被复用。其余 18 支显示 `BUILT`。尚未最小化、运行 MD 或计算结合自由能。

[逐结构交接表](stage4_handoff.csv) · [程序汇总](build_summary.csv) · [原始警告](build_warnings.csv) · [短接触定位](contact_review.csv) · [离子复核](ion_review.csv)

- 本批由云端 CPU 运行 AmberTools 24.8 的 tleap。程序、加载文件和 SHA-256 见各体系的 `build_provenance.json`。使用 ff14SB、TIP3P、截角八面体水盒，缓冲距离为 14 Å。先补反离子再加 0.154 mol/L NaCl。两支均沿用已确认的 pH 7.35 组氨酸模板。
- 以 ParmEd 4.3.1 独立读取 `system.prmtop` 和 `system.inpcrd`，核对周期盒、原子数、二硫键、肽键、HIS 氢原子、末端、盐对及总电荷。第 3 步全部重原子刚性叠合后的最大偏差为 0.00000009 Å，最大净电荷残差为 1.8e-07 e。
- `file_check=PASS` 表示独立读取和数据一致性核验通过。`quality=REVIEW` 保留了 LEaP 警告和几何提醒。全部 20 个体系都含末端名称转换提示，另有下列实际几何或初始位置问题，建议在下一阶段对照检查。
- 所有设计的复合物溶质净电荷减去游离态溶质净电荷均为 −13 e。2 个子代与父本电荷不同，两支的变化量逐一一致。进行相应 FEP 前需明确净电荷变化的处理方案。

### 水盒与离子

| 体系 | 总原子数 | 水分子数 | 背景盐对 | 实际背景 NaCl 浓度（mol/L） | 最近周期镜像距离（Å） |
| --- | ---: | ---: | ---: | ---: | ---: |
| 复合物 | 74429–75904 | 23201–23689 | 77–78 | 0.153577–0.154806 | 39.312–39.574 |
| 游离态 | 24008–25680 | 7402–7961 | 25–27 | 0.151657–0.156378 | 32.781–34.123 |

背景盐按晶胞体积取整，不计额外用于中和的离子。最近周期镜像距离取溶质重原子与非零周期镜像之间的最短距离。最小离子–溶质距离为 3.5820 Å，最小离子–离子距离为 2.6282 Å。

### 复核重点

| 类别 | 涉及体系数 | 记录条数 |
| --- | ---: | ---: |
| 二硫键几何 | 10 | 20 |
| C–N 键长 | 11 | 13 |
| HIS 跨链短接触 | 6 | 6 |
| 保留零占有率原子 | 20 | 20 |

- 最短二硫键为 `p602_f035_rep0`（CD3-VHH）的 D93-D96，距离 1.5484 Å。最短的异常肽键见 `p602_f035_rep9`（CD3-VHH）的 H96–H97 C–N 1.0977 Å。原始几何保留。请在最小化前核查这些位置，最小化后复测。
- D89 环与 E38 重原子的最近距离为 2.6079–3.0347 Å。子代 `p602_f035_rep11`（E105H）的 H105 两支均为 HIE，溶质电荷相对父本均变化 +1 e。
- LEaP 报告 100 条近接触，其中 0 条位于 CD3–VHH 界面。最近的一处为 `p602`（CD3-VHH）的 D33.HG21 与 D60.HB2，相距 0.9836 Å。短接触表已将编号换回原始 PDB，H 表示氢，X 表示重原子。
- 每个体系保留 VHH 的 14 个零占有率侧链原子。位置为 H1、H65、H87、H112。独立核查确认这些坐标均传递到了正式体系，后续仍需检查局部构象。
- 未检出按当前阈值需要复核的界面离子或离子短接触。

### 各设计文件入口

点击电荷数值进入对应体系目录。电荷为补离子前的溶质电荷，单位为 e。Δq 为同支子代减父本。短二硫键阈值为 1.80 Å。

| 设计 | 突变 | 复合物 | 游离态 | Δq | 短二硫键数（复合 / 游离） | 界面 Na⁺ / Cl⁻ |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `p602` | 父本 | [-12](CD3-VHH/p602/parent/) | [+1](VHH/p602/parent/) | +0 | 2 / 0 | 0 / 0 |
| `p602_f015_rep11` | S30T、Y32F | [-12](CD3-VHH/p602/offspring/f015_rep11/) | [+1](VHH/p602/offspring/f015_rep11/) | +0 | 2 / 0 | 0 / 0 |
| `p602_f025_rep8` | S30N | [-12](CD3-VHH/p602/offspring/f025_rep8/) | [+1](VHH/p602/offspring/f025_rep8/) | +0 | 2 / 0 | 0 / 0 |
| `p602_f025_rep9` | S30N、S35A | [-12](CD3-VHH/p602/offspring/f025_rep9/) | [+1](VHH/p602/offspring/f025_rep9/) | +0 | 2 / 0 | 0 / 0 |
| `p602_f035_rep0` | S30T | [-12](CD3-VHH/p602/offspring/f035_rep0/) | [+1](VHH/p602/offspring/f035_rep0/) | +0 | 2 / 0 | 0 / 0 |
| `p602_f035_rep6` | T28N、T106L | [-12](CD3-VHH/p602/offspring/f035_rep6/) | [+1](VHH/p602/offspring/f035_rep6/) | +0 | 2 / 0 | 0 / 0 |
| `p602_f035_rep8` | F101Y、T106Q、A107S | [-12](CD3-VHH/p602/offspring/f035_rep8/) | [+1](VHH/p602/offspring/f035_rep8/) | +0 | 2 / 0 | 0 / 0 |
| `p602_f035_rep9` | S30T、F101Y、P104W | [-12](CD3-VHH/p602/offspring/f035_rep9/) | [+1](VHH/p602/offspring/f035_rep9/) | +0 | 2 / 0 | 0 / 0 |
| `p602_f035_rep10` | S30T、T106E | [-13](CD3-VHH/p602/offspring/f035_rep10/) | [+0](VHH/p602/offspring/f035_rep10/) | -1 | 2 / 0 | 0 / 0 |
| `p602_f035_rep11` | E105H | [-11](CD3-VHH/p602/offspring/f035_rep11/) | [+2](VHH/p602/offspring/f035_rep11/) | +1 | 2 / 0 | 0 / 0 |

`system.prmtop` 和 `system.inpcrd` 配对使用。`solvated.pdb` 用于查看，大体系中的 PDB 编号可能回绕。交接表和接触表内的路径相对于本目录。核查具体位点时使用 `residue_map.csv` 对照 PDB、LEaP 与 Amber 编号。
