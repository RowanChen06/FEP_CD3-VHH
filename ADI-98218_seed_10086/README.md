# ADI-98218_seed_10086

[项目首页](../README.md) · [设计清单](design_manifest.csv) · [筛选记录](1_ecto_CIF/sequence_selection.csv) · [比较清单](transformation_manifest.csv) · [脚本索引](SCRIPTS.md)

父代 [p246](0_initial_CIF/p246/parent/) 来自 P12 / `seed_44_rep0`，H 链 118 个残基。36 个子代中保留 22 个，其中 9 个与父代同序列。去重后有 **13 条父子比较**。

## 构建前进度

截至 [d39cb05](https://github.com/RowanChen06/FEP_CD3-VHH/commit/d39cb05af14d902470623cb514d61443d5750642)，**3/13 条父子比较具备两支的第 9 步末态，当前批次可直接构建的比较为 0/13**。父代的两支各计算一次，供所有转换复用。下表按最后完成的阶段或待处理事项排列，点击状态查看原始记录。

- **第 0–6 步**　28 个体系均完成两轮最小化和检查。8 个直接通过，4 个经人工批准，16 个仍需在[第 6 步确认表](6_min_check/min2/min_review.csv)复核。待复核项均有 RMS 提示，表中另标其他原因。
- **第 7–9 步**　12 个体系已升温，其中 4 个待做 NPT。另 8 个已完成三段 NPT 并通过末态检查。3 份追加报告属于同一批体系，按[有效选择记录](9_endpoint_check/endpoint_selection.csv)取末态。
- **第 10 步**　[侧链确认表](10_hybrid_topology/batches/sidechain_v1/sidechain_review.csv)共 6 行，全部待处理。表中的编号是[建议构象](10_hybrid_topology/batches/sidechain_v1/sidechain_candidates.csv)。先确认侧链，再检查水和补偿离子，通过验表后才能构建。

子代名称省略 `p246_` 前缀。突变用 H 链编号，[Δq](4_build/stage4_handoff.csv) 为子代减父代的溶质电荷差。第 1 步的两支结构见[复合物](1_ecto_CIF/CD3-VHH/p246/)和[游离态](1_ecto_CIF/VHH/p246/)。

| 设计 | H 链突变 | Δq (e) | CD3–VHH 复合物 | 游离 VHH | 第 10 步侧链（复合物 / 游离态） |
|---|---|---:|---|---|---|
| [p246](0_initial_CIF/p246/parent/) | 父代 | — | [9 通过 · ext01_2ns](9_endpoint_check/CD3-VHH/p246/parent/extensions/ext01_2ns/endpoint_check.csv) | [9 通过 · npt3](9_endpoint_check/VHH/p246/parent/endpoint_check.csv) | 共用父代 |
| [f015_rep3](0_initial_CIF/p246/offspring/f015_rep3/) | S27N S28N | 0 | [9 通过 · npt3](9_endpoint_check/CD3-VHH/p246/offspring/f015_rep3/endpoint_check.csv) | [9 通过 · npt3](9_endpoint_check/VHH/p246/offspring/f015_rep3/endpoint_check.csv) | 待确认 C001 / C000 |
| [f025_rep11](0_initial_CIF/p246/offspring/f025_rep11/) | S56T S105H | 0 | [9 通过 · npt3](9_endpoint_check/CD3-VHH/p246/offspring/f025_rep11/endpoint_check.csv) | [9 通过 · npt3](9_endpoint_check/VHH/p246/offspring/f025_rep11/endpoint_check.csv) | 待确认 C005 / **无合格构象** |
| [f035_rep8](0_initial_CIF/p246/offspring/f035_rep8/) | S27D S28T | -1 | [9 通过 · ext02_2ns](9_endpoint_check/CD3-VHH/p246/offspring/f035_rep8/extensions/ext02_2ns/endpoint_check.csv) | [9 通过 · npt3](9_endpoint_check/VHH/p246/offspring/f035_rep8/endpoint_check.csv) | 待确认 C000 / C016 |
| [f025_rep1](0_initial_CIF/p246/offspring/f025_rep1/) | I51V D58N | +1 | [7 完成 → 8](7_heating/CD3-VHH/p246/offspring/f025_rep1/heat.complete.json) | [6 待复核](6_min_check/min2/VHH/p246/offspring/f025_rep1/check_summary.json) | 等两支通过第 9 步 |
| [f025_rep8](0_initial_CIF/p246/offspring/f025_rep8/) | S27T S28D T102S S105N | -1 | [7 完成 → 8](7_heating/CD3-VHH/p246/offspring/f025_rep8/heat.complete.json) | [6 待复核 + GMAX](6_min_check/min2/VHH/p246/offspring/f025_rep8/check_summary.json) | 等两支通过第 9 步 |
| [f035_rep9](0_initial_CIF/p246/offspring/f035_rep9/) | S27D D31S | 0 | [6 待复核](6_min_check/min2/CD3-VHH/p246/offspring/f035_rep9/check_summary.json) | [7 完成 → 8](7_heating/VHH/p246/offspring/f035_rep9/heat.complete.json) | 等两支通过第 9 步 |
| [f035_rep11](0_initial_CIF/p246/offspring/f035_rep11/) | S27D D31S A103S S105D | -1 | [7 完成 → 8](7_heating/CD3-VHH/p246/offspring/f035_rep11/heat.complete.json) | [6 待复核 + GMAX](6_min_check/min2/VHH/p246/offspring/f035_rep11/check_summary.json) | 等两支通过第 9 步 |
| [f015_rep11](0_initial_CIF/p246/offspring/f015_rep11/) | S27T | 0 | [6 待复核 + GMAX](6_min_check/min2/CD3-VHH/p246/offspring/f015_rep11/check_summary.json) | [6 待复核](6_min_check/min2/VHH/p246/offspring/f015_rep11/check_summary.json) | 等两支通过第 9 步 |
| [f025_rep2](0_initial_CIF/p246/offspring/f025_rep2/) | S27D S56D | -2 | [6 待复核](6_min_check/min2/CD3-VHH/p246/offspring/f025_rep2/check_summary.json) | [6 待复核](6_min_check/min2/VHH/p246/offspring/f025_rep2/check_summary.json) | 等两支通过第 9 步 |
| [f025_rep5](0_initial_CIF/p246/offspring/f025_rep5/) | S30D D31S | 0 | [6 待复核 + GMAX + 二硫键](6_min_check/min2/CD3-VHH/p246/offspring/f025_rep5/check_summary.json) | [6 待复核](6_min_check/min2/VHH/p246/offspring/f025_rep5/check_summary.json) | 等两支通过第 9 步 |
| [f025_rep7](0_initial_CIF/p246/offspring/f025_rep7/) | S27D S105D | -2 | [6 待复核 + GMAX](6_min_check/min2/CD3-VHH/p246/offspring/f025_rep7/check_summary.json) | [6 待复核](6_min_check/min2/VHH/p246/offspring/f025_rep7/check_summary.json) | 等两支通过第 9 步 |
| [f035_rep5](0_initial_CIF/p246/offspring/f035_rep5/) | S27N S105D | -1 | [6 待复核 + GMAX](6_min_check/min2/CD3-VHH/p246/offspring/f035_rep5/check_summary.json) | [6 待复核 + GMAX](6_min_check/min2/VHH/p246/offspring/f035_rep5/check_summary.json) | 等两支通过第 9 步 |
| [f035_rep10](0_initial_CIF/p246/offspring/f035_rep10/) | S27N T52D G54A S56W Y99L T102N | -1 | [6 待复核 + 界面离子](6_min_check/min2/CD3-VHH/p246/offspring/f035_rep10/check_summary.json) | [6 待复核](6_min_check/min2/VHH/p246/offspring/f035_rep10/check_summary.json) | 等两支通过第 9 步 |

### 需要单独判断

- `f025_rep5` 复合物的 [D93–D96 二硫键](6_min_check/min2/CD3-VHH/p246/offspring/f025_rep5/link_geometry.csv)在 min2 后 S–S 距离 2.0273 Å，χ3 为 −120.215°，触发扭转角提示。
- `f035_rep10` 复合物的 [Na⁺ #4768](6_min_check/min2/CD3-VHH/p246/offspring/f035_rep10/interface_ions.csv)进入界面，距 CD3 E 链 69 位和 VHH H 链 61 位的 OD1 分别为 2.2561 和 2.2771 Å。
- `f025_rep11` 游离态的 69 个候选全部为 `BLOCK`。先复核 56/52 和 105/1 附近的冲突，解决 `NO_VALID_SET` 后再重新验表。保留候选和诊断记录，不选被阻断的构象。

## 检查与运行

以下命令在仓库根目录执行，只查看已有记录和计划。正式运行按[操作说明](SCRIPTS.md)选择设计和体系。

```bash
fw=ADI-98218_seed_10086
./run_fep.sh "$fw" 4 --all --status --verify-all
./run_fep.sh "$fw" 6 --all --status --verify-all
./run_fep.sh "$fw" 10 --comparison p246__to__p246_f025_rep11 --dry-run
```

| 阶段 | 在哪里检查 |
|---|---|
| [0 原件](0_initial_CIF/structure_sources.csv) · [1 选序列](1_ecto_CIF/prepare_ecto.py) | 在同一父代内按 H 链去重，父代优先，再按 `ftag` 和数字 `rep` 取首个保留子代。父代 CIF 可查[复合物](1_ecto_CIF/CD3-VHH/p246/parent/structure.cif)和[游离态](1_ecto_CIF/VHH/p246/parent/structure.cif)。 |
| [2 二硫键](2_pdb/) · [3 HIS](3_leap_pdb/) | 查看[二硫键决定](2_pdb/disulfide_review.csv)、[HIS 决定](3_leap_pdb/his_review.csv)和[S105H 依据](3_leap_pdb/HIS_RESULTS.md)。 |
| [4 建模](4_build/) · [5–9 端点准备](../md_workflow/) | 从[建模警告](4_build/build_warnings.csv)追踪最小化后的几何，升温和 NPT 后查看[第 9 步](9_endpoint_check/)的 `endpoint_check.csv`。 |
| [10 混合拓扑](10_hybrid_topology/) · [11 FEP 窗口](11_window_eq_prod/) | 用 `comparison_id` 选择 A → B，两支独立验证和采样。 |
| [12 分析](12_free_energy_analysis/) · [13 汇总](13_results_summary/) | 预留给各支自由能、ΔΔG 和不确定度。 |

第 1–9 步按 `<阶段>/<体系>/<endpoint_subdir>` 复用端点，第 6 步另分 `min2/`。第 10、11 步使用同名 `batches/<批次>/`，按比较清单中的 `relative_dir` 区分转换。设计名的 `rep` 是 RFD4 编号，不能作为 FEP 独立重复。

## 历史记录

- [旧三轮最小化及其校验清单](https://github.com/RowanChen06/FEP_CD3-VHH/tree/d39cb05af14d902470623cb514d61443d5750642/ADI-98218_seed_10086/archive/p246/three_rounds_5bc5b2a/)保存在固定版本。现行方案以 `min2.rst7` 为终点。仅将前两轮的[回归测试样本](../tests/fixtures/p246_minimization/)留在测试目录。
- [f035_rep8 旧版混合拓扑](archive/p246/pre_sidechain_bb96f02/10_hybrid_topology/)来自 [bb96f02](https://github.com/RowanChen06/FEP_CD3-VHH/commit/bb96f0266aee673fd842b40df173da2fec541bc2)。两支均为 `REVIEW / COION`，未做数值验证。旧表和拓扑按当时的路径一起保存，仅供追溯，不能代替现批次的确认或输入。

上游记录 · [父代](https://github.com/RowanChen06/rfd4-CD3-VHH/blob/9b10d7aba4052eac8589577569c7fe4e6f0abd83/6_refine_eval_p6000/P12/ADI-98218_seed_10086/seed_44_rep0/parents.tsv) · [全部子代](https://github.com/RowanChen06/rfd4-CD3-VHH/blob/9b10d7aba4052eac8589577569c7fe4e6f0abd83/6_refine_eval_p6000/P12/ADI-98218_seed_10086/seed_44_rep0/reports/offspring_vs_parent.csv) · [保留子代](https://github.com/RowanChen06/rfd4-CD3-VHH/blob/9b10d7aba4052eac8589577569c7fe4e6f0abd83/6_refine_eval_p6000/P12/ADI-98218_seed_10086/seed_44_rep0/reports/refined_keepers.tsv)
