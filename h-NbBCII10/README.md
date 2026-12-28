# h-NbBCII10

[项目首页](../README.md) · [设计清单](design_manifest.csv) · [筛选记录](1_ecto_CIF/sequence_selection.csv) · [比较清单](transformation_manifest.csv) · [脚本索引](SCRIPTS.md)

父代 [p602](0_initial_CIF/p602/parent/) 来自 P123 / `seed_45_rep4`，H 链 119 个残基。36 个子代中保留 33 个，其中 22 个与父代同序列，另有 2 个与其他保留子代同序列。去重后有 **9 条父子比较**。`p602_f035_rep1` 复用 `p602_f035_rep0`，`p602_f035_rep3` 复用 `p602_f025_rep8`。

## 从 p602 出发

点击子代查看原始结构。突变按 H 链从 1 开始编号。Δq 为[第 4 步](4_build/stage4_handoff.csv)的溶质电荷差（子代减父代），两支一致。非零时第 10 步要分别确认补偿离子。第 10、11 步目录已预留。

| 子代 | H 链突变 | Δq (e) | 第 1 步 CIF | 比较目录 |
|---|---|---:|---|---|
| [p602_f015_rep11](0_initial_CIF/p602/offspring/f015_rep11/) | S30T Y32F | 0 | [复合物](1_ecto_CIF/CD3-VHH/p602/offspring/f015_rep11/structure.cif) · [游离态](1_ecto_CIF/VHH/p602/offspring/f015_rep11/structure.cif) | [10](10_hybrid_topology/parent_vs_offspring/p602/p602__to__p602_f015_rep11/) · [11](11_window_eq_prod/parent_vs_offspring/p602/p602__to__p602_f015_rep11/) |
| [p602_f025_rep8](0_initial_CIF/p602/offspring/f025_rep8/) | S30N | 0 | [复合物](1_ecto_CIF/CD3-VHH/p602/offspring/f025_rep8/structure.cif) · [游离态](1_ecto_CIF/VHH/p602/offspring/f025_rep8/structure.cif) | [10](10_hybrid_topology/parent_vs_offspring/p602/p602__to__p602_f025_rep8/) · [11](11_window_eq_prod/parent_vs_offspring/p602/p602__to__p602_f025_rep8/) |
| [p602_f025_rep9](0_initial_CIF/p602/offspring/f025_rep9/) | S30N S35A | 0 | [复合物](1_ecto_CIF/CD3-VHH/p602/offspring/f025_rep9/structure.cif) · [游离态](1_ecto_CIF/VHH/p602/offspring/f025_rep9/structure.cif) | [10](10_hybrid_topology/parent_vs_offspring/p602/p602__to__p602_f025_rep9/) · [11](11_window_eq_prod/parent_vs_offspring/p602/p602__to__p602_f025_rep9/) |
| [p602_f035_rep0](0_initial_CIF/p602/offspring/f035_rep0/) | S30T | 0 | [复合物](1_ecto_CIF/CD3-VHH/p602/offspring/f035_rep0/structure.cif) · [游离态](1_ecto_CIF/VHH/p602/offspring/f035_rep0/structure.cif) | [10](10_hybrid_topology/parent_vs_offspring/p602/p602__to__p602_f035_rep0/) · [11](11_window_eq_prod/parent_vs_offspring/p602/p602__to__p602_f035_rep0/) |
| [p602_f035_rep6](0_initial_CIF/p602/offspring/f035_rep6/) | T28N T106L | 0 | [复合物](1_ecto_CIF/CD3-VHH/p602/offspring/f035_rep6/structure.cif) · [游离态](1_ecto_CIF/VHH/p602/offspring/f035_rep6/structure.cif) | [10](10_hybrid_topology/parent_vs_offspring/p602/p602__to__p602_f035_rep6/) · [11](11_window_eq_prod/parent_vs_offspring/p602/p602__to__p602_f035_rep6/) |
| [p602_f035_rep8](0_initial_CIF/p602/offspring/f035_rep8/) | F101Y T106Q A107S | 0 | [复合物](1_ecto_CIF/CD3-VHH/p602/offspring/f035_rep8/structure.cif) · [游离态](1_ecto_CIF/VHH/p602/offspring/f035_rep8/structure.cif) | [10](10_hybrid_topology/parent_vs_offspring/p602/p602__to__p602_f035_rep8/) · [11](11_window_eq_prod/parent_vs_offspring/p602/p602__to__p602_f035_rep8/) |
| [p602_f035_rep9](0_initial_CIF/p602/offspring/f035_rep9/) | S30T F101Y P104W | 0 | [复合物](1_ecto_CIF/CD3-VHH/p602/offspring/f035_rep9/structure.cif) · [游离态](1_ecto_CIF/VHH/p602/offspring/f035_rep9/structure.cif) | [10](10_hybrid_topology/parent_vs_offspring/p602/p602__to__p602_f035_rep9/) · [11](11_window_eq_prod/parent_vs_offspring/p602/p602__to__p602_f035_rep9/) |
| [p602_f035_rep10](0_initial_CIF/p602/offspring/f035_rep10/) | S30T T106E | -1 | [复合物](1_ecto_CIF/CD3-VHH/p602/offspring/f035_rep10/structure.cif) · [游离态](1_ecto_CIF/VHH/p602/offspring/f035_rep10/structure.cif) | [10](10_hybrid_topology/parent_vs_offspring/p602/p602__to__p602_f035_rep10/) · [11](11_window_eq_prod/parent_vs_offspring/p602/p602__to__p602_f035_rep10/) |
| [p602_f035_rep11](0_initial_CIF/p602/offspring/f035_rep11/) | E105H | +1 | [复合物](1_ecto_CIF/CD3-VHH/p602/offspring/f035_rep11/structure.cif) · [游离态](1_ecto_CIF/VHH/p602/offspring/f035_rep11/structure.cif) | [10](10_hybrid_topology/parent_vs_offspring/p602/p602__to__p602_f035_rep11/) · [11](11_window_eq_prod/parent_vs_offspring/p602/p602__to__p602_f035_rep11/) |

## 检查与运行

第 0–4 步已完成，共 10 个设计、20 个体系。以下命令在仓库根目录运行，只检查已有建模结果和后续计划。

```bash
fw=h-NbBCII10
./run_fep.sh "$fw" 4 --all --status --verify-all
./run_fep.sh "$fw" 5 --design p602 --dry-run
./run_fep.sh "$fw" 10 --comparison p602__to__p602_f035_rep11 --dry-run
./run_fep.sh "$fw" 11 --comparison p602__to__p602_f035_rep11 --dry-run
```

| 阶段 | 在哪里检查 |
|---|---|
| [0 原件](0_initial_CIF/structure_sources.csv) · [1 选序列](1_ecto_CIF/prepare_ecto.py) | 在同一父代内按 H 链去重，父代优先，再按 `ftag` 和数字 `rep` 取首个保留子代。父代 CIF 可查[复合物](1_ecto_CIF/CD3-VHH/p602/parent/structure.cif)和[游离态](1_ecto_CIF/VHH/p602/parent/structure.cif)。 |
| [2 二硫键](2_pdb/) · [3 HIS](3_leap_pdb/) | 查看[二硫键决定](2_pdb/disulfide_review.csv)、[HIS 决定](3_leap_pdb/his_review.csv)和[E105H 依据](3_leap_pdb/HIS_RESULTS.md)。 |
| [4 建模](4_build/) · [5–9 端点准备](../md_workflow/) | 从[建模警告](4_build/build_warnings.csv)追踪最小化后的几何，升温和 NPT 后查看[第 9 步](9_endpoint_check/)的 `endpoint_check.csv`。 |
| [10 混合拓扑](10_hybrid_topology/) · [11 FEP 窗口](11_window_eq_prod/) | 用 `comparison_id` 选择 A → B，两支独立验证和采样。 |
| [12 分析](12_free_energy_analysis/) · [13 汇总](13_results_summary/) | 预留给各支自由能、ΔΔG 和不确定度。 |

第 1–9 步按 `<阶段>/<体系>/<endpoint_subdir>` 复用端点。第 10 步起按 `relative_dir` 区分父代间、父子间和子代间比较。设计名里的 `rep` 来自 RFD4，与 FEP 的独立重复分开计数。

上游记录 · [父代](https://github.com/RowanChen06/rfd4-CD3-VHH/blob/9b10d7aba4052eac8589577569c7fe4e6f0abd83/6_refine_eval_p6000/P123/h-NbBCII10/seed_45_rep4/parents.tsv) · [全部子代](https://github.com/RowanChen06/rfd4-CD3-VHH/blob/9b10d7aba4052eac8589577569c7fe4e6f0abd83/6_refine_eval_p6000/P123/h-NbBCII10/seed_45_rep4/reports/offspring_vs_parent.csv) · [保留子代](https://github.com/RowanChen06/rfd4-CD3-VHH/blob/9b10d7aba4052eac8589577569c7fe4e6f0abd83/6_refine_eval_p6000/P123/h-NbBCII10/seed_45_rep4/reports/refined_keepers.tsv)
