# 第 4 步 · ADI-98218_seed_10086 显式溶剂建模

[逐体系核验](stage4_handoff.csv) · [汇总](build_summary.csv) · [警告](build_warnings.csv) · [短接触](contact_review.csv) · [初始离子](ion_review.csv)

[建模脚本](run_leap_build.py)沿用第 3 步的 HIS、二硫键和 NME，用 ff14SB、TIP3P 和 14 Å 缓冲的截角八面体水盒，先中和再添加 0.154 mol/L NaCl。[共享参数](../../config/simulation_config.toml) · [建模与检查原理](../../leap_build/)

## 在仓库根目录复查

```bash
./run_fep.sh ADI-98218_seed_10086 4 --all --dry-run
./run_fep.sh ADI-98218_seed_10086 4 --all --status --verify-all
```

以上只预览或验文件。首次建模用 `./run_fep.sh ADI-98218_seed_10086 4 --all --run`。已核验的端点会显示 `SKIP`。后续计算使用 `system.prmtop` 和 `system.inpcrd`。

## 最小化前后对照

本批由 AmberTools 24.8 的 tleap 建模，28 个体系均通过文件核验。`REVIEW` 的几何提醒需在[第 6 步](../../md_workflow/)复查。

- `p246_f025_rep2` 的 D93–D96 仅 1.5887 Å。`p246_f025_rep1` 的 H106–H107 肽键为 1.1373 Å。
- LEaP 报告 128 处近接触，14 处位于界面。复核 CD3 的 D89 与 E38，并追踪父代复合物中靠近界面的 Na⁺（原子 4726）。
- 8 个子代改变电荷。`p246_f025_rep11` 的 S56T 和 S105H 合计 Δq = 0。

`ion_review.csv` 记录初始离子位置。[第 10 步补偿离子](../10_hybrid_topology/)须根据各支 NPT 轨迹另行确认。

## 各设计文件入口

点击电荷值进入体系目录。电荷为中和前的溶质电荷，Δq 为同支子代减父代。短键统计 Sγ–Sγ 小于 1.80 Å 的配对。

| 设计 | 复合物 (e) | 游离态 (e) | Δq (e) | 短键数（复合物 / 游离态） |
|---|---:|---:|---:|---:|
| p246 | [-13](CD3-VHH/p246/parent/) | [0](VHH/p246/parent/) | 0 | 3 / 0 |
| p246_f015_rep3 | [-13](CD3-VHH/p246/offspring/f015_rep3/) | [0](VHH/p246/offspring/f015_rep3/) | 0 | 2 / 0 |
| p246_f015_rep11 | [-13](CD3-VHH/p246/offspring/f015_rep11/) | [0](VHH/p246/offspring/f015_rep11/) | 0 | 2 / 0 |
| p246_f025_rep1 | [-12](CD3-VHH/p246/offspring/f025_rep1/) | [1](VHH/p246/offspring/f025_rep1/) | +1 | 2 / 0 |
| p246_f025_rep2 | [-15](CD3-VHH/p246/offspring/f025_rep2/) | [-2](VHH/p246/offspring/f025_rep2/) | -2 | 2 / 0 |
| p246_f025_rep5 | [-13](CD3-VHH/p246/offspring/f025_rep5/) | [0](VHH/p246/offspring/f025_rep5/) | 0 | 2 / 0 |
| p246_f025_rep7 | [-15](CD3-VHH/p246/offspring/f025_rep7/) | [-2](VHH/p246/offspring/f025_rep7/) | -2 | 2 / 0 |
| p246_f025_rep8 | [-14](CD3-VHH/p246/offspring/f025_rep8/) | [-1](VHH/p246/offspring/f025_rep8/) | -1 | 2 / 0 |
| p246_f025_rep11 | [-13](CD3-VHH/p246/offspring/f025_rep11/) | [0](VHH/p246/offspring/f025_rep11/) | 0 | 1 / 0 |
| p246_f035_rep5 | [-14](CD3-VHH/p246/offspring/f035_rep5/) | [-1](VHH/p246/offspring/f035_rep5/) | -1 | 2 / 0 |
| p246_f035_rep8 | [-14](CD3-VHH/p246/offspring/f035_rep8/) | [-1](VHH/p246/offspring/f035_rep8/) | -1 | 2 / 0 |
| p246_f035_rep9 | [-13](CD3-VHH/p246/offspring/f035_rep9/) | [0](VHH/p246/offspring/f035_rep9/) | 0 | 3 / 0 |
| p246_f035_rep10 | [-14](CD3-VHH/p246/offspring/f035_rep10/) | [-1](VHH/p246/offspring/f035_rep10/) | -1 | 2 / 0 |
| p246_f035_rep11 | [-14](CD3-VHH/p246/offspring/f035_rep11/) | [-1](VHH/p246/offspring/f035_rep11/) | -1 | 2 / 0 |
