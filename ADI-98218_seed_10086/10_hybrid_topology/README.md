# 第 10 步 · ADI-98218_seed_10086 混合拓扑

[比较清单](../transformation_manifest.csv) · [构建脚本](build_hybrid.py) · [参数](../../config/hybrid_config.toml) · [筛选与验收](../../hybrid_topology/)

13 条比较分别建立复合物和游离态拓扑，共 26 个任务。8 条比较改变电荷，全批预计确认 20 行补偿离子。

在仓库根目录预览 [S105H](../3_leap_pdb/HIS_RESULTS.md)。S56T 与 S105H 同时发生，H105 两支均为 HIE，Δq = 0。这个比较只跳过补偿离子表。H105 在复合物和游离态中的 Amber 残基号分别为 295 和 105。

```bash
./run_fep.sh ADI-98218_seed_10086 10 --comparison p246__to__p246_f025_rep11 --dry-run
```

## 依次确认侧链、普通离子、水和补偿离子

以下用 S27D、S56D 的双突变，Δq = −2 e，两支各选两个 Cl⁻。第 9 步通过后，用本支 A 端[所选版本](../../md_workflow/#可选续跑与末态确认)的全水轨迹排除稳定离子对，生成候选和确认表。

```bash
fw=ADI-98218_seed_10086
edge=p246__to__p246_f025_rep2
./run_fep.sh "$fw" 10 --comparison "$edge" --check-inputs
./run_fep.sh "$fw" 10 --comparison "$edge" --suggest-sidechains
```

在默认批次对照[候选](batches/sidechain_v1/sidechain_candidates.csv)填写[侧链确认表](batches/sidechain_v1/sidechain_review.csv)。按[侧链规则](../../hybrid_topology/#先确认侧链)选构象、写理由并确认。[旧版拓扑和确认表](../archive/p246/pre_sidechain_bb96f02/10_hybrid_topology/)仅供追溯。更换批次时第 10、11 步须使用相同 `--batch`。

```bash
./run_fep.sh "$fw" 10 --comparison "$edge" --check-sidechains --verify-all
./run_fep.sh "$fw" 10 --comparison "$edge" --suggest-solvent-ions
```

按[普通离子规则](../../hybrid_topology/#普通离子复核)核对 `solvent_ion_candidates.csv`，手填 `solvent_ion_review.csv`。每支均需确认，包括净电荷不变的转换和 `CLEAR` 行。

```bash
./run_fep.sh "$fw" 10 --comparison "$edge" --check-solvent-ions --verify-all
./run_fep.sh "$fw" 10 --comparison "$edge" --suggest
```

在本批次的 `after_ions/` 中检查 `water_candidates.csv`，在 `water_review.csv` 确认每条记录，包括 `CLEAR`。只编辑 `manual_action`、`manual_site`、`confirmed` 和 `note`。受保护水需写理由。详见[移水规则](../../hybrid_topology/#再确认水分子)。

变电荷时另对照 `ion_candidates.csv` 编辑同一子目录的 `ion_review.csv`。K 列留空接受建议，改选填本支合格候选的 `atom`。L 列确认填 `YES`，M 列记理由。第 4 步同名表只记录初始位置。

```bash
./run_fep.sh "$fw" 10 --comparison "$edge" --check-review
```

验表通过后，将 `--check-review` 换为 `--run` 才构建。检查 `hybrid_build_summary*.csv`、`sidechain_selection.json`、`solvent_ion_relocation.json`、`water_relocation.json`、`coions.json` 和 `validation/`，再进入[第 11 步](../11_window_eq_prod/)。
