# 第 10 步 · h-NbBCII10 混合拓扑

[比较清单](../transformation_manifest.csv) · [构建脚本](build_hybrid.py) · [参数](../../config/hybrid_config.toml) · [筛选与验收](../../hybrid_topology/)

9 条比较分别建立复合物和游离态拓扑，共 18 个任务。2 条比较改变电荷，全批预计确认 4 行补偿离子。

在仓库根目录预览 [E105H](../3_leap_pdb/HIS_RESULTS.md)。E105H 的两支都取 HIE。GLU⁻ → HIE 使溶质电荷增加 1 e，复合物和游离态各自去耦一个 Na⁺。H105 在复合物和游离态中的 Amber 残基号分别为 295 和 105。

```bash
./run_fep.sh h-NbBCII10 10 --comparison p602__to__p602_f035_rep11 --dry-run
```

## 依次确认侧链、普通离子、水和补偿离子

两支溶剂盒独立。E105H 的 Na⁺ 按各自 A 端原子编号选择。第 9 步通过后，用本支 A 端[所选版本](../../md_workflow/#可选续跑与末态确认)的全水轨迹排除稳定离子对，生成候选和确认表。

```bash
fw=h-NbBCII10
edge=p602__to__p602_f035_rep11
./run_fep.sh "$fw" 10 --comparison "$edge" --check-inputs
./run_fep.sh "$fw" 10 --comparison "$edge" --suggest-sidechains
```

在 `batches/sidechain_v1/` 对照 `sidechain_candidates.csv` 填 `sidechain_review.csv`。按[侧链规则](../../hybrid_topology/#先确认侧链)选构象、写理由并确认。各批次独立确认。更换批次时第 10、11 步须使用相同 `--batch`。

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
