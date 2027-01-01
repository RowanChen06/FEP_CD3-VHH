# 第 10 步 · Amber 混合拓扑

对同一条 A → B 转换，分别构建复合物和游离 VHH。λ=0 对应 A，λ=1 对应 B。每支沿用自己的 A 端周期盒、溶剂和离子，将 B 的突变残基按局部骨架对齐到 A。第 10 步生成拓扑和检查记录，第 11 步才调用 PMEMD 验收并采样。

[ADI 示例](../ADI-98218_seed_10086/10_hybrid_topology/) · [h-NbBCII10 示例](../h-NbBCII10/10_hybrid_topology/) · [参数](../config/hybrid_config.toml) · [第 9 步交接](../md_workflow/)

## 从一条比较开始

在仓库根目录预览。`--dry-run` 使用第 4 步映射与摘要，`--check-inputs` 要求 A、B 的第 9 步报告通过且与当前末态一致。`WAITING` 表示缺少上游报告。续跑过的端点须先完成[第 9 步选版](../md_workflow/#可选续跑与末态确认)。按各自确认的版本加载 A、B 的重启和检查报告。

```bash
fw=h-NbBCII10                      # 示例，目录名见 ./run_fep.sh --list-frameworks
edge=p602__to__p602_f035_rep11     # 取该目录 transformation_manifest.csv 中的 comparison_id
./run_fep.sh "$fw" 10 --comparison "$edge" --dry-run
./run_fep.sh "$fw" 10 --comparison "$edge" --check-inputs
```

默认检查两支。可用 `--system VHH` 选一支，或将 `--comparison "$edge"` 换成 `--all` 选整个框架。CPU 并发按 A 端分组，见 [server.env](../environment/server.env) 的 `FEP_HYBRID_JOBS`。

## 先确认体相离子

Δq 是 B 减 A 的溶质电荷。Δq = 0 时直接构建。每增加 1 e，同步去耦一个 Na⁺，每减少 1 e，去耦一个 Cl⁻，使两个有效物理端点均电中性。E105H 两支各选一个 Na⁺，编号分别来自各自的 A 端。

```bash
./run_fep.sh "$fw" 10 --comparison "$edge" --suggest
```

[筛选程序](ion_pairs.py)读取本支 A 端所选版本的全水轨迹（`npt3.nc` 或对应的 `extNN.nc`）。所选单段不足尾窗长度时停止，不拼接其他版本。切换末态后须重新核对离子建议。

| 检查 | 处理 |
|---|---|
| 轨迹覆盖 | 取最后 1000 ps，当前每 5 ps 一帧，共 200 帧。至少 20 帧并覆盖连续接触判据，数据不足时停止 |
| 稳定离子对 | 周期最短距离 ≤ 3.5 Å 记一次接触。同一对 Na⁺–Cl⁻ 的接触占比 ≥ 30% 或连续观测跨度 ≥ 50 ps，排除二者。不同伙伴分开统计 |
| 末态距离 | 在 A 末态和 B 投影中，距溶质重原子至少 12 Å、距突变位点至少 20 Å。多个补偿离子之间至少 12 Å |

在框架的 `10_hybrid_topology/` 中对照 `ion_candidates.csv`，只编辑 `ion_review.csv` 的 K–M 列。每个比较、转换段、体系及离子序号 `slot` 各占一行。

- **K · `manual_atom`** 留空接受 J 列建议。改选时填同一任务的 `atom`，即 A 端 `system.prmtop` 从 1 开始的原子号。`exclusion` 必须为空，组合不能重复或互列在 `incompatible`。
- **L · `confirmed`** 确认后填 `YES`。`NO_VALID_SET` 表示缺少合格组合，需查排除原因。
- **M · `note`** 记录改选理由。主表的距离描述原建议，手动改选后的距离查候选明细。

```bash
./run_fep.sh "$fw" 10 --comparison "$edge" --check-review
```

`--suggest` 和 `--check-review` 可加 `--verify-all` 重扫轨迹。证据变化时，先备份两表，清空受影响行的手选编号和备注，将确认状态改回 `PENDING`，再生成建议。相同依据会复用已有决定。

## 构建与验收

输入与确认通过后，执行 `./run_fep.sh "$fw" 10 --comparison "$edge" --run`。用 `--status` 复查已有结果。发生参数或文件冲突时保留原结果，先检查 `build_manifest.json`。

1. [构建程序](assembly.py)核对两支突变和电荷变化，保留未变区域、二硫键、HIS 与封端。`timask1/2` 标识两端变化区，`scmask1/2` 标识未配对原子。补偿离子加入 A 端的 `timask1` 和 `scmask1`。
2. 回读 `hybrid.prmtop` 和 `hybrid.rst7`，核对物理端点投影、电荷、成键、排除表及 1–4 相互作用。查看 `validation/endpoint_validation.csv` 和 `validation/cross_endpoint_14.json`。可选单点检查默认关闭，PMEMD 数值验证在[第 11 步](../window_sampling/)执行。
3. 查看 `hybrid_build_summary*.csv` 的 `quality` 和 `review_codes`。`REVIEW` 保留产物并返回非零状态。`COION` 查 `coions.json`，`MULTI_SITE` 评估是否拆分，`GRAFT_BOND` 和 `SOFTCORE_CONTACT` 查 `validation/geometry_review.csv`。`masks.json` 与 `atom_mapping.csv` 可定位具体原子。

## 添加比较

在本框架 `transformation_manifest.csv` 中登记父代间、父子间或子代间的 `comparison_id`、`endpoint_a`、`endpoint_b` 和 `relative_dir`。直接转换时 `transformation_id`、`step_from`、`step_to` 留空。拆分时每段一行，填齐这三列并保持总起止点和比较目录一致。中间态也需有独立端点和第 9 步报告。

输出按 `10_hybrid_topology/<relative_dir>/<system>/` 保存。显式分段时再进入 `<transformation_id>/`。
