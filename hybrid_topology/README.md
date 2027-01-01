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

## 先确认侧链

新表在本框架的 `10_hybrid_topology/batches/sidechain_v1/`。换方案时为第 10、11 步指定相同的 `--batch 新名称`。此前未确认侧链的拓扑和批准记录只供追溯。第 11 步只读取对应批次的结果。

1. 执行 `./run_fep.sh "$fw" 10 --comparison "$edge" --suggest-sidechains`。对照只读的 `sidechain_candidates.csv`，在 `sidechain_review.csv` 每支、每段各确认一行。
2. 接受建议则留空 `manual_candidate`，改选则填同一行对应的候选编号，如 `C001`。改选、微调、联动邻居或残余 `REVIEW` 须填 `note`。核实后填 `confirmed=YES`。`BLOCK` 和 `NO_VALID_SET` 不放行。
3. 用 `./run_fep.sh "$fw" 10 --comparison "$edge" --check-sidechains --verify-all` 重算候选并验表。全部通过后才可生成普通离子建议。

每支按 B 端所选 NPT 的末 1000 ps 等距取 200 帧，必须保留该段全水轨迹。按各突变位点局部重原子 RMSD 的最大值聚类，半径 0.70 Å，最多 4 个簇。`frame=0` 是原重启，其余为该段从 1 起的帧号，`support` 为簇帧数。多位点来自同一帧。`torsions_deg` 按 Amber 残基编号列出投影后可定义的 χ1、χ2（度），便于对照候选。优先无冲突原投影，再看实测代表帧。仍无通过项才按固定顺序试同一 χ1 区内的 ±10/20/30° 及最多 3 个直接碰撞的共享邻居，邻居不加入炼金掩码。建议不按亲和力或界面接触数排序。

A 和投影 B 分别检查周期短接触、连接键和手性，排除拓扑排除对。单对 LJ 排斥达到 5 kcal/mol 提示复核，达到 10 kcal/mol、重原子距离小于 2 Å 或含氢原子对小于 1.2 Å 阻断。阈值是项目试验值，`hits` 列给出触发项，`max_lj_kcal` 只统计触发项。

## 普通离子复核

所有支路都要检查 A 盒的 Na⁺ 和 Cl⁻，包括 Δq = 0。两支共用同一套配置，分别按本支的 A 端编号和所选末态判断。保留旧侧链表。输入摘要匹配时可沿用已确认构象。

```bash
./run_fep.sh "$fw" 10 --comparison "$edge" --suggest-solvent-ions
```

对照批次根目录 `solvent_ion_candidates.csv` 中的逐原子接触、轨迹统计和体相候选，只编辑 `solvent_ion_review.csv` 的 `manual_action`、`manual_site`、`confirmed`、`note`。每行均从 `PENDING` 开始。

| 结果 | 处理 |
|---|---|
| `CLEAR` | 无冲突，核实后填 `confirmed=YES`。 |
| `MOVE` | 接受首选位置可留空前两列。改选时填 `MOVE` 和本行从 1 起的候选序号，填写理由与 `YES`。所有冲突行均须填理由。 |
| `KEEP` | 仅限 `REVIEW`，须明确填 `manual_action=KEEP`、理由与 `YES`，位置留空。构建后保留 `SOLVENT_ION_CONTACT` 提示。 |
| `HOLD` 或 `NO_SITE` | 受保护离子不能移动，`BLOCK` 不可保留。无合格位置的 `BLOCK` 暂停，复查末态与构象。可填 `HOLD` 等待讨论。 |

- **接触**　按周期盒分别检查 A 和投影 B 的突变及联动残基。含氢距离小于 1.9 Å 提醒，小于 1.6 Å 阻断。Na⁺、Cl⁻ 到重原子分别小于 2.0、2.5 Å 阻断。单对 LJ 排斥达到 5 或 10 kcal/mol 分别提醒或阻断。仅用作项目初筛。
- **保护**　仅有冲突时分析所选 A 轨迹末 1000 ps，按最近残基骨架配准。记录原离子驻留、同种离子占位、同一重原子接触和稳定异号离子对。占比 ≥30% 或连续观测跨度 ≥50 ps、末态多配位均触发保护。统计来自真实 A 轨迹，不能推断 B 的结合概率。
- **体相**　用固定种子、相同搜索预算和顺序，在距离两端溶质至少 10 Å、距其他离子至少 6 Å 的空隙中检查水合数、O/H 距离、取向和排斥。多个新位置相距至少 8 Å。只移动离子，不交换或删除水，不按结合能排序。已复核普通离子保持两端共享，不参与电荷补偿。

```bash
./run_fep.sh "$fw" 10 --comparison "$edge" --check-solvent-ions --verify-all
```

验表仅回读复算。所有所选支路确认后，`--suggest` 在内存副本中回放离子位置。水和补偿离子表统一写入本批次的 `after_ions/`，批次根目录的旧水表和旧补偿离子表保留且不再读取。更换上游选择时重新生成下游建议，已有人工决定或产物时另开批次。

## 再确认水分子

```bash
./run_fep.sh "$fw" 10 --comparison "$edge" --suggest
```

所有转换均要确认。每支只取 A 的一套完整水盒，将 B 的突变残基投影进去。检查突变及调整的共享侧链与每颗水的周期短接触，包含带 LJ 参数的氢与水氧。两端水数相同，复合物和游离态之间无需相同。B 原始水盒不参与拼接。没有冲突也保留一行 `CLEAR`。

| 在本批次 `after_ions/` 查看 | 手动处理 |
|---|---|
| `water_candidates.csv` | 只读。按 A 端水氧原子编号 `oxygen` 合并同一颗水的全部接触。溶质编号分别取 A 或 B。候选位置按 1 起编号，每项为 O、H1、H2 的坐标（Å）。 |
| `water_review.csv` | 只编辑 `manual_action`、`manual_site`、`confirmed`、`note`。普通水接受建议时前两列留空。改选时填 `MOVE` 与本行 `candidate_oxygen_A` 中的候选序号。每行核实后填 `confirmed=YES`，包括 `CLEAR`。 |
| `protected` 非空 | 必须明确填写处理方式和理由。需要等待时保持 `PENDING` 或填 `manual_action=HOLD`。 |

- **必须处理**　重原子与水氧距离小于 2 Å、任一含氢对小于 1.2 Å，或按物理拓扑计算的单对 12–6 排斥势达到 10 kcal/mol，标记 `BLOCK`，不能保留。仅达到 5 kcal/mol 的 `REVIEW` 可明确填 `KEEP` 和理由，位置留空。第 11 步须消除残余接触。
- **结构水提示**　有冲突时读取 A 端所选全水轨迹末 1000 ps。按邻近残基骨架配准，区分同一颗水的驻留率 `resident` 和任意水的占有率 `occupied`。检查几何氢键、跨链水桥与离子壳层。历史分数来自原轨迹，`last` 根据已确认的普通离子位置重新计算。缺少全水轨迹时不能用去水副本代替。无冲突的中性转换可跳过 A 端的水和离子轨迹扫描。
- **候选空隙**　保持水的分子身份、键长和夹角。新水氧距两端溶质重原子至少 8 Å、离子 6 Å、其他水氧 3 Å，不同目的地间至少 7 Å。另查氢短接触。没有合格位置时显示 `NO_SITE`，不要删水、交换水或移动离子。可检查末态与 `[water]` 搜索参数后重新建议。这些阈值是项目初值。

## 变电荷转换还需确认离子

Δq 是 B 减 A 的溶质电荷。每增加 1 e，同步去耦一个 Na⁺，每减少 1 e，去耦一个 Cl⁻。例如 E105H 两支各选一个 Na⁺，编号分别来自各自的 A 端。离子建议与移水建议一起生成。

[筛选程序](ion_pairs.py)读取本支 A 端所选版本的全水轨迹（`npt3.nc` 或对应的 `extNN.nc`）。所选单段不足尾窗长度时停止，不拼接其他版本。切换末态后须重新核对离子建议。

| 检查 | 处理 |
|---|---|
| 轨迹覆盖 | 取最后 1000 ps，当前每 5 ps 一帧，共 200 帧。至少 20 帧并覆盖连续接触判据，数据不足时停止 |
| 稳定离子对 | 周期最短距离 ≤ 3.5 Å 记一次接触。同一对 Na⁺–Cl⁻ 的接触占比 ≥ 30% 或连续观测跨度 ≥ 50 ps，排除二者。不同伙伴分开统计 |
| 末态距离 | 在 A 末态和 B 投影中，距溶质重原子至少 12 Å、距突变位点至少 20 Å。多个补偿离子之间至少 12 Å |

在本批次 `after_ions/` 中对照 `ion_candidates.csv`，离子决定只编辑 `ion_review.csv` 的 K–M 列。每个比较、转换段、体系及离子序号 `slot` 各占一行。

- **K · `manual_atom`** 留空接受 J 列建议。改选时填同一任务的 `atom`，即 A 端 `system.prmtop` 从 1 开始的原子号。`exclusion` 必须为空，组合不能重复或互列在 `incompatible`。
- **L · `confirmed`** 确认后填 `YES`。`NO_VALID_SET` 表示缺少合格组合，需查排除原因。
- **M · `note`** 记录改选理由。主表的距离描述原建议，手动改选后的距离查候选明细。

```bash
./run_fep.sh "$fw" 10 --comparison "$edge" --check-review
```

`--suggest` 和 `--check-review` 可加 `--verify-all` 重扫轨迹。相同证据可复用确认。改选侧链后，先前的水和离子证据失效。已有批准或产物时用新的 `--batch` 保留旧批次。

## 构建与验收

输入与确认通过后，执行 `./run_fep.sh "$fw" 10 --comparison "$edge" --run`。用 `--status` 复查已有结果。发生参数或文件冲突时保留原结果，先检查 `build_manifest.json`。

先查看 `sidechain_selection.json`、`solvent_ion_relocation.json`、`water_relocation.json`、`validation/water_before.csv` 和 `validation/water_after.csv`。构建时再次核对每颗已确认水的接触、刚体几何和空隙，两端水必须逐原子共用且不在炼金掩码内。

1. [构建程序](assembly.py)核对两支突变和电荷变化，保留未变区域、二硫键、HIS 与封端。`timask1/2` 标识两端变化区，`scmask1/2` 标识未配对原子。补偿离子加入 A 端的 `timask1` 和 `scmask1`。
2. 回读 `hybrid.prmtop` 和 `hybrid.rst7`，核对物理端点投影、电荷、成键、排除表及 1–4 相互作用。查看 `validation/endpoint_validation.csv` 和 `validation/cross_endpoint_14.json`。可选单点检查默认关闭，PMEMD 数值验证在[第 11 步](../window_sampling/)执行。
3. 查看 `hybrid_build_summary*.csv` 的 `quality` 和 `review_codes`。`REVIEW` 保留产物并返回非零状态。`PROTEIN_CONTACT` 查已选侧链及复核理由，`COION` 查 `coions.json`，`MULTI_SITE` 评估是否拆分，`GRAFT_BOND` 和 `SOFTCORE_CONTACT` 查 `validation/geometry_review.csv`。`masks.json` 与 `atom_mapping.csv` 可定位具体原子。

## 添加比较

在本框架 `transformation_manifest.csv` 中登记父代间、父子间或子代间的 `comparison_id`、`endpoint_a`、`endpoint_b` 和 `relative_dir`。直接转换时 `transformation_id`、`step_from`、`step_to` 留空。拆分时每段一行，填齐这三列并保持总起止点和比较目录一致。中间态也需有独立端点和第 9 步报告。

输出按 `10_hybrid_topology/batches/<batch>/<relative_dir>/<system>/` 保存。显式分段时再进入 `<transformation_id>/`。
