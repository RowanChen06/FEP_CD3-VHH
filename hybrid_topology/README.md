# 第 10 步 · Amber 混合拓扑

[返回项目](../README.md) · [共享参数](../hybrid_config.toml) · [服务器配置](../server.env) · [第 5–9 步](../md_workflow/README.md)

本阶段按一次 **A → B 转换** 组织工作。A 是 λ=0，B 是 λ=1。每条转换独立建立 CD3–VHH 和游离 VHH 两套混合拓扑，两支采用同一转换方向和相同的 VHH 模板变化。将来计算时，ΔΔG_bind(B−A) = ΔG_bound(A→B) − ΔG_free(A→B)。第 10 步只准备拓扑、坐标、掩码与验收记录，不能用来判断亲和力。

## 先检查一条转换

从仓库根目录执行。下面的命令都只读。

```bash
./run_fep.sh ADI-98218_seed_10086 10 --comparison p246__to__p246_f025_rep11 --dry-run
./run_fep.sh h-NbBCII10 10 --comparison p602__to__p602_f035_rep11 --dry-run
./run_fep.sh ADI-98218_seed_10086 10 --all --check-inputs --verify-all
./run_fep.sh h-NbBCII10 10 --all --status
```

| 选项 | 用法 |
| --- | --- |
| `--comparison ID` 或 `--all` | 按比较编号选取，可重复指定。`--all` 读当前框架所有启用的比较 |
| `--system both` | 默认处理两支。可选 `CD3-VHH` 或 `VHH`，仍会核对另一支的第 4 步映射 |
| `--dry-run` | 只读清单、第 4 步编号表和建模摘要，展示突变、Amber 编号、净电荷差及预期路径 |
| `--check-inputs` | 检查所选支路两端的第 9 步单体系报告，并只读复算检查指标。`WAITING` 表示尚缺报告，`READY` 表示这一步的文件检查通过 |
| `--suggest` | 只对净电荷变化的任务生成离子确认表和候选明细，保留既有决定 |
| `--check-review` | 只读检查所选任务的离子确认。未通过时返回非零状态 |
| `--status` | 缺少产物时显示 `PENDING`。已有结果会复核上游、完成记录、参数、脚本和产物的 SHA-256 |
| `--run` | 仅此模式允许构建及写入批次汇总。不会调用第 4–9 步的计算程序，也不会启动 PMEMD |
| `--verify-all` | 对上游完成记录涉及的大文件也重算摘要。在 `--suggest` 和 `--check-review` 下还会重算轨迹筛选。第 10 步自身的产物始终核对内容 |
| `--jobs N` | 并行的 A 端分组数，默认取 `FEP_HYBRID_JOBS`，初值 1 |

正式构建前先用 `./run_fep.sh doctor` 核对 Python、NumPy、ParmEd、NetCDF 读取库和所选单点引擎。第 10 步使用 CPU。若服务器自带的 ParmEd 可以正常导入，可沿用该环境。使用 ParmEd 4.3.0 时要留意较新的 NumPy 已移除 `numpy.compat`，新环境可按各框架的 `requirements.txt` 安装。单点检查默认关闭。

第 9 步已通过后，可以从一条不改变电荷的单点替换开始。以下命令会写文件。

```bash
./run_fep.sh ADI-98218_seed_10086 10 --comparison p246__to__p246_f015_rep11 --run
```

## 先确认体相离子

有净电荷变化时，按 **生成建议 → 人工确认 → 只读验表 → 单独构建** 操作。只有最后一步会组装混合拓扑。第 9 步通过之前可用 `--dry-run` 检查计划，缺少轨迹时不会退回到单帧筛选。ΔQ 为 0 的转换跳过离子表。

以 h-NbBCII10 的 E105H 为例，当前两支的 H105 均为中性 HIE，ΔQ = +1 e。复合物和游离态各自需要从本支 p602 的水盒中选一个 Na⁺。两支独立确认，不能跨支拷贝编号。先从项目根目录生成建议。

```bash
./run_fep.sh h-NbBCII10 10 --comparison p602__to__p602_f035_rep11 --suggest
```

在 `h-NbBCII10/10_hybrid_topology/` 下会得到两张 UTF-8 CSV。确认表与第 4 步的同名距离报告位于不同目录。

| 文件 | 查看与填写 |
| --- | --- |
| `ion_review.csv` | 每条转换的每支、每个所需离子各一行。按 `comparison_id`、`transformation_id`、`system`、`slot` 定位。只改 K–M 三列 |
| `ion_candidates.csv` | 只读。所有同号离子的原编号、距离、轨迹统计及排除理由。改选时先筛到相同比较、分段和支路 |

| 可编辑列 | 如何填写 |
| --- | --- |
| K · `manual_atom` | 采用 J 列 `suggested_atom` 时留空。改选时填候选明细的 `atom`，即 **A 端第 4 步 `system.prmtop` 中从 1 开始的原子编号**。请勿填写残基或混合拓扑编号 |
| L · `confirmed` | 默认 `PENDING`。逐行确认后填 `YES`。`HOLD`、留空及其他值都会阻止构建 |
| M · `note` | 可选备注。例如记录改选原因。单独改备注不影响已经构建的结果 |

主表的距离与接触数据描述 J 列建议。手动改选时参考明细中对应 `atom` 的证据。`exclusion` 必须为空，`incompatible` 列出了不能同时选中的其他原子。需要多个离子时，不得重复或彼此过近。`NO_VALID_SET` 表示无合格组合，脚本保留诊断、返回非零状态，填 `YES` 也不能放行。

保存 CSV 后只读核对。输出会列出实际采用的编号。仅验表不会提交任务或生成拓扑。

```bash
./run_fep.sh h-NbBCII10 10 --comparison p602__to__p602_f035_rep11 --check-review
```

只有确定开始构建后，才将同一命令末尾的 `--check-review` 改为 `--run`。构建前重新读取确认表。所选批次有任何需要补偿的支路未确认或已失效时，整个批次停止。可用 `--comparison` 或 `--system` 单独选择就绪的任务。

### 筛选依据

1. [轨迹分析](ion_pairs.py) 使用本支 A 端的 `8_npt_equilibration/…/npt3.nc`。混合体系采用 A 的溶剂和离子，B 的离子编号不参与筛选。检查第 8 步文件摘要、Amber 格式、原子数、帧数、时间轴及晶胞。最后一帧与重启同一时刻时，还核对晶胞和离子坐标。
2. 按 [`[ion_pair]`](../hybrid_config.toml) 取最后 1000 ps，左开右闭。当前为 1205–2200 ps，每 5 ps 一帧，共 200 帧。最低要求 20 帧且能观测指定的连续跨度。逐帧使用当时的周期盒，跟踪**同一对 Na⁺ 和 Cl⁻**。两者距离 ≤ 3.5 Å 记作一次直接接触。任一伙伴占比 ≥ 30%（当前 60 帧），或连续接触首末观测帧间隔 ≥ 50 ps（当前 11 帧），标为 `STABLE_PAIR` 并排除该对的两个离子。
3. `max_fraction` 和 `max_span_ps` 对应的伙伴分别见 `fraction_partner`、`span_partner`，两者可以不同。`stable_partners` 列出所有触发排除的异号原子。不同伙伴的接触不会累加。这些阈值是可调的初筛假设，连续帧只能说明采样时刻的接触，无法确定帧间是否解离。
4. 在 A 末态和移植后的 B 投影上检查到全部溶质重原子的最近距离 `solute_A` 及到突变位点重原子的最近距离 `site_A`。分别低于 12 Å、20 Å 时标为 `NEAR_SOLUTE`、`NEAR_SITE`。合格者按这两个距离从大到小、再按原编号从小到大排序。多离子组合还须两两相隔至少 12 Å，必要时回溯寻找可行组合。蛋白距离采用末态几何，稳定配对统计只涵盖盐离子之间的直接接触。
5. [确认表管理](ion_review.py) 将候选依据绑定到转换、上游文件、程序和筛选参数。同一批次每个 A 端每支最多分析一次轨迹。相同条件重复 `--suggest` 复用证据，保留原决定。`--verify-all` 可强制重算。部分更新不删除其他任务。选中支路有上游缺失或分析出错时不写两表。
6. 若输入改变，原 `YES` 失效。请先备份两张表，再将受影响行的 `manual_atom` 和 `note` 清空、`confirmed` 退回 `PENDING`，然后重做 `--suggest`。不要手改只读列或候选明细。构建及复用时还会核对 `coions.json` 中的原编号、混合编号、映射和掩码。

## 怎样登记转换

[ADI 比较清单](../ADI-98218_seed_10086/transformation_manifest.csv) 和 [h-NbBCII10 比较清单](../h-NbBCII10/transformation_manifest.csv) 互相独立。支持 `parent_vs_parent`、`parent_vs_offspring` 和 `offspring_vs_offspring`。父子比较还检查实际的亲缘关系。`cancelled`、`canceled`、`disabled`、`excluded` 会被忽略。

- 单行中 `transformation_id`、`step_from`、`step_to` 同时留空，表示按 `endpoint_a → endpoint_b` 直接构建。一个比较可同时涉及多个突变。原始清单不会被脚本改写。
- 要拆分路径时，每段一行并填齐这三列。所有段保留相同的 `comparison_id`、比较类型、总起止点和 `relative_dir`。段编号在该比较内唯一，按连通关系确定顺序，拒绝环、分叉、断点及残余段。
- 中间端点须登记为本框架有独立输入的父代或序列代表。第 3–9 步 `--all` 也会读取并去重这些端点。不会凭空补建中间序列或复用其他框架的末态。

例如，若同一比较已确定通过中间端点 M，可这样登记。A、M、B 为示意编号。

```csv
comparison_id,comparison_type,endpoint_a,endpoint_b,transformation_id,step_from,step_to,status,relative_dir
A__to__B,parent_vs_parent,A,B,T01,A,M,planned,parent_vs_parent/A__to__B
A__to__B,parent_vs_parent,A,B,T02,M,B,planned,parent_vs_parent/A__to__B
```

## 从两份末态得到一个混合体系

1. [确定转换](plan.py)。用第 4 步 `residue_map.csv` 和 `build_metrics.json`，按链、PDB 编号、Amber 编号和实际序列比对。四个物理端点须使用同一套 ff14SB、TIP3P 和参数来源，保留 CD3、NME、二硫键及未突变位置的质子化模板。插入缺失、模板冲突、非标准力场项或两支净电荷变化不一致时停止。
2. [核验输入](records.py)。先复核第 2 步二硫键决定及其逐结构证据。两端各读取第 9 步 `endpoint_check.csv`，须为 `PASS` 且与当前只读检查逐字段一致。检查会追溯第 8 步 `npt3.complete.json` 和上游记录。实际读取第 4 步 `system.prmtop` 与第 8 步 `npt3.rst7`。缺少末态时，不会以初始建模坐标替代。
3. [投影坐标](geometry.py)。每支沿用本支 A 的 NPT 盒子、溶剂、离子和公共蛋白原子。B 的突变残基按局部正交坐标系移到 A。两端均有 CB 且不涉及 PRO 时，默认用 CB、CA、N 定位，否则用 CA、N、C。位移考虑周期边界，禁止镜像反射。新坐标不继承旧速度。
4. [合并拓扑](assembly.py)。保留 A 的完整拓扑，加入 B 发生替换的整套残基及所有涉及这些原子的键、角、二面角。跨残基连接按序号映射，支持相邻突变。`timask1/2` 覆盖两侧变化区，`scmask1/2` 覆盖其中未配对的原子和需要去耦的离子。非软核配对原子同序、同坐标。掩码用从 1 开始的原子编号和连续区间，写出后用 AmberMask 重新展开核对。
5. [验收](validation.py)。只清除互斥端点之间自动补出的零力常数角或二面角，保留排除表。跨端点共价键及非零力常数项直接失败。回读磁盘文件后，将 λ=0 投影与 A、λ=1 投影与“B 蛋白加 A 剩余溶剂”分别比对，核对坐标、模板、元素、电荷、质量、LJ、成键参数、1–4 缩放和非键排除。
6. [可选单点](single_point.py)。将 `[validation].single_point` 设为 `openmm` 或 `sander` 时，比较同坐标的物理投影与独立参考的分项势能和力。默认截断 10 Å，最大能量差阈值 0.05 kcal/mol，最大逐原子力差阈值 0.05 kcal/(mol·Å)。缺少接口或超出容差会停止。默认 `off` 记录 `NOT_RUN`。物理投影验证与 PMEMD 实际 TI 哈密顿量的端点验证是两件事。

## 净电荷和复核

`ΔQ = Q_B − Q_A` 取自两端的溶质电荷，构建时再用拓扑实际电荷核对。两支各自选择 A 浴中的离子，不共用离子序号。当前 `[charge].mode = "coion"`，需要禁用净电荷改变的路径时可设为 `"reject"`。

| ΔQ | A → B 时同步去耦 | 当前比较数 |
| ---: | --- | ---: |
| 0 | 无 | 12 |
| −1 e | 1 个 Cl⁻ | 6 |
| −2 e | 2 个 Cl⁻ | 2 |
| +1 e | 1 个 Na⁺ | 2 |

选中与 ΔQ 同号的单价离子，加入 `timask1` 和 `scmask1`，使两个**有效物理端点**分别电中性。人工确认后仍保留 `COION` 提示。末段筛查不能保证后续采样中离子始终位于体相。第 10 步没有添加离子约束或计算有限尺寸校正。

| 复核码 | 建议检查 |
| --- | --- |
| `COION` | 两支离子种类、数量与空间位置。开展窗口采样前确定离子约束、约束自由能及有限尺寸处理 |
| `MULTI_SITE` | 单段达到 3 个突变时评估是否需要拆分，以降低相空间重叠不足的风险 |
| `PRO_RING`、`GLY_CHIRALITY` | 脯氨酸环的连接变化、甘氨酸与非甘氨酸间的立体化学及约束处理 |
| `GRAFT_BOND` | 软核与其余原子连接键偏离平衡长度超过 0.30 Å |
| `SOFTCORE_CONTACT` | 单个物理端点内，软核重原子到非排除重原子距离小于 2.0 Å，包括水与离子 |

**当前两个 HIS 例子**。ADI 的 `p246_f025_rep11` 同时有 S56T、S105H，两支 H105 都采用 HIE，ΔQ 为 0。h-NbBCII10 的 `p602_f035_rep11` 为 E105H，两支 H105 都采用 HIE，ΔQ 为 +1 e。两例在复合物的 Amber 编号均为 295，游离态为 105。脚本从映射表读取这些编号。

## 输出与续跑

输出位于 `<Framework>/10_hybrid_topology/<relative_dir>/<system>/`。显式填写转换编号时，再进入 `<transformation_id>/`。每个目录只容纳一套对应的输入和参数。

| 文件 | 核对内容 |
| --- | --- |
| `hybrid.prmtop`、`hybrid.rst7` | 混合拓扑、周期盒与无速度坐标 |
| `mutations.csv`、`atom_mapping.csv` | 替换前后模板、两端原子编号、坐标来源、物理投影索引 |
| `masks.json`、`coions.json` | 四个掩码及其展开索引、配对明细、去耦离子的 A 端及混合编号、接触统计和起始距离 |
| `validation/endpoint_validation.csv` | 两个端点的物理拓扑、几何和数值校验状态 |
| `validation/cross_endpoint_14.json`、`validation/geometry_review.csv` | 人工零项清理记录和需要查看的几何异常 |
| `validation/lambda0.in`、`validation/lambda1.in` | 留给后续 PMEMD 验证的探针输入。脚本只写文件，`pmemd_status` 保持 `NOT_RUN` |
| `build_manifest.json` | 任务定义、参数、环境、脚本与文件摘要，最后发布 |

`--run` 在本阶段根目录写 `hybrid_build_summary.csv`。单支或指定比较使用带后缀的文件名，避免覆盖全量汇总。先看 `status`，再看 `quality` 和 `review_codes`。`BUILT` 表示本次已构建，`SKIP` 表示已核对并复用。`PASS` 仅覆盖所启用的检查。`REVIEW` 会保留产物并返回非零状态，需逐项确认后再安排后续工作。`FAIL` 或 `WAITING` 也返回非零状态。

复用时按计划、两个端点验收记录与几何明细重新核对 `review_codes`，不得跳过已有复核项。相同 A 端、相同支路的任务在同一进程中复用父本。用目录锁隔离写入，构建期间输入变化、产物不全、摘要不符或存在未登记文件时拒绝覆盖。排障时先查命令打印的 `.hybrid-…` 临时目录。确需重构时先归档对应转换的旧产物和完成记录，保留第 4–9 步。
