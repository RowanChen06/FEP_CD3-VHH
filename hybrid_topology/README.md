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
| `--status` | 缺少产物时显示 `PENDING`。已有结果会复核上游、完成记录、参数、脚本和产物的 SHA-256 |
| `--run` | 仅此模式允许构建及写入批次汇总。不会调用第 4–9 步的计算程序，也不会启动 PMEMD |
| `--verify-all` | 对上游完成记录涉及的大文件也重算摘要。第 10 步自身的产物始终核对内容 |
| `--jobs N` | 并行的 A 端分组数，默认取 `FEP_HYBRID_JOBS`，初值 1 |

正式构建前先用 `./run_fep.sh doctor` 核对 Python、NumPy、ParmEd 和所选单点引擎。第 10 步使用 CPU。若服务器自带的 ParmEd 可以正常导入，可沿用该环境。使用 ParmEd 4.3.0 时要留意较新的 NumPy 已移除 `numpy.compat`，新环境可按各框架的 `requirements.txt` 安装。单点检查默认关闭。

第 9 步已通过后，可以从一条不改变电荷的单点替换开始。以下命令会写文件。

```bash
./run_fep.sh ADI-98218_seed_10086 10 --comparison p246__to__p246_f015_rep11 --run
```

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

1. [确定转换](plan.py)。用第 4 步 `residue_map.csv` 和 `build_metrics.json`，按链、PDB 编号、Amber 编号和实际序列比对。要求同一套 ff14SB、TIP3P 和参数来源，保留 CD3、NME、二硫键及未突变位置的质子化模板。插入缺失、模板冲突、非标准力场项或两支净电荷变化不一致时停止。
2. [核验输入](records.py)。两端各读取第 9 步 `endpoint_check.csv`，须为 `PASS` 且与当前只读检查逐字段一致。检查会追溯第 8 步 `npt3.complete.json` 和上游记录。实际读取第 4 步 `system.prmtop` 与第 8 步 `npt3.rst7`。缺少末态时，不会以初始建模坐标替代。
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

选中与 ΔQ 同号的单价离子，加入 `timask1` 和 `scmask1`，使两个**有效物理端点**分别电中性。选择时按周期最小距离检查 A 和移植后 B 的重原子，默认到溶质至少 12 Å，到突变位点至少 20 Å，选中离子彼此至少 12 Å。候选不足则停止。初始距离只描述起始帧，不能保证后续采样中离子始终位于体相。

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
| `masks.json`、`coions.json` | 四个掩码及其展开索引、配对明细、去耦离子和起始距离 |
| `validation/endpoint_validation.csv` | 两个端点的物理拓扑、几何和数值校验状态 |
| `validation/cross_endpoint_14.json`、`validation/geometry_review.csv` | 人工零项清理记录和需要查看的几何异常 |
| `validation/lambda0.in`、`validation/lambda1.in` | 留给后续 PMEMD 验证的探针输入。脚本只写文件，`pmemd_status` 保持 `NOT_RUN` |
| `build_manifest.json` | 任务定义、参数、环境、脚本与文件摘要，最后发布 |

`--run` 在本阶段根目录写 `hybrid_build_summary.csv`。单支或指定比较使用带后缀的文件名，避免覆盖全量汇总。先看 `status`，再看 `quality` 和 `review_codes`。`BUILT` 表示本次已构建，`SKIP` 表示已核对并复用。`PASS` 仅覆盖所启用的检查。`REVIEW` 会保留产物并返回非零状态，需逐项确认后再安排后续工作。`FAIL` 或 `WAITING` 也返回非零状态。

相同 A 端、相同支路的任务在同一进程中复用父本。用目录锁隔离写入，构建期间输入变化、产物不全、摘要不符或存在未登记文件时拒绝覆盖。排障时先查命令打印的 `.hybrid-…` 临时目录。确需重构时先归档对应转换的旧产物和完成记录，保留第 4–9 步。
