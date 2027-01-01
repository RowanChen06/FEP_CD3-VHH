# 第 11 步 · Amber 26 FEP 窗口

Amber 26 的 `pmemd.cuda` 读取[第 10 步](../hybrid_topology/)的 `hybrid.prmtop` 和 `hybrid.rst7`。复合物与游离态同向做 A → B，保存每个采样构象在全部 λ 下的势能。后续用 AmberTools 做 MBAR，计算 **ΔΔG_bind = ΔG_CD3–VHH − ΔG_VHH**。Amber 日志中的 `TI region` 是区域名，本流程不积分 `DV/DL`。

[ADI 示例](../ADI-98218_seed_10086/11_window_eq_prod/) · [E105H 示例](../h-NbBCII10/11_window_eq_prod/) · [窗口参数](../config/window_config.toml) · [服务器](../environment/server.env) · [文献与代码](REFERENCES.md)

## 1. 先预览，再准备输入

在仓库根目录选一条比较。以下命令只读。`--dry-run` 用第 4 步元数据预览，`--status` 在缺少混合拓扑时显示 `WAITING`。

```bash
fw=h-NbBCII10                      # 示例，目录名见 ./run_fep.sh --list-frameworks
edge=p602__to__p602_f035_rep11     # 取该目录 transformation_manifest.csv 中的 comparison_id
./run_fep.sh "$fw" 11 --comparison "$edge" --dry-run
./run_fep.sh "$fw" 11 --comparison "$edge" --status
```

第 10 步完成后，先核验两支的构建记录、掩码、侧链、移水和离子决定，再写第 11 步输入。两条命令均不启动 PMEMD。

```bash
./run_fep.sh "$fw" 11 --comparison "$edge" --check-inputs
./run_fep.sh "$fw" 11 --comparison "$edge" --prepare
```

**以下两步分别占用 GPU，须分开执行。**

1. 验证用 `./run_fep.sh "$fw" 11 --comparison "$edge" --validate --jobs 1`。如第 10 步有 `MULTI_SITE`、`PROTEIN_CONTACT`、`SOLVENT_ION_CONTACT`、`SOFTCORE_CONTACT` 等复核码，先查看原记录。接受后仅在验证命令中逐项加 `--accept-review CODE`。
2. 查看两支的 `validation/attempts/*/report.json` 和 `validation/complete.json`。通过后用 `./run_fep.sh "$fw" 11 --comparison "$edge" --run` 逐窗最小化、平衡和生产。

### 局部弛豫与共同起点

所有支路均执行，包括 `CLEAR`。回放侧链、普通离子和移水决定后，在 λ=0.5 定容最速下降最多 1000 步。释放突变区两端重原子 6 Å 内的可动侧链和全盒水。主链、外层蛋白和离子用 10 kcal/(mol·Å²) 位置约束。单侧平底距离约束仅用于变电荷路径的补偿离子。

对齐原骨架后，保留每颗水的弛豫氧坐标和取向，用输入水的键长和夹角恢复刚性几何。两端共享同一份水坐标。回读 `relaxed.rst7`，按周期边界复查全盒水间、溶质和离子接触。O–O 间距低于 2.3 Å、水氧或局部侧链重原子位移超过 2 Å 均停止。通过后才执行端点探针。

查看 `validation/attempts/*/relaxation.json`。全盒弛豫水数 `relaxed_water_count` 应等于 `water_count`。最近邻距离 `nearby_min_oo_A` 对应的两个水氧用 A 端原子编号表示。`local_oxygen_A_1based` 仅记录 6 Å 邻域，壳外水同样保留。更新脚本后请用新 `--label` 准备和验证，原批次留存。

每个 λ 和重复从本支同一份验证通过的起点独立执行 `min.in`，使用本窗 λ、主链重原子约束 2 kcal/(mol·Å²)，纯最速下降最多 500 步。核验 `min.complete.json` 后才由本窗最小化重启开始平衡。两轮最小化均用 `dx0=0.001`、`drms=0.1`，达到上限与达到梯度目标分别记录。两轮均不计入 MBAR 或动力学时长。参数是待验证的项目初值。

## 2. 每个窗口采集什么

| 参数 | 当前默认值 |
|---|---|
| 任务 | 16 个 λ，含 0 和 1，每窗 1 个重复。窗口总数以所选转换的预览为准 |
| 条件 | 300 K、1 bar、1 fs 步长、10 Å 截断。每窗从无速度坐标独立初始化 |
| 平衡 | 1 ns，`ifmbar=0`，不计入生产样本 |
| 生产 | 5 × 2 ns，`ifmbar=1`，`mbar_lambda` 包含全网格。各段只接续本窗上段的坐标和速度 |

`--system VHH`、`--replica 1`、`--lambda 0.4667` 可缩小任务范围，仍评估完整 λ 网格。变电荷网格由 `charged_lambdas` 指定，留空沿用 `lambdas`。改网格后旧日志缺少新列，需用新 `--label` 分批保存。

## 3. 净电荷变化和单侧约束

- **Δq = 0** 使用 `gti_add_sc=1`、`gti_bat_sc=1`，无补偿离子。
- **Δq ≠ 0** 使用 `aces26=1`。`gti_sc_cc_energy_terms` 缩放 `ele,vdw,ele14,vdw14`，`gti_sc_sc_energy_terms` 缩放 `ele,vdw`。这影响两端整个软核区的普通非键项，保留软核内部 1–4 项。
- 按 `coions.json` 的 `hybrid_atom` 定位已选离子。平衡和生产使用相同 `ions.RST`，设置 `nmropt=1`、`gti_nmropt=0`。离子与未突变的共用蛋白 Cα 下限为 10 Å，与序列上距各突变最近的未突变 VHH Cα 下限为 16 Å。低于下限时每对增加 `rk2 × (r − r2)²`，`rk2 = 1 kcal/(mol·Å²)`，上侧无约束。

## 4. 端点与补偿离子验收

[验证脚本](validation.py)在固定盒内用极小步长读取能量和力，不计入生产。以下默认值仍需在目标 Amber 26 环境实测。

| 检查 | 通过条件 |
|---|---|
| 全 λ 能量 | 同一构象从 λ=0 和 1 分别输出全列，减去各自首列后逐列一致。拒绝缺列、全列相同和超差 |
| 物理端点 | 核对投影与物理参考的势能和力，检查 λ=0、0.5、1 的数值及端点对同一水分子平移的响应。按 A 端水氧编号列出每颗移水的最大力误差 |
| 离子去耦 | λ=1 关闭约束，每次只移动一颗补偿离子，分别测试 2、5、9 Å。能量变化和离子残余力须在容差内 |
| 单侧约束 | 核对下限外和下限内的能量、力及其 λ 一致性。λ=1 另做跨周期像测试 |

默认容差为能量 0.05 kcal/mol、力 0.05 kcal/(mol·Å)、去耦离子残余力 0.01 kcal/(mol·Å)。缺力输出或超差时停止，先查输入和 PMEMD 支持情况。

## 5. 结果、复查与续算

结果在 `11_window_eq_prod/batches/<batch>/<relative_dir>/<system>/[transformation_id/]runs/<label>/`。`--batch` 与第 10 步一致，默认 `sidechain_v1`。`--label` 仅区分第 11 步方案，默认 `default`。这些文件保存在运行机器上，需另行备份。

- `run_manifest.json` 记录输入。每段启动和发布完成记录前复查上游及人工决定。若撤回 HIS 确认、第 6 步异常批准，或改选第 9 步末态，相关任务会暂停。其他端点的选版不受影响。
- `window_status*.csv` 列出最小化步数、RMS、GMAX、是否达标、进度和能量块数。[日志检查](logs.py)按每个 `NSTEP` 核对累计块数，忽略重复区域和平均值。整段每帧各 λ 势能都相同时拒收。相邻状态的 ΔU 仅用于诊断。
- 轨迹每 50 ps 保存一帧。补偿离子距溶质重原子小于 5 Å 标记 `ION_CONTACT`。保存帧可能漏掉短时接触，后续还需评估约束自由能和有限尺寸效应。
- 中断后用相同命令和标签补算缺段。换机可加 `--verify-all` 深检。更换 PMEMD 或修改协议时使用新标签重新准备和验证。

`production_segments.json` 按顺序索引生产段 `mdout`。第 12 步计划用 AmberTools 的 `edgembar-amber2dats.py` 和 `edgembar --mode=MBAR` 处理，按实际温度分别估计复合物（target）和游离态（reference），再检查相邻 BAR、重叠和收敛性。
