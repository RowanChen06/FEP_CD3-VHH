# 第 5–9 步 · 准备物理端点

每个设计分别处理 CD3–VHH 和游离 VHH，父代端点可供多条比较复用。[模拟参数](../config/simulation_config.toml) 和[服务器配置](../environment/server.env)由各框架共用。

## 从一个父代开始

在仓库根目录执行。`fw` 填 `./run_fep.sh --list-frameworks` 列出的目录名，`id` 填该目录 `design_manifest.csv` 中的 `design_id`。

```bash
fw=ADI-98218_seed_10086
id=p246
./run_fep.sh "$fw" 4 --design "$id" --status --verify-all
./run_fep.sh "$fw" 5 --design "$id" --status --verify-all
./run_fep.sh "$fw" 5 --design "$id" --dry-run
```

确认第 4 步完成并核对预览后，分开执行以下命令。每条命令只处理指定阶段，默认覆盖复合物和游离态。

```bash
./run_fep.sh "$fw" 5 --design "$id" --run --verify-all
./run_fep.sh "$fw" 5 --design "$id" --status --verify-all
./run_fep.sh "$fw" 6 --design "$id" --run --verify-all
./run_fep.sh "$fw" 6 --design "$id" --status --verify-all
```

用 `--all` 替代 `--design "$id"` 可处理所有端点。第 5、7、8 步每张空闲 GPU 同时处理一个端点，可用 `--gpus 0,2 --jobs 2` 指定范围。第 6、9 步使用 CPU。

## 第 5 步 · 两轮主链约束最小化

先在较强约束下松弛溶剂和侧链，再降低主链约束。两轮的参考坐标均为第 4 步 `system.inpcrd`，只约束蛋白主链 N、CA、C、O 和已有 OXT，排除 NME。优先使用单卡 `pmemd.cuda_DPFP`，以预览的 `PMEMD_MIN` 为准。

| 轮次 | 初始坐标 → 末态 | 约束力常数 | 最多迭代 | 其中最速下降 | 梯度目标 drms |
|---|---|---:|---:|---:|---:|
| min1 | `system.inpcrd` → `min1.rst7` | 10 | 5000 | 1000 | 0.01 |
| min2 | `min1.rst7` → `min2.rst7` | 2 | 5000 | 500 | 0.001 |

力常数单位为 kcal/(mol·Å²)，梯度单位为 kcal/(mol·Å)。每轮最速下降后切换到共轭梯度，达到本轮 `drms` 可提前结束。迭代步数不换算为模拟时间。第一轮提前收敛仍要做第二轮，第二轮结束后停止。

端点目录 `5_constrained_minimization/<体系>/<端点>/` 按 `min1.*`、`min2.*` 保存 `.in`、`.out`、`.engine.log`、`.rst7`、`.metrics.json`、`.complete.json` 及实际生成的 `.mdinfo`。阶段汇总为 `min_summary_min2*.csv`。其中 `DONE` 表示已完成，`SKIP` 表示校验后复用，`converged` 表示达到本轮梯度目标。若第一轮异常中止，汇总分别标记 `STOPPED` 和 `NOT_RUN`。

续算仅使用同一端点的有效完成记录。遇到旧命名、孤立产物或校验不符，先保留并排查对应批次。历史结果应放在活动阶段之外，禁止直接改名冒充新结果。

## 第 6 步 · 升温前复核

在 `6_min_check/min2/` 查看 `min_check_summary*.csv` 的 `heat_gate`、`gradient_band` 和 `review_codes`。每支单独判定，复核表只收需要人工判断的端点。

| 状态 | 处理 |
|---|---|
| `PASS` | 此端点可进入升温。 |
| `REVIEW` | 暂停并检查原因。如决定接受，在 `min_review.csv` 对应设计、体系及 `check_sha256` 行填写 `decision=APPROVE` 和非空 `reason`，再用 `--status --verify-all` 核对 `APPROVED`。 |
| `FAIL` | 输入、数值或完成记录异常，或未收敛便提前中止、出现 `REPEATED LINMIN FAILURE`。保留诊断，先排查原因。人工批准不能覆盖失败。 |

有待复核或失败时命令返回 1。终端分别显示 `failed` 和 `need review`。批准绑定检查记录，重做检查后旧决定不自动生效。

- **梯度**　末态 RMS > 0.05 或 GMAX > 5 需复核。超过 0.10 或 10 标为 `PRIORITY`。用满步数但未达到 `drms` 单独记录。恢复后完成的线搜索重启及轮内首末能量上升也需复核。查看 `min_log.tsv`、`gradient_tail.csv` 和 `gmax_frequency.csv`，末 10 个不同打印步只用于诊断。
- **结构**　按 `build → min1 → min2` 比较肽键、二硫键、HIS 和短接触。主链 RMSD > 1 Å 需复核。`bond_checks.csv` 列出末态各组偏差最大的键及超限项。溶质重原子键偏差限 0.20 Å，涉氢键及水 H–H 距离偏差限 0.10 Å。`water_contacts.csv` 检查水氧与蛋白重原子重叠。
- **离子与界面**　逐帧筛查全部离子，`interface_ions.csv` 保留界面或短接触候选及末态最近原子。复合物另查 CD3 拟合后的界面 VHH Cα RMSD 和初始接触保留率。超过 1.5 Å 或低于 70% 需复核，新增接触不计入保留率。游离态跳过界面指标。

以上均为项目筛查值，详见 [min_check](../config/simulation_config.toml)。仅改复核阈值时，先归档对应第 6 步结果及受影响的后续批次，保留第 4、5 步。

## 第 7–9 步 · 升温、NPT 和交接

| 阶段 | 默认过程 | 约束力常数 | 轨迹帧数 |
|---|---|---:|---:|
| 7 · heat | 以已复核的 `min2.rst7` 为初始坐标和约束参考，150 ps 从 10 升至 300 K，再保持 50 ps | 2 | 40 |
| 8 · npt1 → npt2 → npt3 | 300 K、1 bar 下依次运行 500、500、1000 ps，接续上段坐标和速度 | 2 → 0.5 → 0 | 100 / 100 / 200 |

前两段 NPT 继续参考 `min2.rst7`，第三段解除约束。各段检查日志、重启时间、周期盒和轨迹，汇总到 `heat_summary.csv` 和 `npt_summary.csv`。保留 `npt3.rst7` 及全水 `npt3.nc`，供复核和可选续跑使用。

第 9 步 `--status` 只读检查末态，`--run` 写 `endpoint_check.csv`。全批双支汇总为 `endpoint_summary_both.csv`。第 10 步要求两端的报告均为 `PASS`，这仅说明文件和几何检查通过。

**标准段续算**　中断后重用原命令，`SKIP` 表示已核验并跳过。换机后用 `--status --verify-all` 复核。核验逐段检查本端点的建模拓扑、前序重启与必需产物。发现未登记文件或完成记录不符时，保留现场并核对来源，避免重算。

## 可选续跑与末态确认

只给需要进一步观察的端点追加无位置约束 NPT。复合物与游离态独立处理，未续跑且未登记选版的端点继续使用原版 `npt3`。

**1. 登记计划。** 以一个复合物为例，可重复传入 `--design`。时长以 ps 计，默认读取 `[npt_extension]`。下列命令在同一 Bash 终端执行。

```bash
leg=(--design "$id" --system CD3-VHH)
ext=(8 --extend "${leg[@]}" --source npt3)
./run_fep.sh "$fw" "${ext[@]}" --suggest --duration-ps 2000
```

在 `8_npt_equilibration/extension_plan.csv` 核对设计、体系、来源版本及完成记录摘要。只编辑尚未运行行的 `duration_ps`、`decision` 和 `reason`。填 `EXTEND` 和非空原因才会执行，`PENDING` 和 `HOLD` 留待处理。

**2. 续跑与导出。** 继承 NPT3 的温压、时间步、输出间隔和无约束设置，接续上一段坐标、速度和晶胞。预览正确后执行。

```bash
./run_fep.sh "$fw" "${ext[@]}" --dry-run
./run_fep.sh "$fw" "${ext[@]}" --run --verify-all
./run_fep.sh "$fw" "${ext[@]}" --status --verify-all
./run_fep.sh "$fw" "${ext[@]}" --export
```

首段 2 ns 写入本端点的 `extensions/ext01_2ns/`。完成记录 `manifest.json` 绑定来源、重启、拓扑、参数及输出摘要，按 500 ps 标明分块帧号。`DONE` 只表示完成并核对文件。全水 `ext01.nc` 留在计算端。`--export` 只调用 CPPTRAJ 去水，逐帧核对 `ext01_solute_ions.nc` 及配套拓扑，可单独重试。

重复原命令会复用已核验的结果。目录残缺、来源变化或同一轮时长冲突时停止并保留现场。若需再续一段，以上命令改用 `--source ext01_2ns` 另行登记，得到 `ext02_…`。禁止改名或覆盖旧段。

**3. 单独检查并选版。** 需要进入第 9 步时执行下列命令。原版报告和汇总保持不变。

```bash
./run_fep.sh "$fw" 9 "${leg[@]}" --extension ext01_2ns --run --verify-all
```

查看第 9 步对应端点下的 `extensions/ext01_2ns/endpoint_check.csv`。对照轨迹、界面与局部构象，在阶段根目录 `endpoint_selection.csv` 的当前记录填写 `selected`（如 `npt3` 或 `ext01_2ns`）、`decision=APPROVE` 和 `reason`。仅可选择 `PASS`，不能用人工批准跳过缺失的续跑检查。需等待时保持 `PENDING`。

```bash
./run_fep.sh "$fw" 9 "${leg[@]}" --check-review --verify-all
```

第 9 步 `--suggest` 可从已有报告补表。新证据另起一行，保留旧决定。第 10 步只读取确认版本的重启、报告和对应的全水轨迹。第 10、11 步在发布前复查选版。改选、撤回批准、证据过期或有尚未完成的已批准续跑时，暂停相关端点。
