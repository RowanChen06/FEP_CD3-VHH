# 第 5–9 步 · 准备物理端点

每个设计分别处理 CD3–VHH 和游离 VHH，父代端点可供多条比较复用。[模拟参数](../config/simulation_config.toml) 和[服务器配置](../environment/server.env)由各框架共用。

## 从一个父代开始

在仓库根目录执行。`fw` 填 `./run_fep.sh --list-frameworks` 列出的目录名，`id` 填该目录 `design_manifest.csv` 中的 `design_id`。

```bash
fw=ADI-98218_seed_10086
id=p246
./run_fep.sh "$fw" 4 --design "$id" --status --verify-all
./run_fep.sh "$fw" 5 --design "$id" --dry-run
```

正式执行第 5 步用 `./run_fep.sh "$fw" 5 --design "$id" --run`。完成并检查后，逐步将编号换为 6、7、8、9。改用 `--all` 处理清单中的全部独立端点。每条命令只运行一个阶段。

第 5、7、8 步每张空闲 GPU 同时处理一个端点，可用 `--gpus 0,2 --jobs 2` 缩小范围。第 6、9 步使用 CPU。多卡验收时，进程内的 NetCDF 读操作串行，GPU 计算仍可并行。

## 第 5–6 步 · 最小化和复核

两轮均以 `system.inpcrd` 为约束参考，只约束主链 N、CA、C、O 和已有 OXT。力常数单位为 kcal/(mol·Å²)，梯度单位为 kcal/(mol·Å)。

| 轮次 | 起点 → 末态 | 力常数 | 最多步数 | 其中最速下降 | RMS 梯度目标 |
|---|---|---:|---:|---:|---:|
| min1 | `system.inpcrd` → `min1.rst7` | 10 | 5000 | 1000 | 0.01 |
| min2 | `min1.rst7` → `min.rst7` | 2 | 5000 | 500 | 0.001 |

先看 `min_summary.csv`，再看 `6_min_check/min_check_summary.csv` 的 `review_codes` 和 `heat_gate`。第 6 步对照建模初态和两轮末态，检查梯度、肽键、二硫键、LEaP 短接触、HIS、界面离子和 RMSD。具体位置见端点内的 `link_geometry.csv`、`leap_contacts.csv`、`his_contacts.csv` 和 `interface_ions.csv`。

- `PASS` 可升温。`REVIEW` 暂停该端点。核查后若接受，在 `min_review.csv` 对应设计、体系及 `check_sha256` 的行填 `decision=APPROVE` 和非空 `reason`。用 `./run_fep.sh "$fw" 6 --all --status` 确认显示 `APPROVED`。
- `FAIL` 需排查后重试。更新检查记录后，原批准不会自动沿用。

## 第 7–9 步 · 升温、NPT 和交接

| 阶段 | 默认过程 | 约束力常数 | 轨迹帧数 |
|---|---|---:|---:|
| 7 · heat | 从 `min.rst7` 生成速度，150 ps 从 10 升至 300 K，再保持 50 ps | 2 | 40 |
| 8 · npt1 → npt2 → npt3 | 300 K、1 bar 下依次运行 500、500、1000 ps，接续上段坐标和速度 | 2 → 0.5 → 0 | 100 / 100 / 200 |

各段检查日志、重启时间、周期盒和轨迹，汇总到 `heat_summary.csv` 和 `npt_summary.csv`。保留 `npt3.rst7` 及 `npt3.nc`，后者用于[补偿离子筛选](../hybrid_topology/)。

第 9 步 `--status` 只读检查末态，`--run` 写 `endpoint_check.csv`。全批双支汇总为 `endpoint_summary_both.csv`。第 10 步要求两端的报告均为 `PASS`，这仅说明文件和几何检查通过。

**续算**　中断后重用原命令，`SKIP` 表示已核验并跳过。换机后用 `--status --verify-all` 复核。若脚本、输入或参数与 `*.complete.json` 不符，保留旧记录并先核对受影响的阶段。
