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

正式执行第 5 步用 `./run_fep.sh "$fw" 5 --design "$id" --run`。完成并检查后，逐步将编号换为 6、7、8、9。改用 `--all` 处理清单中的全部独立端点。每条命令只运行一个阶段。

第 5、7、8 步每张空闲 GPU 同时处理一个端点，可用 `--gpus 0,2 --jobs 2` 缩小范围。第 6、9 步使用 CPU。多卡验收时，进程内的 NetCDF 读操作串行，GPU 计算仍可并行。

## 第 5–6 步 · 最小化和复核

所有端点按相同顺序执行四轮。每轮达到本轮 RMS 梯度目标即可提前结束，随后仍进入下一轮。均以 `system.inpcrd` 为约束参考，只约束主链 N、CA、C、O 和已有 OXT。力常数单位为 kcal/(mol·Å²)，梯度单位为 kcal/(mol·Å)。

| 轮次 | 起点 → 末态 | 力常数 | 最多步数 | 其中最速下降 | RMS 梯度目标 |
|---|---|---:|---:|---:|---:|
| min1 | `system.inpcrd` → `min1.rst7` | 10 | 5000 | 1000 | 0.01 |
| min2 | `min1.rst7` → `min.rst7` | 2 | 5000 | 500 | 0.001 |
| min3（纯最速下降） | `min.rst7` → `min3_sd.rst7` | 2 | 5000 | 5000 | 0.001 |
| min4（精修） | `min3_sd.rst7` → `min4.rst7` | 2 | 1000 | 50 | 0.001 |

第三轮为纯最速下降，初始步长 `dx0 = 0.001` Å。第四轮将 `dx0` 减至 0.0001 Å，前 50 步最速下降，随后共轭梯度，每 10 步打印一次。第 5 步优先用单卡 `pmemd.cuda_DPFP`，以预览中的 `PMEMD_MIN` 路径为准。

`PENDING min4 (verified min1,min2,min3_sd)` 表示前三轮可复用。核对后把第 5 步的 `--dry-run` 换成 `--run --verify-all` 即可追加第四轮。`min_summary_min4*.csv` 记录各轮完成（`DONE`）、复用（`SKIP`）和是否达到 `drms`（`converged`）。已有结果校验失败时先查差异，保留历史文件。

第 6 步写入 `6_min_check/min4/`，原 `6_min_check/min3_sd/` 中的报告和人工决定保留。逐端点检查以下文件。

- 几何表对照建模初态和四轮末态，共五帧。`min3` 列对应 `min3_sd.rst7`，`after` 列对应 `min4.rst7`。检查肽键、二硫键、LEaP 短接触、HIS 和建模时标出的界面离子。
- `min_log.tsv` 按轮逐个列出已打印的梯度。相同步数只计一次，以 `FINAL RESULTS` 为准。
- `gradient_tail.csv` 按轮统计末 `tail_points` 个打印点（默认 10 个，不足时取实际点数）的 RMS 和 GMAX 最小值、中位数、最大值、总体标准差及同时达标比例。单点不填标准差。另列线搜索重启次数和重复失败标记。
- `gmax_frequency.csv` 按 Amber 原子号分别统计全轮和末段的 GMAX 出现次数与比例。分母是该轮或末段实际打印点数。末段并列时优先显示全轮次数多者，再按原子号排序。

查看 `min_check_summary*.csv` 的 `review_codes` 和 `heat_gate`。`tail_*` 仅汇总第四轮，供诊断。以第四轮实际末态验收，RMS > 0.05 或 GMAX > 5.0 需复核。任一轮的线搜索失败、能量升高、未达标提前停止或末态几何异常也需复核。

- `PASS` 可升温。`REVIEW` 暂停该端点。核查后若接受，在 `6_min_check/min4/min_review.csv` 对应设计、体系及 `check_sha256` 的行填 `decision=APPROVE` 和非空 `reason`。用 `./run_fep.sh "$fw" 6 --all --status` 确认显示 `APPROVED`。
- `FAIL` 需排查后重试。更新检查记录后，原批准不会自动沿用。

## 第 7–9 步 · 升温、NPT 和交接

| 阶段 | 默认过程 | 约束力常数 | 轨迹帧数 |
|---|---|---:|---:|
| 7 · heat | 以已复核的 `min4.rst7` 为初始坐标和约束参考，150 ps 从 10 升至 300 K，再保持 50 ps | 2 | 40 |
| 8 · npt1 → npt2 → npt3 | 300 K、1 bar 下依次运行 500、500、1000 ps，接续上段坐标和速度 | 2 → 0.5 → 0 | 100 / 100 / 200 |

前两段 NPT 继续参考 `min4.rst7`，第三段解除约束。各段检查日志、重启时间、周期盒和轨迹，汇总到 `heat_summary.csv` 和 `npt_summary.csv`。保留 `npt3.rst7` 及 `npt3.nc`，后者用于[补偿离子筛选](../hybrid_topology/)。

第 9 步 `--status` 只读检查末态，`--run` 写 `endpoint_check.csv`。全批双支汇总为 `endpoint_summary_both.csv`。第 10 步要求两端的报告均为 `PASS`，这仅说明文件和几何检查通过。

**续算**　中断后重用原命令，`SKIP` 表示已核验并跳过。换机后用 `--status --verify-all` 复核。若脚本、输入或参数与 `*.complete.json` 不符，保留旧记录并先核对受影响的阶段。
