# 两个 Framework 共用的第 5–9 步

每个 Framework 保留自己的脚本、Amber 模板、清单和产物。共用代码从当前入口获取路径、已确认的残基映射和序列长度。参数在 [simulation_config.toml](../simulation_config.toml)，程序和并发在 [server.env](../server.env)。每条命令只执行一个阶段。

## 在新服务器上核对

保留仓库的相对目录，复制 `server.env` 为 `server.local.env` 后修改路径。第 7、8 步读轨迹优先用 netCDF4，已有 SciPy 时可读经典 NetCDF。启动前检查实际使用的 Python 环境。服务器默认从可见卡中挑空闲卡，`--gpus` 可指定其中的子集。第 6、9 步只用 CPU。

```bash
./run_fep.sh doctor
fw=ADI-98218_seed_10086
./run_fep.sh "$fw" 4 --all --status --verify-all
./run_fep.sh "$fw" 5 --design p246 --dry-run
./run_fep.sh "$fw" 6 --all --dry-run
./run_fep.sh h-NbBCII10 7 --design p602 --dry-run
./run_fep.sh h-NbBCII10 8 --all --dry-run
./run_fep.sh h-NbBCII10 9 --all --dry-run
```

预览只展开每种体系和 H 链长度的一份模板。把预览命令中的 `--dry-run` 换为 `--run` 才会计算。建议先用一个父本的双体系打通各步，再按阶段使用 `--all`。第 3–9 步按转化清单去重，自动跳过禁用的比较。只处理一支时用 `--system VHH` 或 `--system CD3-VHH`。

## 第 5 步的两轮最小化

两轮在同一张卡上串行进行。主链包括 N、CA、C、O 和存在时的 OXT。NME、氢、侧链和溶剂不加位置约束。核验正式拓扑、HIS 模板、二硫键、端基和周期盒后才进入计算。

| 配置节 | 起始坐标 | 约束参考 | 力常数 kcal/(mol·Å²) | 最多步数 | 其中最速下降 | RMS 梯度目标 kcal/(mol·Å) | 末态 |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| `minimization.min1` | `system.inpcrd` | `system.inpcrd` | 10 | 5000 | 1000 | 0.01 | `min1.rst7` |
| `minimization.min2` | `min1.rst7` | `system.inpcrd` | 2 | 5000 | 500 | 0.001 | `min.rst7` |

达到梯度目标可以提前结束。达到步数上限也会独立记录。每轮保留 `.in`、`.out`、`.mdinfo`、`.rst7`、程序日志、`_metrics.json` 和 `.complete.json`。第二轮沿用 `min.*` 文件名。批量运行后，从 `5_constrained_minimization/min_summary.csv` 查看各轮能量、梯度和 GMAX 原子。能量只在同一体系同一轮内比较，约束权重不同的绝对能量不可直接用于比较亲和力。

## 第 6 步的人工复核

先看 `6_min_check/min_check_summary.csv` 的 `quality`、`review_codes` 和 `heat_gate`。表格按设计和体系分开。单个端点中的三帧分别是建模初态、第一轮末态、第二轮末态。

| 文件 | 复核内容 |
| --- | --- |
| `min_log.tsv` | 每轮首末能量、RMS 梯度、GMAX 及对应原子。区分提前终止、达到上限和数值错误 |
| `link_geometry.csv` | 所有链内肽键、C–NME、二硫键长度、两端 CB–SG–SG 夹角及 χ3，按原始位点和 Amber 编号定位 |
| `leap_contacts.csv` | 从第 4 步逐端点的 `build_warnings.csv` 读取原始短接触，用 `leap_resseq` 映射回拓扑，保留含氢原子对 |
| `his_contacts.csv`、`heavy_contacts.csv` | 三帧中出现过的跨链 HIS 环短接触及 CPPTRAJ 报告的重原子短接触，末帧用周期最短距离复核 |
| `interface_ions.csv` | 只追踪建模时标记的界面离子，分别记录离 CD3、VHH 最近重原子的距离 |
| `backbone_rmsd.dat` | 对初始结构的主链 RMSD |
| `interface_contacts.dat`、`interface_ca_rmsd.dat` | 仅复合物，记录原有及新增接触，按 CD3 拟合后检查初始界面 VHH 的 Cα RMSD |

末轮 RMS 未达目标、GMAX 超过复核值、任一轮能量升高或异常提前结束，以及末态仍有上述几何异常或界面接触消失时，标为 `REVIEW`。第一轮达到步数上限但未收敛会留在明细中，允许第二轮继续。`[min_check]` 的角度、梯度和距离阈值用于筛查。RMSD 和接触数变化也应结合结构检查。

- `PASS` 可以单独启动第 7 步。
- `REVIEW` 暂停该端点的升温。确认异常可接受时，在 `6_min_check/min_review.csv` 对应行填写 `decision=APPROVE` 和非空 `reason`。只改这两列。复核表按检查记录 SHA-256 区分版本，保留历史行。新的记录不会继承旧批准。用 `6 --all --status` 只读复查，已批准行显示 `APPROVED`。重新汇总使用 `6 --all --run`，已验证的分析结果会跳过。
- `FAIL` 表示输入、程序、数值或输出检查失败。修复后重试，无法通过人工批准放行。待复核或失败的批次返回非零状态，其他独立端点仍可完成。

## 第 7–9 步的重启与验收

| 段 | 时长 | 位置约束 | 默认累计时间 | 轨迹帧数 |
| --- | ---: | ---: | ---: | ---: |
| heat | 150 ps 从 10 K 升至 300 K，另维持 50 ps | 2 | 200 ps | 40 |
| npt1 | 500 ps | 2 | 700 ps | 100 |
| npt2 | 500 ps | 0.5 | 1200 ps | 100 |
| npt3 | 1000 ps | 0 | 2200 ps | 200 |

升温从 `min.rst7` 重新生成速度，前三个受约束的动力学段均参考该结构。三段 NPT 保持 300 K 和 1 bar，接续上一段的坐标和速度。每段检查日志、步数、重启时间、盒子、原子数、NetCDF 帧数、时间轴及末帧。第 7、8 步批量汇总分别为 `heat_summary.csv`、`npt_summary.csv`。

第 9 步的 `--status` 只读复查 NPT 末态，`--run` 写出各端点 `endpoint_check.csv` 和全批 `endpoint_summary_both.csv`。查看 `status`、`notes`、`mutations_amber`、重原子键偏差和复合物界面。报告包含用于交接的 `npt3_receipt_sha256`。`PASS` 仅说明这些检查通过，尚不能证明采样充分或推断相对结合自由能。

第 5、7、8 步按计算段记录汇总状态。`DONE` 表示本次完成，`SKIP` 表示复用已核验的段。`FAIL` 标识失败或完成记录失效的段，`BLOCKED` 表示启动前受阻，后续未执行段标为 `NOT_RUN`。中途失败仍保留前面有效段的指标。

## 避免重复计算

- `--status --verify-all` 强制逐文件校验。平时大文件在大小、修改时间都匹配时可快检。换机器或移动数据后建议深检一次。
- 第 4 步对照原始配置快照和建模字段。修改下游参数不需要重新建模。原始坐标、拓扑、快照和已有完成记录保持原样。
- 第 5 步按轮次、第 8 步按段保存完成记录，发布前后检查参数、输入与代码。中断后按原命令重试。项目不会自动删除失败临时目录。
- 第二轮参数变化可复用第一轮。修改第 6 步阈值可复用两轮最小化。修改末段 NPT 参数可复用已核验的前两段。旧结果不匹配时会停止并提示归档，只移动受影响的产物及其下游文件，避免覆盖。按设计或体系筛选的批量报告另带后缀，不覆盖全批报告。
