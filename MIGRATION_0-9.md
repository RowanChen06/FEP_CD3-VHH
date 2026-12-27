# 从 CD3–OKT3 到 CD3–VHH 的第 0–9 步

迁移基线为 [CD3–OKT3 C105S 的 4cce2c3](https://github.com/RowanChen06/FEP_CD3-OKT3_OKT3C105S/tree/4cce2c34d960df0bcb4b8435db9dfbc832eff722)。逐项核对 36 个通用脚本和模板。旧项目中每个样本已经展开的 LEaP 输入、轨迹、拓扑与报告均不复用。

两套脚本可分别从 [ADI-98218_seed_10086](ADI-98218_seed_10086/SCRIPTS.md) 和 [h-NbBCII10](h-NbBCII10/SCRIPTS.md) 打开。两者只按各自的清单取样。第 0 步保存上游原件，第 1 步保存从 RFD4 生成的两支 CIF。**本次没有针对项目结构执行第 2–9 步的计算，也没有更改第 10–13 步。**

## 逐步对照

原复合物分支为 `CD3-OKT3`，原游离态分支为 `OKT3`。旧项目在第 3–8 步使用 `6_HIE` 子目录。新项目将共有逻辑放在各阶段根目录，体系由 `--system` 选取，数据仍分别归入 `CD3-VHH` 和 `VHH`。

| 步骤 | 旧入口 | 新入口 | 保留与调整 |
|---|---|---|---|
| 0 | 仅有初始结构 | [prepare_sources.py](ADI-98218_seed_10086/0_initial_CIF/prepare_sources.py) | 从清单直接定位文件，检查字节哈希、D/E 参考序列、H 序列哈希和突变回推的父代序列。缺失时才尝试显式指定的上游来源。AF3 原件不用于建模。 |
| 1 | `trim_cd3_ecto.py`、`extract_fv_cif.py` | [prepare_ecto.py](ADI-98218_seed_10086/1_ecto_CIF/prepare_ecto.py) | RFD4 已有完整胞外区，不重复裁剪。原有 NME 几何用在 D/E 截断端。H 链两端保持自由。游离态仅复制同一预测的 H 链。相邻两支共用原件解析。 |
| 2 | 两支 `cif_to_pdb.py` | [cif_to_pdb.py](ADI-98218_seed_10086/2_pdb/cif_to_pdb.py) | 继续写 TER、SSBOND、残基表。取消四链重命名。分开记录 RFD4 序号、CIF/PDB 原编号、二硫键伙伴和距离。此时不猜测 Amber 编号。 |
| 3 | `prepare_leap_pdb.py`、`prepare_leap_pdb_fv.py` | [prepare_leap_pdb.py](ADI-98218_seed_10086/3_leap_pdb/prepare_leap_pdb.py) | 核对 SSBOND，使用 CYX、HIE、NME 的 C 原子名。保留旧版按有符号体积校正 VAL、LEU 甲基名称的逻辑。记录各位点的处理。 |
| 4 | 两支 `run_leap_build*`、`fill_amber_resseq*`、`inspect*.leap.in`、`build*.leap.in` | [run_leap_build.py](ADI-98218_seed_10086/4_build/run_leap_build.py) · [编号回填](ADI-98218_seed_10086/4_build/fill_amber_resseq.py) | 保留检查、试溶剂化、正式建模三次调用。先查 OFF 内部编号和输入重原子坐标，再生成 SG 键。校验最终拓扑、电荷、离子和全部肽键。相对坐标先线性检查整体平移，仅在需要时逐对核对距离。 |
| 5 | 两支 `min.in`、`min.slurm` | [minimize.py](ADI-98218_seed_10086/5_constrained_minimization/minimize.py) | 约束主链，权重 10，最多 10,000 步，前 1,000 步最速下降。起始坐标兼作参考。检查首末能量与梯度、FINAL RESULTS 和无速度重启。 |
| 6 | 两支 `check.in`、`check.slurm` | [check_min.py](ADI-98218_seed_10086/6_min_check/check_min.py) | 保留最小化前后两帧的主链 RMSD 和 2 Å 短接触检查。新增肽键及二硫键变化表。复合物计算 4 Å 界面接触与按 CD3 拟合的界面 Cα RMSD。删除 OKT3 特有的 Ser77–Arg55 与 VH–VL 检查。 |
| 7 | 两支 `heat.in`、`heat.slurm` | [heat.py](ADI-98218_seed_10086/7_heating/heat.py) | NVT 共 200,000 步，1 fs。前 150 ps 从 10 K 到 300 K，保持 50 ps，主链约束 2。读取已检查的最小化结果。 |
| 8 | 两支 `npt1/2/3.in`、`npt.slurm` | [equilibrate.py](ADI-98218_seed_10086/8_npt_equilibration/equilibrate.py) | 300 K、1 bar、2 fs，依次 0.5、0.5、1 ns，主链约束 2、0.5、0。前两段以最小化结果为参考，第三段不传参考。分别检查 700、1200、2200 ps 累计时间和速度，逐段续跑。 |
| 9 | `check_endpoint_cd3_okt3.py`、`check_endpoint_okt3.py` | [check_endpoint.py](ADI-98218_seed_10086/9_endpoint_check/check_endpoint.py) | 复用拓扑、重启和斜晶胞距离解析。按 H 链全序列核对任意多个替换位点，父代允许零突变。复合物按周期性邻域统计 4 Å 内重原子对，取消固定位置 105 和单一接触。游离态不计算界面。 |

## 需要人工把关的化学假设

- **编号和封端。** RFD4 的 D1–84、E1–104 依次映射回 D22–105、E23–126。只新增 D106、E127 两个 NME。CD3 参考文件仅核对序列，所有原有坐标均来自各自的预测。第 4 步使用 ff14SB、TIP3P、12 Å 截角八面体水盒，先中和，再按试水盒体积计算 0.15 M NaCl 的整数对数。
- **二硫键。** CD3 使用 D37–73、D93–96、E49–98 和 E119–122。当前每条 H 链均有两个 Cys，p246 为 H22–95，p602 为 H22–96。脚本检查硫原子距离，出现新增或缺失的 Cys 时停止，需先明确新配对。复合物 5 对，游离态 1 对。
- **质子化。** 延续旧项目第一轮的 HIE 假设。CD3 包含 D89、E61、E81。子代 `p246_f025_rep11` 和 `p602_f035_rep11` 还引入 H105 组氨酸。请在第 3 步查看 `templates.csv` 并结合局部环境确认。模板选择不等同于 pKa 预测。
- **原始模型。** B 因子非有限时，第 1 步仅在衍生 CIF 里写 0。零占有率原子的坐标与占有率保持不变。每个端点的 `source.json` 保留原件来源、异常计数和几何提示。原件中的部分 CD3 二硫键偏短，另有少量肽键需复核。第 6 步将 C–N 超出 1.15–1.60 Å、SG–SG 超出 1.8–2.3 Å 标为复核项。这些范围是筛查提示。
- **末态。** 第 9 步对重原子键长偏差超过 0.5 Å、最近跨界面重原子距离小于 2.4 Å 或 4 Å 内无接触的复合物给出复核提示。阈值不用于推断结合能力。末态通过也不能说明采样充分。

| 体系 | D/E 的 Amber 范围 | NME 编号 | H 链在 Amber 中的预期范围 |
|---|---|---|---|
| ADI 复合物 | 1–84、86–189 | 85、190 | 191–308 |
| ADI 游离态 | 无 | 无 | 1–118 |
| h-NbBCII10 复合物 | 1–84、86–189 | 85、190 | 191–309 |
| h-NbBCII10 游离态 | 无 | 无 | 1–119 |

表中编号用于检查预览。正式计算以第 4 步核实的 `residue_map.csv` 为准。NME 不参与主链约束。带净电荷变化的突变、本次未纳入的多步转换与混合拓扑仍需在后续阶段单独处理。

## 批量运行时如何避免重复

1. [fep_common.py](ADI-98218_seed_10086/fep_common.py) 一次读取两张索引表，以清单顺序去重并核查每个输出目录是否唯一。第 0 步允许核查所有样本。后续只接收父代与序列代表，防止同序列样本覆盖同一端点。序列去重无法评估同一序列不同初始构象造成的差异。
2. [local_runtime.py](ADI-98218_seed_10086/local_runtime.py) 先排除已完成端点，再检查程序和可用显卡。每批一次读取显卡状态。任务按空闲线程动态分配，按物理卡 UUID 加锁。默认跳过已用显存超过 1024 MiB 或利用率超过 5% 的卡。第 4、6 步只用 CPU。
3. [md_protocol.py](ADI-98218_seed_10086/md_protocol.py) 和 [amber_io.py](ADI-98218_seed_10086/amber_io.py) 共用重启、日志和拓扑检查。根据残基表构造约束。第 1–8 步在端点锁内写入临时目录，最后发布完成记录。输入、脚本或产物不匹配时拒绝自动覆盖。
4. 来源文件和小文件按 SHA-256 核对。单次进程内缓存未变文件的摘要。第 4 步起对大文件先核对大小和时间。若文件跨机器复制、时间戳可信度低，使用 `--verify-all` 全量核对。
5. [server.env](server.env) 提供可替换的服务器设置。旧环境的 Slurm、DCU、HIP、节点排除列表和用户绝对路径均未迁入。默认使用单卡 CUDA 进程。最小化优先使用 `pmemd.cuda_DPFP`，未安装时使用配置的 `PMEMD`。若研究要求固定双精度，应显式指定 `PMEMD_MIN` 并在运行前检查。

## 验证范围

- 对照两支旧 LEaP 模板中的有效命令。逐项比对原最小化、升温和三段 NPT 输入，除体系标题和动态残基掩码外保留原参数。
- 只读核验第 0 步清单内的 222 份 CIF。逐原子比较 48 份第 1 步文件与相应 RFD4 原件，核对链、坐标、占有率、序列和 NME 位置。
- [测试脚本](tests/) 在临时目录使用合成短肽核对转换、LEaP 建模和 CPPTRAJ 两帧读取。以测试程序模拟 PMEMD 的文件交接，使用虚拟设备清单检查 GPU 分配和冲突。未使用真实服务器显卡或执行项目 MD。真实服务器上的 Amber 26 可执行文件、驱动及运行性能需要另行确认。

默认测试只需 Python 和 Gemmi。最后一条命令为可选，要求本机有 AmberTools，所有测试写入都位于临时目录。

```bash
python -B -m unittest discover -s tests -v
VHH_TEST_AMBERTOOLS=1 python -B -m unittest discover -s tests -v
```
