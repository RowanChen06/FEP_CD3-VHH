# FEP_CD3-VHH

每个 Framework 独立管理 CD3–VHH 复合物和游离 VHH。点选项目名可查看 0–13 步目录、结构来源和每组比较的入口。

| Framework | 父代 | 子代总数 | RFD4 保留 | 与父代同序列 | 额外重复 | 待评估的序列差异 |
|---|---|---:|---:|---:|---:|---:|
| [ADI-98218_seed_10086](ADI-98218_seed_10086/) | [p246](ADI-98218_seed_10086/0_initial_CIF/p246/parent/) | 36 | 22 | 9 | 0 | [13](ADI-98218_seed_10086/transformation_manifest.csv) |
| [h-NbBCII10](h-NbBCII10/) | [p602](h-NbBCII10/0_initial_CIF/p602/parent/) | 36 | 33 | 22 | 2 | [9](h-NbBCII10/transformation_manifest.csv) |

## 第 1–3 步输入与确认记录

24 个设计各有复合物和游离态。48 份第 1 步 CIF、48 份第 2 步 PDB 和 48 份第 3 步 LEaP 输入 PDB 均通过文件校验。第 3 步保留了第 2 步全部重原子坐标。第 4 步已完成，尚未进行能量最小化、MD 或 FEP，当前结果不能用于亲和力排序。

| Framework | 第 2 步 | 二硫键确认 | HIS 确认，pH 7.35 | 第 3 步输出 |
|---|---|---|---|---|
| ADI-98218_seed_10086 | [28 份 PDB](ADI-98218_seed_10086/2_pdb/stage2_handoff.csv) | [18 项](ADI-98218_seed_10086/2_pdb/disulfide_review.csv) · [29 条提醒](ADI-98218_seed_10086/2_pdb/disulfide_exceptions.csv) | [5 项](ADI-98218_seed_10086/3_leap_pdb/his_review.csv) · [S105H](ADI-98218_seed_10086/3_leap_pdb/HIS_RESULTS.md) | [28 份 LEaP PDB 索引](ADI-98218_seed_10086/3_leap_pdb/stage3_handoff.csv) |
| h-NbBCII10 | [20 份 PDB](h-NbBCII10/2_pdb/stage2_handoff.csv) | [14 项](h-NbBCII10/2_pdb/disulfide_review.csv) · [20 条提醒](h-NbBCII10/2_pdb/disulfide_exceptions.csv) | [5 项](h-NbBCII10/3_leap_pdb/his_review.csv) · [E105H](h-NbBCII10/3_leap_pdb/HIS_RESULTS.md) | [20 份 LEaP PDB 索引](h-NbBCII10/3_leap_pdb/stage3_handoff.csv) |

本轮由助手按授权代填四张主表的 G–I 列。`YES` 表示本批次采用这套建模选择，理由见各行备注。二硫键沿用预设配对。两个框架共评估 76 条 HIS 记录，其中 ADI 有 44 条，h-NbBCII10 有 32 条，均采用中性 HIE。D89 的碰撞、49 处 Sγ–Sγ 偏短和 [h-NbBCII10 的零占有率记录](h-NbBCII10/2_pdb/README.md) 仍需在后续建模中复查。E105H 相对常规 GLU⁻ 模板的侧链电荷变化为 +1 e。

第 1 步的筛选明细可查看 [ADI 逐个设计的去向](ADI-98218_seed_10086/1_ecto_CIF/sequence_selection.csv) 和 [h-NbBCII10 逐个设计的去向](h-NbBCII10/1_ecto_CIF/sequence_selection.csv)。`selected=1` 的设计各生成两支结构，`reason` 说明去留原因，`canonical_id` 指向同序列代表。第 2 步沿用这套筛选规则。

在仓库根目录运行 `./run_fep.sh ADI-98218_seed_10086 1 --all --select-only` 可从原件重查全部 H 链，只更新筛选表。将框架名换成 `h-NbBCII10` 即可检查另一组。

## 第 4 步建模结果

24 个设计的复合物与游离 VHH 已分别完成显式溶剂建模。运行使用云端 CPU 和 AmberTools 24.8，两个框架的程序与力场文件摘要相同。每个体系目录保存正式拓扑 `system.prmtop`、初始坐标 `system.inpcrd`、可视化结构 `solvated.pdb`、初始离子坐标、日志和文件校验记录。

| Framework | 复合物 + 游离态 | 逐结构核验 | 建模记录 | 复核定位 | 电荷改变的子代数 |
| --- | ---: | --- | --- | --- | ---: |
| [ADI-98218_seed_10086](ADI-98218_seed_10086/4_build/) | 14 + 14 | [28 份](ADI-98218_seed_10086/4_build/stage4_handoff.csv) | [汇总](ADI-98218_seed_10086/4_build/build_summary.csv) · [警告](ADI-98218_seed_10086/4_build/build_warnings.csv) | [短接触](ADI-98218_seed_10086/4_build/contact_review.csv) · [离子](ADI-98218_seed_10086/4_build/ion_review.csv) | 8 |
| [h-NbBCII10](h-NbBCII10/4_build/) | 10 + 10 | [20 份](h-NbBCII10/4_build/stage4_handoff.csv) | [汇总](h-NbBCII10/4_build/build_summary.csv) · [警告](h-NbBCII10/4_build/build_warnings.csv) | [短接触](h-NbBCII10/4_build/contact_review.csv) · [离子](h-NbBCII10/4_build/ion_review.csv) | 2 |

48 对拓扑和坐标均通过完整校验及 ParmEd 独立读回。`REVIEW` 表示有需要查看的警告，包括 PDB 末端改名、短接触和部分偏短的二硫键。两个框架的结果页分别列出了编号和距离。各子代在复合物与游离态中相对父本的电荷变化量一致。这里的 `4_build/ion_review.csv` 仅报告初始建模时的离子距离。第 10 步的补偿离子将另行筛选和确认。

## 第 0–11 步脚本

[ADI-98218_seed_10086 操作说明](ADI-98218_seed_10086/SCRIPTS.md) · [h-NbBCII10 操作说明](h-NbBCII10/SCRIPTS.md)

两支起始坐标均来自各设计的 RFD4 `generated.cif`。复合物保留 D/E/H，游离态只提取同一文件的 H。AF3 仅供追溯。按现有清单共 24 个代表设计、48 个体系端点。脚本按步骤手动调用，不会自动提交作业。

[ADI 的第 2 步](ADI-98218_seed_10086/2_pdb/README.md) 和 [h-NbBCII10 的第 2 步](h-NbBCII10/2_pdb/README.md) 均调用 [disulfide_review](disulfide_review/)。复合物和游离态独立测量，每个框架内的 CD3 按每对键统一确认，VHH 按设计和配对确认。`--suggest` 只生成三张复核表，`--check-review` 只读验表。确认通过后 `--run` 复用已有且核验一致的 PDB。

[ADI 的第 3 步](ADI-98218_seed_10086/3_leap_pdb/README.md) 和 [h-NbBCII10 的第 3 步](h-NbBCII10/3_leap_pdb/README.md) 均调用根目录的 [his_protonation](his_protonation/)。默认 pH 7.35，PROPKA 和 Reduce 分别评估每份含 HIS 的 PDB。在各自的 Framework 内，CD3 按链和位点统一确认，VHH 按设计和体系分别确认。复制项目时请保留同级的 `disulfide_review/` 和 `his_protonation/`。

两个框架的第 4 步共用根目录 [simulation_config.toml](simulation_config.toml) 和 [leap_build 建模及核查程序](leap_build/)。当前为 ff14SB、TIP3P、截角八面体水盒，缓冲 **14 Å**，电中和后另加 **0.154 mol/L NaCl**。本批结果可在各框架的 `4_build/` 查看 `build_summary.csv` 和 `build_warnings.csv`。详见 [ADI 建模入口](ADI-98218_seed_10086/4_build/) 和 [h-NbBCII10 建模入口](h-NbBCII10/4_build/)。

各项目第 3 步的 `his_details.csv` 和 `his_exceptions.csv` 保留逐结构证据和提示。`--check-review` 可只读检查确认表，`--status --verify-all` 可复核已生成的文件。无需重跑 `--suggest`。

| 父代 | 第 0 步 RFD4 复合物原件 | 第 1 步复合物 | 第 1 步游离态 |
|---|---|---|---|
| p246 | [generated.cif](ADI-98218_seed_10086/0_initial_CIF/p246/parent/generated.cif) | [D/E/H](ADI-98218_seed_10086/1_ecto_CIF/CD3-VHH/p246/parent/structure.cif) | [H](ADI-98218_seed_10086/1_ecto_CIF/VHH/p246/parent/structure.cif) |
| p602 | [generated.cif](h-NbBCII10/0_initial_CIF/p602/parent/generated.cif) | [D/E/H](h-NbBCII10/1_ecto_CIF/CD3-VHH/p602/parent/structure.cif) | [H](h-NbBCII10/1_ecto_CIF/VHH/p602/parent/structure.cif) |

## 第 5–9 步

两套 Framework 使用同一套 [MD 脚本与复核说明](md_workflow/README.md)，科学参数统一读取 [simulation_config.toml](simulation_config.toml)。第 5 步依次使用 10 和 2 kcal/(mol·Å²) 的主链约束，每轮最多 5000 步。第 6 步比较建模初态及两轮末态，复核表只列出异常端点。后续保持 200 ps 升温与 2 ns 分段 NPT，末态检查核对每一段的完成记录。当前仓库只提供这些阶段的脚本和模板。

## 第 10 步混合拓扑

[共用构建与验收逻辑](hybrid_topology/README.md) · [第 10 步参数](hybrid_config.toml) · [ADI 入口](ADI-98218_seed_10086/10_hybrid_topology/) · [h-NbBCII10 入口](h-NbBCII10/10_hybrid_topology/)

从本框架的 `transformation_manifest.csv` 选取比较。当前 22 条 A → B 转换对应 44 个构建任务，其中 10 条转换改变净电荷。预览可用现有第 4 步文件，正式构建须等待两端的第 9 步检查通过。每个任务沿用本支 A 的周期盒与溶剂，按实际突变生成配对和软核掩码，回读拓扑后分别核对两个物理端点。第 10 步尚未生成项目离子确认表、构建混合拓扑或运行窗口。

**净电荷变化时先确认离子。** 在各自框架第 10 步用 `--suggest` 读取本支 A 端第 8 步末段轨迹，排除形成稳定 Na⁺–Cl⁻ 配对的离子。按[离子确认说明](hybrid_topology/README.md#先确认体相离子)编辑 `10_hybrid_topology/ion_review.csv` 的 K–M 列，用 `--check-review` 只读核对。两支各自确认，缺少有效 `YES` 时不会开始构建。按当前清单预计 ADI 需 20 行，h-NbBCII10 需 4 行。

## 第 11 步 FEP 窗口

[统一参数](window_config.toml) · [采样和验收方法](window_sampling/README.md) · [ADI 示例](ADI-98218_seed_10086/11_window_eq_prod/README.md) · [h-NbBCII10 的 E105H](h-NbBCII10/11_window_eq_prod/README.md) · [文献与开源代码](window_sampling/REFERENCES.md)

本项目采用 **Amber 26 和配套 AmberTools**。在复合物和游离 VHH 中分别沿 A → B 做多窗口 FEP。PMEMD 直接读取本支的 Amber 拓扑和坐标。生产段保存全部 λ 状态的势能，后续第 12 步计划用 AmberTools 的 `edgembar` 做 MBAR 和相邻 BAR 交叉检查。目标量为 **ΔΔG_bind(B−A) = ΔG_CD3-VHH − ΔG_VHH**。不使用导数积分。两个框架采用相同的 [window_sampling](window_sampling/) 程序，变电荷路径使用 Amber 26 的软核控制和单侧平底约束。

第 11 步只读第 10 步交接结果。`--prepare` 只写第 11 步输入。`--validate` 调用 PMEMD 验证端点、离子移动和约束，通过后才可单独执行 `--run`。仓库目前只提供脚本，尚无实际端点验收或 FEP 结果。

## 在服务器上逐步检查

仓库根目录的 [server.env](server.env) 统一管理主机信息、Amber、Python、程序路径、显卡和 CPU 并发。[run_fep.sh](run_fep.sh) 每次只调用一个 Framework 的一个阶段，直接在本机运行。以下例子均不启动模拟。

```bash
./run_fep.sh doctor
./run_fep.sh ADI-98218_seed_10086 0 --kept --check-only
./run_fep.sh h-NbBCII10 1 --all --status --verify-all
./run_fep.sh ADI-98218_seed_10086 2 --design p246_f015_rep3 --dry-run
./run_fep.sh h-NbBCII10 5 --all --gpus 0,2,4,6 --jobs 4 --dry-run
./run_fep.sh ADI-98218_seed_10086 10 --comparison p246__to__p246_f025_rep11 --dry-run
./run_fep.sh h-NbBCII10 10 --all --dry-run
./run_fep.sh ADI-98218_seed_10086 11 --comparison p246__to__p246_f015_rep11 --dry-run
./run_fep.sh h-NbBCII10 11 --comparison p602__to__p602_f035_rep11 --dry-run
```

- 在新机器上复制 `server.env` 为 `server.local.env`，只修改本地副本。也可用 `FEP_CONFIG=/path/to/custom.env` 指定整份配置。三者优先级为显式路径、本地副本、仓库默认值。环境变量可覆盖默认值。
- 当前配置为用户提供的 8 张 RTX PRO 6000、Amber 26 和 Python 3.12 环境。首次使用先运行 `doctor` 检查路径、Gemmi、NumPy、ParmEd 和显卡信息。该命令不执行 PMEMD，不验证二进制的实际计算性能。核验轨迹需要 netCDF4 或支持经典 NetCDF 的 SciPy。若环境缺少依赖，依照各项目的 `requirements.txt` 安装。
- 第 5、7、8、11 步使用 CUDA。默认按可见 GPU 自动识别卡数，可以用 `FEP_GPU_IDS` 限定卡号。`--gpus` 只能缩小允许范围。启动前跳过显存或利用率超过配置阈值的卡。每卡一次运行一个端点、验证任务或窗口，已有完成记录的任务先核对再跳过。
- 第 3 步的 `--suggest` 以及第 4、6、9 步的 CPU 并发由服务器配置中的 `FEP_CPU_JOBS` 指定，可通过 `--jobs` 调整。第 10 步按 A 端和支路分组，`FEP_HYBRID_JOBS` 默认为 1。其他 CPU 阶段默认顺序处理。第 1–11 步均支持只读 `--status`。第 11 步把验证和正式采样分开调用。

## 检查一个设计

1. 从各项目的 `design_manifest.csv` 按 `design_id` 查原始样本及对应的 `canonical_id`。第 0 步保留所有样本的独立记录。
2. 在第 1–9 步的 `CD3-VHH` 和 `VHH` 目录下，按 `endpoint_subdir` 找到复合物和游离态各自的端点。
3. 从 `transformation_manifest.csv` 选择比较。在第 10–12 步按 `relative_dir` 找两条路径，最后到第 13 步查看汇总。

三个比较分区分别支持父代间、父子代间和子代间比较。每个 Framework 本轮只纳入一个父代，因此仅登记父子代比较。跨家族或跨 Framework 的相对值需要共同参考或经过验证的连接路径才能比较。

## 数据来源

两个 Framework 使用相同的 [CD3 抗原参考结构](https://github.com/RowanChen06/FEP_CD3-VHH/blob/3ab36d93515b98c5f17472a436124c6dfecec88b/0_initial_CIF/CD3_ecto_D22-105_E23-126.cif)。VHH 结构来自 [RFD4 归档 9b10d7a](https://github.com/RowanChen06/rfd4-CD3-VHH/tree/9b10d7aba4052eac8589577569c7fe4e6f0abd83)。第 0 步共存放 74 个设计的 222 份实体 CIF，另有两份 CD3 参考文件。每个设计的 README 同时给出本地链接和固定版本的上游链接。`structure_sources.csv` 记录路径和 SHA-256。空目录以 `.gitkeep` 保留。
