# CD3–VHH 相对结合自由能

用 Amber 26 的多窗口 FEP 比较同一框架内两个 VHH 与 CD3 的结合自由能。复合物和游离态分别做 A → B 转换，按下式相减。

**ΔΔG_bind(B−A) = ΔG_CD3–VHH(A→B) − ΔG_VHH(A→B)**

在同一参考态下，负值表示 B 结合更有利。若参考父代不同，不能直接用各自的 ΔΔG 给子代跨组排序。

## 框架与进度

下表记录已有批次。用 `./run_fep.sh --list-frameworks` 查看本项目已登记的框架。

| 框架 | 父代 | 保留子代 / 全部 | 去重后比较 | 其中变电荷 | 已建模体系 |
|---|---|---:|---:|---:|---:|
| [ADI-98218_seed_10086](ADI-98218_seed_10086/) | [p246](ADI-98218_seed_10086/0_initial_CIF/p246/parent/) | 22 / 36 | [13](ADI-98218_seed_10086/transformation_manifest.csv) | 8 | [28](ADI-98218_seed_10086/4_build/stage4_handoff.csv) |
| [h-NbBCII10](h-NbBCII10/) | [p602](h-NbBCII10/0_initial_CIF/p602/parent/) | 33 / 36 | [9](h-NbBCII10/transformation_manifest.csv) | 2 | [20](h-NbBCII10/4_build/stage4_handoff.csv) |

[ADI 构建前进度](ADI-98218_seed_10086/README.md#构建前进度)按设计列出复合物和游离态、待复核项及原始记录。第 4 步的建模数只统计物理端点。混合拓扑要在第 9 步末态通过、第 10 步侧链和溶剂复核完成后构建。第 12–13 步预留给自由能分析和汇总。

## 共享配置和启动入口

项目下各框架从 [config/](config/) 读取计算参数，通过根目录的 [run_fep.sh](run_fep.sh) 调用各阶段。第 4 步每个端点内的同名 TOML 是建模时的快照，请保留原件。

| 文件 | 用途 |
|---|---|
| [simulation_config.toml](config/simulation_config.toml) | 第 4–9 步建模、最小化、升温、NPT 和端点复核 |
| [hybrid_config.toml](config/hybrid_config.toml) | 第 10 步侧链、普通离子、移水、补偿离子和混合拓扑 |
| [window_config.toml](config/window_config.toml) | 第 11 步 λ 窗口、局部弛豫、端点验证、采样和能量输出 |
| [environment/server.env](environment/server.env) | Pro 6000 硬件、Amber 程序路径、选卡和并发 |

## 在仓库根目录检查环境

Pro 6000 使用默认配置。入口显式激活 `amber26`，由 Conda 钩子加载一次 `amber.sh`。下列命令不启动模拟。

```bash
./run_fep.sh doctor --strict    # 核对主机、显卡、软件和三个参数文件
./run_fep.sh setup --his        # 只查看第 3 步需要补装的工具
```

普通 `doctor` 提醒规格差异，`--strict` 将差异视为失败。显卡按可见范围、指定卡号和负载选择，每卡一个任务。详见[项目依赖](environment/requirements.txt)和 [HIS 工具安装](his_protonation/README.md)。

**换服务器时**，用[准备脚本](environment/prepare_environment.py)预览路径。若激活环境时会自动加载 Amber，保留 `--conda-sh`。否则去掉这一项，入口会直接加载新安装的 `amber.sh`。

```bash
./run_fep.sh setup --amberhome /opt/amber26 --conda-prefix /opt/conda/envs/amber26 \
  --conda-sh /opt/conda/etc/profile.d/conda.sh --user-tools "$HOME/.local/share/fep-vhh/amber26-py312" \
  --gpu-ids auto --cpu-jobs 4 --dry-run
```

改成实际路径，去掉 `--dry-run` 生成 `environment/server.local.env`，再运行 `./run_fep.sh doctor`。本机配置不会提交到 Git，也不会覆盖旧文件。读取顺序为显式 `FEP_CONFIG`、`environment/server.local.env`、旧根目录的 `server.local.env`。未指定的值由 `environment/server.env` 提供。

## 检查项目和预览任务

```bash
./run_fep.sh --list-frameworks
fw=ADI-98218_seed_10086            # 示例，换成上面列出的目标目录名
./run_fep.sh "$fw" 0 --kept --check-only
./run_fep.sh "$fw" 4 --all --status --verify-all
./run_fep.sh "$fw" 5 --all --dry-run
./run_fep.sh "$fw" 11 --all --dry-run
```

以上命令只检查环境、文件和计划。每次调用只处理一个阶段。第 0–9 步用 `--design ID` 选设计，第 10–11 步用 `--comparison ID` 选比较。`--all` 选择该阶段全部独立任务。第 0 步用 `--kept` 可同时核查同序列的保留子代。

## 加入新框架

1. 在仓库根目录新建框架目录，沿用各阶段的脚本、输入模板和框架内的 Python 模块。不要复制其他框架的确认表、完成记录或计算结果。
2. 在新目录准备 `design_manifest.csv`、`transformation_manifest.csv` 和 `0_initial_CIF/structure_sources.csv`，按索引放入 RFD4 原件和 CD3 参考结构。每个父代用独立的 `parent_id`，比较方向和目录由转化清单指定。
3. 入口按一级目录内的 `design_manifest.csv` 发现框架，无需添加名称列表。先运行上面的列目录和第 0 步检查，再按阶段处理。第 4 步的状态检查适用于已有建模结果的批次。

当前流程按 CD3 的 D/E 链和 VHH 的 H 链读取结构，按各设计的 H 链长度编号。若链定义不同或 H 链的 Cys 数量不等于 2，需先复核链映射或二硫键规则。

## 计算流程

| 步骤 | 操作和判断依据 |
|---|---|
| 0–1 原件与筛选 | 从 [RFD4](https://github.com/RowanChen06/rfd4-CD3-VHH/tree/9b10d7aba4052eac8589577569c7fe4e6f0abd83) 的 `generated.cif` 取 D/E/H 作为复合物、H 作为游离态。AF3 仅供对照。第 1 步在每个父代内按完整 H 链去重。 |
| 2 [二硫键](disulfide_review/) | 每份结构测 Sγ–Sγ 距离。CD3 按键统一确认，VHH 按设计确认。 |
| 3 [HIS](his_protonation/) | pH 7.35 下逐份 PDB 结合 PROPKA 和 Reduce 判断。CD3 按位点确认，VHH 分两支复核。 |
| 4 [显式溶剂建模](leap_build/) | ff14SB、TIP3P、14 Å 水盒缓冲，先中和再加 0.154 mol/L NaCl。 |
| 5–9 [物理端点](md_workflow/) | 两轮主链约束最小化、复核、升温、NPT、末态检查。第 6 步复核 `min2.rst7`，只有 `PASS` 或 `APPROVED` 可升温。可按端点[追加 NPT 并确认末态](md_workflow/#可选续跑与末态确认)，第 9 步须通过。 |
| 10 [混合拓扑](hybrid_topology/) | 依次确认侧链、普通离子、水和必要的补偿离子。两端共享 A 的水盒，水数不变。 |
| 11 [FEP 窗口](window_sampling/) | `--prepare` 写输入，`--validate` 联合弛豫局部侧链与水并验证端点和离子。`--run` 对各 λ 独立最小化、平衡和采样。保存全 λ 势能供后续 MBAR 分析。 |

第 1 步用 `./run_fep.sh "$fw" 1 --all --select-only` 只更新筛选表，改用 `--run` 才生成两支 CIF。第 2、3 步已有确认表，可直接用 `--check-review` 核对。第 10 步依次执行 `--suggest-sidechains`、人工确认、`--check-sidechains`、`--suggest-solvent-ions`、人工确认、`--check-solvent-ions`、`--suggest`、人工确认、`--check-review`，通过后再 `--run`。第 10、11 步使用相同 `--batch`，默认写入各阶段的 `batches/sidechain_v1/`。旧批次的确认和拓扑不能直接用于新批次。

[文献与代码](window_sampling/REFERENCES.md)
