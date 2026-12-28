# CD3–VHH 相对结合自由能

用 Amber 26 的多窗口 FEP 比较同一框架内两个 VHH 与 CD3 的结合自由能。复合物和游离态分别做 A → B 转换，按下式相减。

**ΔΔG_bind(B−A) = ΔG_CD3–VHH(A→B) − ΔG_VHH(A→B)**

在同一参考态下，负值表示 B 结合更有利。两个框架的父代不同，不能直接用各自的 ΔΔG 给全部子代排序。

| 框架 | 父代 | 保留子代 / 全部 | 去重后比较 | 其中变电荷 | 已建模体系 |
|---|---|---:|---:|---:|---:|
| [ADI-98218_seed_10086](ADI-98218_seed_10086/) | [p246](ADI-98218_seed_10086/0_initial_CIF/p246/parent/) | 22 / 36 | [13](ADI-98218_seed_10086/transformation_manifest.csv) | 8 | [28](ADI-98218_seed_10086/4_build/stage4_handoff.csv) |
| [h-NbBCII10](h-NbBCII10/) | [p602](h-NbBCII10/0_initial_CIF/p602/parent/) | 33 / 36 | [9](h-NbBCII10/transformation_manifest.csv) | 2 | [20](h-NbBCII10/4_build/stage4_handoff.csv) |

**当前进度**　仓库保存了第 0–4 步的结构和建模记录。第 5–11 步已有脚本，尚无项目采样或亲和力结果。第 12–13 步预留给自由能分析和汇总。

## 在仓库根目录检查环境

**Pro 6000 直接用默认配置。** 两个框架共用 [server.env](server.env)。[入口脚本](run_fep.sh)显式激活 `amber26`，由 Conda 钩子加载一次 `amber.sh`。不需要运行 `setup`。

```bash
./run_fep.sh doctor --strict          # 核对主机、8 卡、Amber、Python 依赖和参数
./run_fep.sh doctor --his --strict    # 需重新生成 HIS 建议时，单独核对原工具版本
```

普通 `doctor` 提醒规格差异，`--strict` 将差异视为失败。体检不会启动模拟。卡数按系统实际可见范围、指定卡号和负载决定，每卡一个任务。详见[项目依赖](ADI-98218_seed_10086/requirements.txt)和 [HIS 工具安装](his_protonation/README.md)。

**换服务器时**，先用[准备脚本](prepare_environment.py)预览。若新环境激活时会自动加载 Amber，保留 `--conda-sh`。否则去掉这一项，入口会直接加载新安装的 `amber.sh`。

```bash
./run_fep.sh setup --amberhome /opt/amber26 --conda-prefix /opt/conda/envs/amber26 \
  --conda-sh /opt/conda/etc/profile.d/conda.sh --gpu-ids auto --cpu-jobs 4 --dry-run
```

改成实际路径，去掉 `--dry-run` 生成 `server.local.env`，再运行 `./run_fep.sh doctor`。脚本不安装软件、不覆盖旧文件。本机配置不提交到 Git，显式指定的 `FEP_CONFIG` 优先。复制整个目录时留意旧的本机配置。

## 检查项目和预览任务

```bash
fw=ADI-98218_seed_10086            # 或 h-NbBCII10
./run_fep.sh "$fw" 0 --kept --check-only
./run_fep.sh "$fw" 4 --all --status --verify-all
./run_fep.sh "$fw" 5 --all --dry-run
./run_fep.sh "$fw" 11 --all --dry-run
```

以上命令只检查环境、文件和计划。每次调用只处理一个阶段。第 0–9 步用 `--design ID` 选设计，第 10–11 步用 `--comparison ID` 选比较。`--all` 选择该阶段全部独立任务。第 0 步用 `--kept` 可同时核查同序列的保留子代。

## 计算流程

| 步骤 | 操作和判断依据 |
|---|---|
| 0–1 原件与筛选 | 从 [RFD4](https://github.com/RowanChen06/rfd4-CD3-VHH/tree/9b10d7aba4052eac8589577569c7fe4e6f0abd83) 的 `generated.cif` 取 D/E/H 作为复合物、H 作为游离态。AF3 仅供对照。第 1 步在每个父代内按完整 H 链去重。 |
| 2 [二硫键](disulfide_review/) | 每份结构测 Sγ–Sγ 距离。CD3 按键统一确认，VHH 按设计确认。 |
| 3 [HIS](his_protonation/) | pH 7.35 下逐份 PDB 结合 PROPKA 和 Reduce 判断。CD3 按位点确认，VHH 分两支复核。 |
| 4 [显式溶剂建模](leap_build/) | ff14SB、TIP3P、14 Å 水盒缓冲，先中和再加 0.154 mol/L NaCl。 |
| 5–9 [物理端点](md_workflow/) | 两轮最小化、复核、升温、NPT、末态检查。第 6 步异常须说明理由，第 9 步须通过。 |
| 10 [混合拓扑](hybrid_topology/) | 两支分别沿用 A 端溶剂盒。净电荷变化时，从各自的 NPT 末段筛选并确认补偿离子。 |
| 11 [FEP 窗口](window_sampling/) | `--prepare` 写输入，`--validate` 启动端点与离子测试，通过后另用 `--run` 采样。保存全 λ 势能供后续 MBAR 分析。 |

第 1 步用 `./run_fep.sh "$fw" 1 --all --select-only` 只更新筛选表，改用 `--run` 才生成两支 CIF。第 2、3 步已有确认表，可直接用 `--check-review` 核对。新建批次或处理第 10 步变电荷转换时，依次执行 `--suggest`、编辑主表、`--check-review`，确认无误后再执行 `--run`。

[建模与 MD 参数](simulation_config.toml) · [混合拓扑参数](hybrid_config.toml) · [窗口参数](window_config.toml) · [文献与代码](window_sampling/REFERENCES.md)
