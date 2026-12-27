# FEP_CD3-VHH

每个 Framework 独立管理 CD3–VHH 复合物和游离 VHH。点选项目名可查看 0–13 步目录、结构来源和每组比较的入口。

| Framework | 父代 | 子代总数 | RFD4 保留 | 与父代同序列 | 额外重复 | 待评估的序列差异 |
|---|---|---:|---:|---:|---:|---:|
| [ADI-98218_seed_10086](ADI-98218_seed_10086/) | [p246](ADI-98218_seed_10086/0_initial_CIF/p246/parent/) | 36 | 22 | 9 | 0 | [13](ADI-98218_seed_10086/transformation_manifest.csv) |
| [h-NbBCII10](h-NbBCII10/) | [p602](h-NbBCII10/0_initial_CIF/p602/parent/) | 36 | 33 | 22 | 2 | [9](h-NbBCII10/transformation_manifest.csv) |

**当前待办**　先查看 ADI [二硫键确认表](ADI-98218_seed_10086/2_pdb/disulfide_review.csv) 和 [29 条距离提醒](ADI-98218_seed_10086/2_pdb/disulfide_exceptions.csv)。4 个 CD3 配对和 14 个 VHH 设计共 18 项待确认。完整测量见 [84 条逐结构明细](ADI-98218_seed_10086/2_pdb/disulfide_details.csv)。

**当前进度**　第 0–9 步脚本已就绪。第 0 步保存原始结构，第 1 步保存复合物和游离态 CIF，[ADI 第 2 步](ADI-98218_seed_10086/2_pdb/) 的 28 份 PDB 及编号表已生成并校验。ADI 第 3 步的 [HIS 建议表](ADI-98218_seed_10086/3_leap_pdb/his_review.csv) 已生成，正等待人工确认，见 [S105H 复核结果](ADI-98218_seed_10086/3_leap_pdb/HIS_RESULTS.md)。尚未生成 LEaP PDB。ADI 第 4–9 步及 h-NbBCII10 第 2–9 步尚未执行。去重仅在同一父代的保留样本内按 VHH 的 H 链序列进行。尚未运行 MD 或 FEP，表中没有亲和力结论。

第 1 步的筛选明细可查看 [ADI 逐个设计的去向](ADI-98218_seed_10086/1_ecto_CIF/sequence_selection.csv) 和 [h-NbBCII10 逐个设计的去向](h-NbBCII10/1_ecto_CIF/sequence_selection.csv)。`selected=1` 的设计各生成两支结构，`reason` 说明去留原因，`canonical_id` 指向同序列代表。第 2 步沿用这套筛选规则。

在仓库根目录运行 `./run_fep.sh ADI-98218_seed_10086 1 --all --select-only` 可从原件重查全部 H 链，只更新筛选表。将框架名换成 `h-NbBCII10` 即可检查另一组。

## 第 0–9 步脚本

[ADI-98218_seed_10086 操作说明](ADI-98218_seed_10086/SCRIPTS.md) · [h-NbBCII10 操作说明](h-NbBCII10/SCRIPTS.md)

两支起始坐标均来自各设计的 RFD4 `generated.cif`。复合物保留 D/E/H，游离态只提取同一文件的 H。AF3 仅供追溯。按现有清单共 24 个代表设计、48 个体系端点。脚本按步骤手动调用，不会自动提交作业。

[ADI 的第 2 步](ADI-98218_seed_10086/2_pdb/README.md) 和 [h-NbBCII10 的第 2 步](h-NbBCII10/2_pdb/README.md) 均调用 [disulfide_review](disulfide_review/)。复合物和游离态独立测量，每个框架内的 CD3 按每对键统一确认，VHH 按设计和配对确认。`--suggest` 只生成三张复核表，`--check-review` 只读验表。确认通过后 `--run` 复用已有且核验一致的 PDB。

[ADI 的第 3 步](ADI-98218_seed_10086/3_leap_pdb/README.md) 和 [h-NbBCII10 的第 3 步](h-NbBCII10/3_leap_pdb/README.md) 均调用根目录的 [his_protonation](his_protonation/)。默认 pH 7.35，PROPKA 和 Reduce 分别评估每份含 HIS 的 PDB。在各自的 Framework 内，CD3 按链和位点统一确认，VHH 按设计和体系分别确认。复制项目时请保留同级的 `disulfide_review/` 和 `his_protonation/`。

ADI 的 HIS 复核另有 [5 行主表](ADI-98218_seed_10086/3_leap_pdb/his_review.csv)。[异常清单](ADI-98218_seed_10086/3_leap_pdb/his_exceptions.csv) 和 [逐结构明细](ADI-98218_seed_10086/3_leap_pdb/his_details.csv) 只供复核。`--suggest` 生成建议，`--check-review` 只读检查，确认完成后才可另行使用 `--run`。

| 父代 | 第 0 步 RFD4 复合物原件 | 第 1 步复合物 | 第 1 步游离态 |
|---|---|---|---|
| p246 | [generated.cif](ADI-98218_seed_10086/0_initial_CIF/p246/parent/generated.cif) | [D/E/H](ADI-98218_seed_10086/1_ecto_CIF/CD3-VHH/p246/parent/structure.cif) | [H](ADI-98218_seed_10086/1_ecto_CIF/VHH/p246/parent/structure.cif) |
| p602 | [generated.cif](h-NbBCII10/0_initial_CIF/p602/parent/generated.cif) | [D/E/H](h-NbBCII10/1_ecto_CIF/CD3-VHH/p602/parent/structure.cif) | [H](h-NbBCII10/1_ecto_CIF/VHH/p602/parent/structure.cif) |

## 在服务器上逐步检查

仓库根目录的 [server.env](server.env) 统一管理主机信息、Amber、Python、程序路径、显卡和 CPU 并发。[run_fep.sh](run_fep.sh) 每次只调用一个 Framework 的一个阶段，直接在本机运行。以下例子均不启动模拟。

```bash
./run_fep.sh doctor
./run_fep.sh ADI-98218_seed_10086 0 --kept --check-only
./run_fep.sh h-NbBCII10 1 --all --status --verify-all
./run_fep.sh ADI-98218_seed_10086 2 --design p246_f015_rep3 --dry-run
./run_fep.sh h-NbBCII10 5 --all --gpus 0,2,4,6 --jobs 4 --dry-run
```

- 在新机器上复制 `server.env` 为 `server.local.env`，只修改本地副本。也可用 `FEP_CONFIG=/path/to/custom.env` 指定整份配置。三者优先级为显式路径、本地副本、仓库默认值。环境变量可覆盖默认值。
- 当前配置为用户提供的 8 张 RTX PRO 6000、Amber 26 和 Python 3.12 环境。首次使用先运行 `doctor` 检查路径、Gemmi 和显卡信息。该命令不执行 PMEMD，不验证二进制的实际计算性能。若环境缺少 Gemmi，依照各项目的 `requirements.txt` 安装。
- 第 5、7、8 步使用 CUDA。默认卡号为 0–7，换机可将 `FEP_GPU_IDS` 改为 `auto` 或指定列表。`--gpus` 只能缩小允许范围。启动前跳过显存或利用率超过配置阈值的卡。每卡一次运行一个独立端点，已有完成记录的任务先核对再跳过。
- 第 3 步的 `--suggest` 以及第 4 和 6 步默认同时处理最多 4 个 CPU 任务，可通过 `--jobs` 调整。其他 CPU 阶段默认顺序处理。第 1–8 步均支持 `--status`。改为 `--run` 后，脚本才会实际处理对应阶段。

## 检查一个设计

1. 从各项目的 `design_manifest.csv` 按 `design_id` 查原始样本及对应的 `canonical_id`。第 0 步保留所有样本的独立记录。
2. 在第 1–9 步的 `CD3-VHH` 和 `VHH` 目录下，按 `endpoint_subdir` 找到复合物和游离态各自的端点。
3. 从 `transformation_manifest.csv` 选择比较。在第 10–12 步按 `relative_dir` 找两条路径，最后到第 13 步查看汇总。

三个比较分区分别支持父代间、父子代间和子代间比较。每个 Framework 本轮只纳入一个父代，因此仅登记父子代比较。跨家族或跨 Framework 的相对值需要共同参考或经过验证的连接路径才能比较。

## 数据来源

两个 Framework 使用相同的 [CD3 抗原参考结构](https://github.com/RowanChen06/FEP_CD3-VHH/blob/3ab36d93515b98c5f17472a436124c6dfecec88b/0_initial_CIF/CD3_ecto_D22-105_E23-126.cif)。VHH 结构来自 [RFD4 归档 9b10d7a](https://github.com/RowanChen06/rfd4-CD3-VHH/tree/9b10d7aba4052eac8589577569c7fe4e6f0abd83)。第 0 步共存放 74 个设计的 222 份实体 CIF，另有两份 CD3 参考文件。每个设计的 README 同时给出本地链接和固定版本的上游链接。`structure_sources.csv` 记录路径和 SHA-256。空目录以 `.gitkeep` 保留。
