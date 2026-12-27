# 第 3 步 · HIS 质子化复核

[运行入口](prepare_leap_pdb.py) 通过本目录的 [review_his.py](review_his.py) 读取当前 Framework 的转化清单和第 2 步位点映射。[根目录子程序](../../his_protonation/) 独立分析每份 PDB，随后按调用层声明的链分组。同一 Framework 内的 CD3 位点统一确认，VHH 位点按设计和体系单独确认。

**本轮完成 28 份 LEaP 输入 PDB。** 每份都沿用第 2 步重原子坐标。15 份含 HIS，另 13 份游离 VHH 不含 HIS。共 44 条 HIS 记录，主表 5 项由助手按授权代填，均在 pH 7.35 下采用 HIE。

[主表](his_review.csv) · [异常与提示 30 条](his_exceptions.csv) · [逐结构明细 57 行](his_details.csv) · [S105H 和 CD3 的判读依据](HIS_RESULTS.md) · [逐文件检查表](stage3_handoff.csv)

| 主表行号 | 位点 | 预测 pKa | 本次选择 |
|---|---|---|---|
| 2 | CD3 D89 | 3.04–3.23 | 固定环朝向的 14 个复合物均得到 HIE，仍有碰撞 |
| 3 | CD3 E61 | 5.48–5.62 | 14 份均为 HIE |
| 4 | CD3 E81 | 6.53–6.63 | 14 份均为 HIE，保留接近 pH 的提示 |
| 5、6 | `p246_f025_rep11` 的 S105H | 5.62 / 5.90 | 复合物和游离态分别评估，均取 HIE |

## 按设计查看 LEaP 输入

| 设计 | H 链变化 | CD3–VHH | VHH | 相对父代侧链 Δq（e） |
|---|---|---|---|---:|
| p246 | 父代 | [复合物](CD3-VHH/p246/parent/leap.pdb) | [游离态](VHH/p246/parent/leap.pdb) | 0 |
| p246_f015_rep3 | S27N S28N | [复合物](CD3-VHH/p246/offspring/f015_rep3/leap.pdb) | [游离态](VHH/p246/offspring/f015_rep3/leap.pdb) | 0 |
| p246_f015_rep11 | S27T | [复合物](CD3-VHH/p246/offspring/f015_rep11/leap.pdb) | [游离态](VHH/p246/offspring/f015_rep11/leap.pdb) | 0 |
| p246_f025_rep1 | I51V D58N | [复合物](CD3-VHH/p246/offspring/f025_rep1/leap.pdb) | [游离态](VHH/p246/offspring/f025_rep1/leap.pdb) | +1 |
| p246_f025_rep2 | S27D S56D | [复合物](CD3-VHH/p246/offspring/f025_rep2/leap.pdb) | [游离态](VHH/p246/offspring/f025_rep2/leap.pdb) | -2 |
| p246_f025_rep5 | S30D D31S | [复合物](CD3-VHH/p246/offspring/f025_rep5/leap.pdb) | [游离态](VHH/p246/offspring/f025_rep5/leap.pdb) | 0 |
| p246_f025_rep7 | S27D S105D | [复合物](CD3-VHH/p246/offspring/f025_rep7/leap.pdb) | [游离态](VHH/p246/offspring/f025_rep7/leap.pdb) | -2 |
| p246_f025_rep8 | S27T S28D T102S S105N | [复合物](CD3-VHH/p246/offspring/f025_rep8/leap.pdb) | [游离态](VHH/p246/offspring/f025_rep8/leap.pdb) | -1 |
| p246_f025_rep11 | S56T S105H | [复合物](CD3-VHH/p246/offspring/f025_rep11/leap.pdb) | [游离态](VHH/p246/offspring/f025_rep11/leap.pdb) | 0 |
| p246_f035_rep5 | S27N S105D | [复合物](CD3-VHH/p246/offspring/f035_rep5/leap.pdb) | [游离态](VHH/p246/offspring/f035_rep5/leap.pdb) | -1 |
| p246_f035_rep8 | S27D S28T | [复合物](CD3-VHH/p246/offspring/f035_rep8/leap.pdb) | [游离态](VHH/p246/offspring/f035_rep8/leap.pdb) | -1 |
| p246_f035_rep9 | S27D D31S | [复合物](CD3-VHH/p246/offspring/f035_rep9/leap.pdb) | [游离态](VHH/p246/offspring/f035_rep9/leap.pdb) | 0 |
| p246_f035_rep10 | S27N T52D G54A S56W Y99L T102N | [复合物](CD3-VHH/p246/offspring/f035_rep10/leap.pdb) | [游离态](VHH/p246/offspring/f035_rep10/leap.pdb) | -1 |
| p246_f035_rep11 | S27D D31S A103S S105D | [复合物](CD3-VHH/p246/offspring/f035_rep11/leap.pdb) | [游离态](VHH/p246/offspring/f035_rep11/leap.pdb) | -1 |

[检查表](stage3_handoff.csv) 的路径相对于本 Framework 根目录。`PASS` 表示文件、坐标、模板和确认记录一致。每个 `leap.pdb` 旁有 `templates.csv`、`his_decisions.json` 和 `leap_pdb.complete.json`。第 4 步已读取这些输入完成建模，见[第 4 步逐结构核验](../4_build/stage4_handoff.csv)。

上表与 `vhh_sidechain_delta_charge_e` 均只比较 VHH 侧链。按 ASP、GLU 各 −1，LYS、ARG 各 +1，HIE 和 CYX 为 0 统计，不含端基、抗原及离子。两支的变化量一致，非零项在后续设计 FEP 路径时需单独考虑。[第 2 步几何提醒](../2_pdb/README.md) 仍然适用。

## 填写方式

| 主表位置 | 操作 |
|---|---|
| F · `suggested_state` | 只读。共享位点若证据有冲突，可能留空 |
| G · `manual_state` | 接受 F 时留空。要覆盖 F 或 F 为空时，填 `HID`、`HIE` 或 `HIP` |
| H · `confirmed` | 每项复核完成后将 `PENDING` 改为 `YES`。不确定时保留 `PENDING` |
| I · `note` | 可选。记录证据、理由或疑问 |

只编辑 `his_review.csv` 的 G、H、I 三列，保存为 UTF-8 CSV。不要将逐结构明细或旧版表格覆盖到主表。其余列、`his_details.csv`、`his_exceptions.csv` 和 `his_evidence/` 用于只读校验。请将三张表与证据一起归档。

- **CD3 的 D、E 链**按链名和 PDB 编号分组。每个 `SHARED` 决定覆盖 `n_structures` 个复合物，游离 VHH 不继承抗原模板。按 `decision_id` 可找到全部成员及其原始证据。
- **VHH 的 H 链**按设计、体系、链名、编号分别列出。多个 HIS 各有独立行。复合物同时包含抗原和 VHH 的 HIS 时，按各自的规则处理。对照两支的 pKa、局部接触和候选，当前固定微观态 FEP 要求同一设计两支对应的 H 链 HIS 最终模板一致。
- **异常和共性警告**列在 `his_exceptions.csv`。筛选 `exception_kind=STRUCTURE_EXCEPTION` 定位少数结构的偏离，`SITE_WARNING` 和 `INDIVIDUAL_REVIEW` 分别提示共享位点与单独位点的风险。这里无需再确认。如某个结构有充分理由采用不同抗原状态，先保留该统一位点为 `PENDING`，单独评估微观态对自由能比较的影响。

## 只读验表

以下命令都从仓库根目录运行。确认表存在后可随时检查。待确认、候选缺失且未手填、两支模板冲突或来源不符时会报告并以非零状态退出。检查不调用 PROPKA、Reduce 或 LEaP。

```bash
./run_fep.sh ADI-98218_seed_10086 3 --all --check-review --ph 7.35 --verify-all
```

## 生成或更新建议

第 2 步的两支都需要有 `system.pdb`、`residue_map.csv` 和 `pdb.complete.json`。在 [server.env](../../server.env) 或本地配置中核对 `PROPKA`、`REDUCE`、`REDUCE_HET_DICT`、`FEP_HIS_PH`。仅生成建议时需要外部程序。改变工具依赖后可更新 `FEP_HIS_TOOL_TAG`。

```bash
./run_fep.sh ADI-98218_seed_10086 3 --all --suggest --ph 7.35 --jobs 4
```

`--all` 从[转化清单](../transformation_manifest.csv) 读取去重的比较端点，跳过取消或停用的行。推荐先评估完整清单再复核。只用 `--design ID` 更新时保留其他成员。若已填写的决定因成员、输入或证据变化而失效，程序会保护原表，需另行归档后更新。即使指定 `--system`，建议与确认仍检查两支。无 HIS 的体系在明细记为 `NO_HIS`，无需人工操作。

## 生成与复查 LEaP PDB

本批次可从仓库根目录执行 `./run_fep.sh ADI-98218_seed_10086 3 --all --status --verify-all` 只读核查。首次写出使用 `--run`。脚本先核验所选设计两支的原始文件、pH、位点与全部决定，再将手填值或已确认的候选写入对应体系。单独指定 `--system` 时只写选中的分支。首次建议、验表及以后使用的 pH 需要一致。

`leap.pdb` 使用第 2 步重原子坐标及原有二硫键，沿用 CYX、NME 和甲基标签处理。Reduce 坐标只用于查看证据。`templates.csv` 列出模板变化，`his_decisions.json` 记录决定编号、源 PDB 摘要、pH 和实际状态。后续拓扑校验会核对这些状态。更改已有模板前，请先归档对应端点和依赖它的结果。
