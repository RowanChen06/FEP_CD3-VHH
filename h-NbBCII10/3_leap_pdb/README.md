# 第 3 步 · HIS 质子化复核

[运行入口](prepare_leap_pdb.py) 通过本目录的 [review_his.py](review_his.py) 读取当前 Framework 的转化清单和第 2 步位点映射。[根目录子程序](../../his_protonation/) 独立分析每份 PDB，随后按调用层声明的链分组。同一 Framework 内的 CD3 位点统一确认，VHH 位点按设计和体系单独确认。

**当前只接入脚本。** 本 Framework 按当前清单有 9 组比较，涉及 10 个设计、20 份待评估的 PDB。须先完成本项目第 2 步，再生成本项目独立的建议和确认表。其他 Framework 的位点清单、候选和人工选择均不在这里使用。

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
./run_fep.sh h-NbBCII10 3 --all --check-review --ph 7.35 --verify-all
```

## 生成或更新建议

第 2 步的两支都需要有 `system.pdb`、`residue_map.csv` 和 `pdb.complete.json`。在 [server.env](../../server.env) 或本地配置中核对 `PROPKA`、`REDUCE`、`REDUCE_HET_DICT`、`FEP_HIS_PH`。仅生成建议时需要外部程序。改变工具依赖后可更新 `FEP_HIS_TOOL_TAG`。

```bash
./run_fep.sh h-NbBCII10 3 --all --suggest --ph 7.35 --jobs 4
```

`--all` 从[转化清单](../transformation_manifest.csv) 读取去重的比较端点，跳过取消或停用的行。推荐先评估完整清单再复核。只用 `--design ID` 更新时保留其他成员。若已填写的决定因成员、输入或证据变化而失效，程序会保护原表，需另行归档后更新。即使指定 `--system`，建议与确认仍检查两支。无 HIS 的体系在明细记为 `NO_HIS`，无需人工操作。

## 以后生成 LEaP PDB

仅在确认完成后另行使用 `--run`。脚本先核验所选设计两支的原始文件、pH、位点与全部决定，再将手填值或已确认的候选写入对应体系。单独指定 `--system` 时只写选中的分支。首次建议、验表及以后使用的 pH 需要一致。

`leap.pdb` 使用第 2 步重原子坐标及原有二硫键，沿用 CYX、NME 和甲基标签处理。Reduce 坐标只用于查看证据。`templates.csv` 列出模板变化，`his_decisions.json` 记录决定编号、源 PDB 摘要、pH 和实际状态。后续拓扑校验会核对这些状态。更改已有模板前，请先归档对应端点和依赖它的结果。
