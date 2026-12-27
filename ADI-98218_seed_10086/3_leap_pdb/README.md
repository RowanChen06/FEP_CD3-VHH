# 第 3 步 · 逐位确认 HIS 后生成 LEaP PDB

[第 3 步入口](prepare_leap_pdb.py) 调用本目录的 [review_his.py](review_his.py)。调用脚本读取本 Framework 的设计、转化清单和第 2 步编号表，交给仓库根目录的 [his_protonation](../../his_protonation/) 评估。建议表、证据和最终 PDB 都留在当前 Framework 下。以下命令从仓库根目录执行。

**本轮已完成建议阶段，正在等待人工确认。** 直接打开 [his_review.csv](his_review.csv) 和 [S105H 对照与其他位点复核说明](HIS_RESULTS.md)。无需重新计算。两支 H105 的首选均为 HIE，存在探针参数敏感性。另请检查全部 D89 的碰撞和 E81 的 `NEAR_PH` 提示。

## 1. 生成建议

先完成第 2 步，确保每个设计的 `CD3-VHH` 与 `VHH` 下都有 `system.pdb`、`residue_map.csv`、`pdb.complete.json`。在 [server.env](../../server.env) 或本地配置中核对 `PROPKA`、`REDUCE`、`REDUCE_HET_DICT` 和 `FEP_HIS_PH`。默认 pH 为 7.35。仅在生成建议时需要这两个外部工具。

```bash
fw=ADI-98218_seed_10086

# 先看含 S105H 的子代
./run_fep.sh "$fw" 3 --design p246_f025_rep11 --suggest

# 也可以按转化清单生成整组建议
./run_fep.sh "$fw" 3 --all --suggest --jobs 4
```

`--all` 读取 [transformation_manifest.csv](../transformation_manifest.csv) 的 `endpoint_a` 和 `endpoint_b`，去掉重复出现的端点，跳过取消或停用的行。当前 13 组比较涉及 14 个设计、28 份 PDB。对每个设计，复合物和游离态分别处理。指定 `--system` 时，建议和确认仍会检查两支，`--run` 只写指定分支。`--dry-run` 仅列出计划，不调用外部工具或写文件。

## 2. 编辑确认表

打开 [`his_review.csv`](his_review.csv)。可参阅[空表头](../../his_protonation/his_review.template.csv)和[判读规则](../../his_protonation/README.md)。

| 列 | 填写方式 |
|---|---|
| `suggested_state` | 只读。由两种外部证据生成的候选，可能为空 |
| `manual_state` | 接受建议时留空。需要修改或建议为空时手填 `HID`、`HIE` 或 `HIP` |
| `confirmed` | 每个 HIS 复核后将 `PENDING` 改成 `YES`。无 HIS 的 `NO_HIS` 行保持 `N/A` |
| `note` | 可选。记录选择依据、需要再查的局部接触或净电荷问题 |

**重点筛选 `sample=p246_f025_rep11`、`site_label=S105H`。** 该子代同时含 `S56T` 和 `S105H`。两行都对应 H 链第 105 位，分别取自复合物和游离态。请对照 `pka`、`partner_pka`、`delta_pka_bound_free`、`reduce_state`、`partner_suggestion` 和 ND1/NE2 邻近原子，必要时查看 `his_evidence/pdb/<evidence_id>/` 中的 `input.pka` 和 `reduce.pdb`。该表不会把亲本的 Ser 当成 HIS。

- 两支建议可以不同。当前固定微观态 FEP 要求 H 链同一 HIS 最终模板一致。若确认后仍不一致，脚本指出位点并停止。若认为结合时确有质子交换，先单独评估相应热力学处理。
- 复合物中的 D、E 链 HIS 也逐一确认。比较父代与子代时请一起核对未突变的抗原位点，避免无意中引入额外的电荷变化。`S105H` 选择 HIP 会比中性的 Ser 多一个正电荷，后续需要处理带电转化。
- 仅支持同一输入和 pH 下的决定。临时改 pH 时，`--suggest` 与 `--run` 均需传相同的 `--ph`，后续校验也要设置相同的 `FEP_HIS_PH`。长期调整优先修改本地配置。原地升级 PROPKA 或 Reduce 的依赖后，可更新 `FEP_HIS_TOOL_TAG`。
- 重复 `--suggest` 会保留同一依据下的人工填写。请将 `his_review.csv` 和 `his_evidence/` 一起归档。复核已生成结果时，只调整备注不影响已确认模板。

## 3. 写入最终 PDB

```bash
./run_fep.sh ADI-98218_seed_10086 3 --design p246_f025_rep11 --run
# 若整组都已确认，可用以下命令
./run_fep.sh ADI-98218_seed_10086 3 --all --run
```

脚本先检查所选设计的两支、全部位点、原始文件校验值及确认状态，再开始写入。每个 HIS 使用手填值优先，留空才采用已确认的建议。若两栏均空、值非法、行被增删或只读证据被修改，整批停止。

每个端点的 `leap.pdb` 使用第 2 步坐标和原有二硫键，沿用 CYX、NME 及甲基标签处理。Reduce 坐标不传给 LEaP。`templates.csv` 列出模板变化，`his_decisions.json` 记录 pH、建议批次、源 PDB 摘要和实际状态。第 4 步及后续拓扑校验会核对已确认模板。若需要改变已发布的状态，请先备份该端点及依赖它的后续结果，避免混用旧拓扑。
