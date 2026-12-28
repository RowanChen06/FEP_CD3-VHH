# HIS 质子化建议与确认

每份 PDB 单独计算。调用方指定哪些链共享确认、哪些链需要对照复合物和游离态。程序只返回已确认的 Amber 模板，写 PDB 由框架第 3 步负责。

[ADI 的 S105H](../ADI-98218_seed_10086/3_leap_pdb/) · [h-NbBCII10 的 E105H](../h-NbBCII10/3_leap_pdb/)

## 从证据到模板

1. **判断电荷。** PROPKA 估算各位点 pKa。默认 pH 7.35。pKa 高于 pH 时优先考虑 HIP，二者相差不足 1 时标记 `NEAR_PH`。`hip_fraction` 是单个位点估算值。
2. **区分中性互变异构体。** Reduce 在原 PDB 上加氢。仅 HD1 为 HID，仅 HE2 为 HIE，两者都有为 HIP（+1 e）。pKa 低于 pH 且 Reduce 支持中性时采用对应候选。pKa 等于 pH、质子化耦合、缺环氢或相关重原子移动超过 0.25 Å 等情况留空复核。
3. **查局部氢键。** `ND1_contacts` 和 `NE2_contacts` 列出 3.5 Å 内的 N/O/S。H···A ≤ 2.6 Å、D–H···A ≥ 135° 等几何条件用于筛选候选，仍须检查供受体类型和碰撞。Reduce 的翻转坐标仅作证据。

## 如何填表

先看 `his_exceptions.csv`，按 `decision_id` 到 `his_details.csv` 查逐结构证据。`STRUCTURE_EXCEPTION` 表示少数结构的模式偏离或 pKa 偏离中位数至少 1。`NO_HIS` 无需填写。

| `his_review.csv` | 操作 |
|---|---|
| F · `suggested_state` | 只读。共享位点有关键冲突时留空 |
| G · `manual_state` | 接受 F 时留空。F 为空或需覆盖时填 `HID`、`HIE` 或 `HIP` |
| H · `confirmed` | 已确定填 `YES`，待查保留 `PENDING` |
| I · `note` | 记录理由。只编辑 G–I，保持 UTF-8 CSV |

共享链按链名和 PDB 编号统一确认。配对链按设计、体系和位点逐行确认。当前固定微观态 FEP 要求两支最终模板一致。若有证据支持结合伴随质子交换，先暂停该位点，另行评估微观态权重。

## 其他框架接入

生成建议需要 [PROPKA 3.5](requirements.txt) 和经典 `reduce`。在 [server.env](../server.env) 设置程序和字典路径。以下示例中 A、B 为抗原链，Q 为配对链。每个框架使用单独输出目录。

```python
from pathlib import Path
from his_protonation import PDBInput, ReviewPolicy, suggest_grouped, load_grouped, read_confirmed

policy = ReviewPolicy(("A", "B"), shared_name="antigen", individual_name="binder")
inputs = [
    PDBInput(sample, role, Path(sample) / f"{role}.pdb", role, ("Q",))
    for sample in ("parent", "variant")
    for role in ("bound", "free")
]
out = Path("group_review")
suggest_grouped(inputs, out, policy, ph=7.35, jobs=2, replace_all=True)
```

人工确认后只读核验。`states[(样本, 体系)][(链, 残基号)]` 返回最终模板。

```python
table, _ = load_grouped(out, policy)
states = read_confirmed(inputs, out, table=table, ph=7.35)
```

单独检查一份 PDB 可在仓库根目录使用独立目录，避免与分组表混用。

```bash
python -m his_protonation --sample demo --pdb model.pdb --out review --suggest
# 填好 review/his_review.csv 后再检查
python -m his_protonation --sample demo --pdb model.pdb --out review --check
```

输入、pH、工具和分析代码一致时复用 `his_evidence/`。升级程序依赖后可更新 `FEP_HIS_TOOL_TAG`。证据或成员变化导致原确认失效时，先将三张表和证据一起归档。
