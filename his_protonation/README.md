# HIS 质子化建议与确认

每份 PDB 单独计算。调用方指定哪些链共享确认、哪些链需要对照复合物和游离态。程序只返回已确认的 Amber 模板，写 PDB 由框架第 3 步负责。

[ADI 的 S105H](../ADI-98218_seed_10086/3_leap_pdb/) · [h-NbBCII10 的 E105H](../h-NbBCII10/3_leap_pdb/)

## 第 3 步需要安装什么

| 框架操作 | 所需工具 |
|---|---|
| 编辑表格、`--check-review` 复核已有决定 | 验表只需 Python 标准库，不重跑建议 |
| `--run` 按确认表写 PDB | 另需 Gemmi 0.7.x 复核二硫键 |
| `--suggest` 重新生成建议 | Gemmi、[PROPKA 3.5](requirements.txt)、经典 Reduce 和配套字典。原始记录用 3.5.1 和 [4.17](https://github.com/rlabduke/reduce/commit/6749e64de95fd37bc552014c03a0ababba8a8ef3) |

在仓库根目录执行 `./run_fep.sh doctor --his --strict`。它只核对环境、版本和字典路径，无需 GPU。已有表格不必因换机重算。若要生成新建议，**只补缺失的项目**。以下路径由 Pro 6000 的 [server.env](../server.env) 自动识别，两套框架共用，不修改共享的 Amber 安装。

```bash
source /data1/lxg/miniconda3/etc/profile.d/conda.sh
conda activate amber26
tools="$HOME/.local/share/fep-vhh/amber26-py312"
mkdir -p "$tools"
# 缺 Gemmi 时
python -m pip install --target "$tools/gemmi" 'gemmi>=0.7,<0.8'
# 缺 PROPKA 时
python -m pip install --target "$tools/propka" 'propka==3.5.1'
```

经典 Reduce 是独立程序。仅在缺失或要复现 4.17 时，用 Git、Make 和 C++ 编译器在用户目录构建。无需 `make install`。

```bash
src="$HOME/.local/share/fep-vhh/amber26-py312/reduce-4.17"
git clone --no-checkout https://github.com/rlabduke/reduce.git "$src" &&
  git -C "$src" checkout --detach 6749e64de95fd37bc552014c03a0ababba8a8ef3 &&
  make -C "$src" -j4
./run_fep.sh doctor --his --strict
```

已有其他安装时可在 `server.local.env` 直接指定 `PROPKA`、`REDUCE` 和 `REDUCE_HET_DICT` 的绝对路径。换机时可用 `FEP_USER_TOOLS` 指定用户目录，Gemmi 要与新 Python 版本匹配。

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

以下示例中 A、B 为抗原链，Q 为配对链。每个框架使用单独输出目录。直接调用 Python 接口时，确保当前环境能通过 PATH 找到 `propka3` 与 `reduce`，或传入 `Tools` 指定路径。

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
