# HIS 质子化建议与人工复核

这个 Python 子程序只处理调用者提供的 PDB。它可以评估一份独立结构，也可以对照同一样本的结合态和游离态。样本标识、体系名称、共用链、位点注释和输出目录全部由调用者指定。模块不查找设计清单，不依赖任何特定抗原、抗体或编号体系。

## 复核一张表

先运行 `suggest`，再编辑输出目录的 **`his_review.csv`**。可以先看[空白表头](his_review.template.csv)。不要用模板覆盖实际生成的表。建议用 UTF-8 CSV 保存，导入电子表格时将样本、链和哈希列按文本读取。

| 你要做的事 | `manual_state` | `confirmed` | 处理方式 |
|---|---|---|---|
| 接受 `suggested_state` | 留空 | `YES` | 使用该行建议 |
| 修改建议或补填空缺 | `HID`、`HIE` 或 `HIP` | `YES` | 使用手填值 |
| 暂时不确定 | 可留空 | 保持 `PENDING` | 阻止提交该批次 |
| `site_label` 为 `NO_HIS` | 留空 | 保持 `N/A` | 已检查这份 PDB，无位点需要写入 |

`note` 可记录依据。其余列由程序生成，修改、漏行或重复行都会阻止通过。逐行读取时以 **样本、体系、链、PDB 残基号** 定位，不依赖行的先后顺序。`read_confirmed` 只返回已确认的模板，不改 PDB。

## 证据与规则

1. 读取未加氢的单模型 PDB。链标识须为单个字母或数字，保留原始 `HIS` 名称和完整咪唑环。请先处理多重构象、插入码、重复位置或已指定的互变异构体。缺少 HIS 的输入也有覆盖记录，跳过两个外部程序。
2. 在各自的工作目录内，对同一份原始 PDB 分别调用 `propka3 --pH 7.35 input.pdb` 和 `reduce -BUILD input.pdb`。默认 pH 为 7.35。Reduce 不接受这个 pH 参数。两者结果按链和编号核对。命令失败、pKa 缺失或位点无法对应时会中止本次合并，旧确认表保持原状。
3. `pka` 取自 PROPKA 3 摘要。`hip_fraction` 用 `1 / (1 + 10^(pH − pKa))` 作单个位点的粗略估计。`reduce_state` 来自咪唑环氢。仅有 HD1 对应中性 HID，仅有 HE2 对应中性 HIE，二者都有对应带 +1 电荷的 HIP。
4. pKa 低于 pH 且 Reduce 支持中性态时，给出相应 HID 或 HIE。pKa 高于 pH 时，给出 HIP 候选。pKa 与 pH 相等、低 pKa 却只有双质子形式、缺少环氢、PROPKA 耦合或重原子位置有歧义时，留空并要求手填。`|pKa − pH| < 1` 会标 `NEAR_PH`，应重点复核。数值边界是筛查规则。所有候选均需人工确认。
5. `ND1_contacts` 和 `NE2_contacts` 列出 Reduce 输出中距这两个氮 3.5 Å 以内的其他残基 N/O/S。`donor?` 或 `acceptor?` 以环氮为参照，表示存在 D–H···A 角至少 135°、H···A 不超过 2.6 Å 的几何候选。仍要检查原子化学类型、碰撞、溶剂和构象。仅有距离或角度无法证明氢键。该列作为复核依据，不重复给 Reduce 的氢键结果加权。
6. 成对输入中，`partner_pka`、`partner_suggestion` 显示另一支结果。`delta_pka_bound_free` 在两行都按结合态减游离态计算。仅对指定共用链逐位比较。固定微观态模式默认要求两支**最终选择**一致，程序不会把任一支的结果复制给另一支。若要讨论结合伴随的质子交换，需另行考虑不同微观态的统计权重及相应自由能修正。

| `flags` 中的关键信号 | 复核内容 |
|---|---|
| `NEAR_PH`、`PROPKA_COUPLED` | pKa 临近目标 pH 或存在质子化耦合，检查详细分项 |
| `NO_RING_H`、`REDUCE_RING_MOVED`、`REDUCE_NEIGHBOR_MOVED` | 环氢缺失，或 Reduce 将环或接触原子移动超过 0.25 Å。建议留空，对照原坐标和加氢结构 |
| `CHARGE_DISAGREEMENT`、`CHECK_NET_CHARGE` | 两种工具的电荷倾向不同，或有带电可能。手填 HIP 时也要复核 FEP 的净电荷变化 |
| `PAIR_DISAGREEMENT`、`REDUCE_DISAGREEMENT`、`PAIR_REVIEW` | 两支建议、环氢分配不同或一支缺乏可采纳的建议 |
| `PKA_SHIFT_GE_1`、`PH_CROSSING` | 两支 pKa 相差至少 1，或落在目标 pH 两侧（含边界） |

输入端基、缺失 OXT、封端基团识别、初始侧链和模型中缺少的水都可能影响判断。静态结构上的 pKa 和氢键仅提供起点，不能据此直接判定结合自由能或实际占比。Reduce 的氢和翻转坐标仅存作复核证据。

## 独立使用

需要 Python 3.10+。生成建议时使用 [PROPKA 3.5](https://github.com/jensengroup/propka) 和 [Reduce](https://github.com/rlabduke/reduce) 的经典 `reduce` 命令行。可用 `python -m pip install -r his_protonation/requirements.txt` 安装前者，后者可使用 AmberTools 自带的程序。可用 `--propka`、`--reduce`、`--dictionary` 指定路径。校验确认表只用 Python 标准库。

在本目录的上一级运行以下命令。将示例文件名替换为自己的路径。独立命令仅生成表或打印最终状态。

```bash
python -m his_protonation --sample demo --pdb model.pdb --out review --suggest
# 编辑 review/his_review.csv 后执行
python -m his_protonation --sample demo --pdb model.pdb --out review --check
```

也可以在其他项目中直接调用。下面的 Q 链和文件名仅用于说明参数。

```python
from pathlib import Path
from his_protonation import PDBInput, Tools, read_confirmed, suggest

inputs = [
    PDBInput("sample1", "complex", Path("complex.pdb"), "bound", ("Q",)),
    PDBInput("sample1", "isolated", Path("isolated.pdb"), "free", ("Q",)),
]
out = Path("review")
table = suggest(inputs, out, ph=7.35, tools=Tools("propka3", "reduce"), jobs=2)
# 在另一次调用中，用户完成确认后才执行下一行
states = read_confirmed(inputs, out, ph=7.35)
# states[(样本名, 体系名)][(链, 整数残基号)] 为 HID、HIE 或 HIP
```

## 缓存和归档

- `his_evidence/pdb/<evidence_id>/` 保存输入副本、`input.pka`、`reduce.pdb`、日志、`analysis.json` 和带命令与校验值的 `complete.json`。每份含 HIS 的 PDB 独立处理。相同输入、pH、工具、字典及分析代码复用已核对的结果。原地升级了入口脚本背后的库时，请改变 `Tools.tag`。
- `his_evidence/reviews/<review_id>.json` 保存该样本的只读建议、输入校验值和配对定义。请连同确认表一起保留。表中仅人工作答的三列允许编辑。新增样本会合并，未选样本保留。
- 重新评估变更过的输入时，程序不会覆盖已填写的人工意见。先备份确认表和证据，再从工作表移走需重做样本的所有行，或使用新目录。生成建议期间不要同时编辑表格。
