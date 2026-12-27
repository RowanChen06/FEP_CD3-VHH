# HIS 质子化建议与人工复核

这个 Python 子程序只处理调用者提供的 PDB。它可以评估一份独立结构，也可以对照同一样本的结合态和游离态。样本标识、体系名称、共用链、位点注释和输出目录全部由调用者指定。模块不查找设计清单，不依赖任何特定抗原、抗体或编号体系。

## 多个复合物共用部分链时

使用 `suggest_grouped` 和 `load_grouped`。每个项目传入自己的成对 PDB、分组策略和输出目录。计算单位始终是单份 PDB。分组只影响人工确认和最终模板的分发。不同项目不共享确认结果。

| 文件 | 用途 |
|---|---|
| `his_review.csv` | 唯一人工输入。只编辑 `manual_state`、`confirmed`、`note`。每个 `SHARED` 位点一行，每个 `INDIVIDUAL` 位点按样本及体系各一行 |
| `his_details.csv` | 只读。按原始 PDB 逐行保留 pKa、HIP 估计、Reduce、两端对照、局部接触及证据编号。无 HIS 的体系只在这里列为 `NO_HIS` |
| `his_exceptions.csv` | 只读。第一列区分少数结构偏离、共享位点警告和独立位点提示。无需再次填写 |
| `his_evidence/` | 每个样本的建议记录、每个含 HIS 体系的原始输入与程序输出。读表时按摘要核查 |

**怎样合并。** `ReviewPolicy.shared_chains` 指定只出现在复合物中的共享链。程序核对同一批复合物的共享 HIS 位点集合，并检查有结构证据的共享链序列及编号。共享位点按链名和 PDB 残基号分组，`n_structures`、`pka_min`、`pka_max` 给出范围。`PDBInput.paired_chains` 指定同一设计在两支中都存在的链，它们按样本、体系、链和编号各自复核。配对链和共享链不得重叠。两种位点可以同时出现在复合物中。

**怎样识别异常。** `flags` 在明细中保留原有逐结构信号，`review_flags` 加上 Reduce 的朝向分类及跨结构比较。Reduce 的 `C` 表示两种朝向均有碰撞，`X` 表示方向不确定，`K` 与 `F` 分别表示保留和翻转。环原子是否实际移动以坐标差单独判断。

- `STRUCTURE_EXCEPTION` 表示某份结构的候选、环氢分配、Reduce 分类或警告组合偏离超过半数结构共有的模式，或其 pKa 偏离该位点中位数至少 1。样本名也列在主表的 `outlier_samples` 中。没有严格多数时，不指定哪一组是少数。
- `SITE_WARNING` 提示共享位点的其他风险，包括多份结构共有的警告、证据不一致等。`INDIVIDUAL_REVIEW` 标出各自判断的位点风险。异常清单不增加确认次数，也不会自动引入结构特例。
- 共享位点的候选有缺失或不一致、Reduce 环氢分配不一致、碰撞、电荷分歧、pKa 跨越目标 pH 或极差至少 1 时，统一建议留空，必须手填。单纯 `NEAR_PH` 或 `REDUCE_UNCERTAIN` 提醒复核，可保留一致候选。阈值用于筛查，程序不会按多数票选择质子化模板。

示例中 A、B 只在复合物中存在，Q 同时存在于两支。将所有设计一起交给同一个输出目录。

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

# 完成人工复核后，在另一轮调用中只读核验并返回逐体系状态
table, _ = load_grouped(out, policy)
states = read_confirmed(inputs, out, table=table, ph=7.35)
```

`decision_id` 把统一决定关联到具体成员及证据。人工选择优先，空白沿用已确认的主表候选。主表建议为空时，即使某一成员有候选，也必须手填。相同依据再次运行会保留人工内容。局部更新保留未选样本，`replace_all=True` 按本次完整清单重建。若已填写的决定会失去依据，程序会停止。先归档三张表及证据，再换新目录或移走三张表重新生成。旧式逐行表只有在无人填写时才允许直接转为分组表。

## 独立逐行模式

独立分析时，先用 `suggest` 在单独的输出目录生成 **`his_review.csv`**，再填写其中的人工列。表头由程序生成。保存为 UTF-8 CSV，导入电子表格时将样本、链和哈希列按文本读取。

在 Framework 第 3 步中，请直接填写该项目 `3_leap_pdb/his_review.csv` 的分组决定。独立逐行表和分组表名称相同，列和行数各有不同，请分目录保存。

| 你要做的事 | `manual_state` | `confirmed` | 处理方式 |
|---|---|---|---|
| 接受 `suggested_state` | 留空 | `YES` | 使用该行建议 |
| 修改建议或补填空缺 | `HID`、`HIE` 或 `HIP` | `YES` | 使用手填值 |
| 暂时不确定 | 可留空 | 保持 `PENDING` | 阻止提交该批次 |
| 逐行表中 `site_label` 为 `NO_HIS` | 留空 | 保持 `N/A` | 已检查这份 PDB，无位点需要写入 |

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
- `his_evidence/reviews/<review_id>.json` 保存该样本的只读建议、输入校验值和配对定义。请连同确认表一起保留。表中仅人工作答的三列允许编辑。
- 重新评估变更过的输入时，程序不会覆盖已填写的人工意见。先备份确认表和证据，使用新目录。分组模式需要同时保留三张表。生成建议期间不要同时编辑表格。
