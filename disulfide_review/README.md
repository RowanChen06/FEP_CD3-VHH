# 二硫键复核

这个子程序接收调用方提供的两支 CIF、共享链参考结构和预期的 Cys 配对，按结构测量几何，汇总为一份人工确认表。它不读取项目清单，也不依赖特定的 Framework、抗原名称、链名或位点编号。需要 Python 3.10+ 和 Gemmi 0.7.x。

## 查看和填写

| 文件 | 内容 |
|---|---|
| `disulfide_review.csv` | 唯一需要填写的主表。共享链按每对键给出一行，其他链按每个设计的每对键给出一行 |
| `disulfide_details.csv` | 只读。每个体系的每对键各一行，包含距离、键角、χ₃、参考值、来源摘要及决定编号 |
| `disulfide_exceptions.csv` | 只读。列出所有带警告的结构和位点，按 Sγ–Sγ 距离从短到长排列。即使所有成员都有同一异常也逐行保留 |

仅编辑主表以下三列，保存为 UTF-8 CSV。按 `decision_id` 可以在三张表中定位同一个决定的全部成员。排序不影响决定的归属。

| 列 | 填写方式 |
|---|---|
| G · `manual_decision` | 接受 F 列建议时留空，也可填写 `KEEP` 表示保留预期连接，或 `HOLD` 暂停该项 |
| H · `confirmed` | 初始为 `PENDING`。完成复核后逐项改成 `YES` |
| I · `note` | 可选，建议记录异常几何的判断理由 |

只有建议允许保留、最终决定为 `KEEP` 且已确认的项才能通过。共享决定影响该批次中的所有复合物。设计决定影响该设计的两支。若想去掉或重配某条键，请先选 `HOLD`，复核原始结构和预期拓扑。程序不接受直接编辑位点或用 `YES` 覆盖暂停。

## 计算和判断

- [geometry.py](geometry.py) 从原始 CIF 中按作者链、残基号读取 Cys 的 CB、SG。每个 Cys 必须恰好出现在一个声明的配对中。重复使用、缺失原子、多构象、零占有率、非有限坐标及无法定义的键角都会中止本批次。
- [grouping.py](grouping.py) 要求每个设计各有一份 `bound` 和 `free`。共享链与参考结构按序列和编号核对，忽略 NME 封端。各复合物的共享配对一致才允许合并。同一设计两支的独立链必须具有一致的序列、编号和连接关系，坐标分别测量。支持调用方声明多对键。跨共享链与独立链的共价键、未配对巯基需要另行定义体系。
- `sg_distance_A` 为 Sγ–Sγ 距离。按未舍入数值判断。默认 1.80–2.30 Å 含边界在提醒范围内，低于或高于该范围分别记为 `SHORT_SG` 或 `LONG_SG`。在 1.50–2.50 Å 内仍建议保留预期配对，异常结构由人工复核。超出后一范围为 `OUTSIDE_LIMITS`，强制暂停。警告范围和允许范围来自这批项目的已有筛查规则，不能单凭距离确定氧化状态。
- 两端键角为 Cβ₁–Sγ₁–Sγ₂ 和 Sγ₁–Sγ₂–Cβ₂。χ₃ 为 Cβ₁–Sγ₁–Sγ₂–Cβ₂ 的有符号二面角，角度单位为度。这些值供复核，未额外设定角度淘汰阈值。
- 共享配对的 `reference_check=PAIR_GEOMETRY` 表示参考结构中能找到对应 Cys 并且对该配对测得的距离在允许范围内。这个检查不证明参考文件注明了共价键。参考距离超限则标记 `REFERENCE_MISMATCH` 并暂停。`delta_reference_A` 为体系减参考的未舍入距离差。参考结构不替换体系坐标。
- [review.py](review.py) 对来源、配对、策略和几何版本一致的记录复用原测量，深检时从 CIF 重算。加入新成员或改变输入不能扩大已有人工确认的适用范围。证据发生变化且原表有人工内容时会保留原表并停止。请将三表一起归档，再在独立目录生成新批次。

## 其他项目的调用方式

每个项目使用独立输出目录。下例中的 A 是共享链，Q 是两支中都存在的链，位点和文件名仅为接口示例。预期配对由调用方提供。

```python
from disulfide_review import BondInput, Review, ReviewPolicy, read_cif

shared = (("A", 7), ("A", 9))
individual = (("Q", 22), ("Q", 95))
policy = ReviewPolicy(("A",), shared_name="antigen", individual_name="binder")
reference = read_cif("reference.cif")
inputs = [
    BondInput("sample1", "complex", "bound", read_cif("bound.cif"), (shared, individual)),
    BondInput("sample1", "isolated", "free", read_cif("free.cif"), (individual,)),
]
review = Review("review_output")
batch = review.evaluate(inputs, reference, policy)
review.save(*batch)

# 用户填写完主表后，在新一轮调用中重新读取输入和表格
review = Review("review_output")
decisions, _, _ = review.evaluate(inputs, reference, policy, verify_all=True)
review.require_approved(decisions, {"sample1"})
```

在本仓库中，各项目的第 2 步由 `fep_common.py` 在转换前调用 `2_pdb/review_disulfides.py`。调用脚本从已校验的第 1 步结构读取位点，使用项目的 `residues.disulfides()` 获取配对。两个现有框架各自要求 VHH 恰有两个 Cys，今后遇到多对键的构建体，应先在对应框架中核对并声明匹配的配对规则。
