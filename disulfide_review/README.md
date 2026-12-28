# 二硫键复核

第 2 步由各框架提供两支 CIF、抗原参考结构和预期的 Cys 配对。本模块逐份测量，再合并人工决定。CD3 每对键确认一次，VHH 每个设计的每对键确认一次。不同框架分开保存。

[ADI 操作与结果](../ADI-98218_seed_10086/2_pdb/) · [h-NbBCII10 操作与结果](../h-NbBCII10/2_pdb/)

## 如何读表

`--suggest` 生成三张表。先看 `disulfide_exceptions.csv` 的异常，再用 `decision_id` 到 `disulfide_details.csv` 查看各成员距离、两端键角、χ₃ 和参考值。只编辑 `disulfide_review.csv`，保存为 UTF-8 CSV。

| 列 | 填法 |
|---|---|
| G · `manual_decision` | 接受建议时留空，保留预设连接填 `KEEP`，待查填 `HOLD` |
| H · `confirmed` | 复核完成填 `YES`，其余保留 `PENDING` |
| I · `note` | 记录异常的判断依据 |

[几何检查](geometry.py)按未舍入的 Sγ–Sγ 距离判断。1.80–2.30 Å 范围内无距离提醒。偏离该范围会标短或长，超出 1.50–2.50 Å 或参考不匹配时强制暂停。χ₃ 和键角供复核。几何本身无法确定氧化态。

确认后运行 `--check-review`，加 `--verify-all` 可从 CIF 复算。只有建议和最终决定均允许 `KEEP` 且已确认时，`--run` 才能转换 PDB。改配对要先修改框架的配对定义。若成员或证据改变，应将原三表一起归档。

## 其他框架接入

使用 Python 3.10+ 和 Gemmi。下例中 A 为共享链，Q 为两支都有的链。每个 Cys 必须恰好参与一对，位点按原 CIF 链名和残基号指定。

```python
from disulfide_review import BondInput, Review, ReviewPolicy, read_cif

shared = (("A", 7), ("A", 9))
individual = (("Q", 22), ("Q", 95))
policy = ReviewPolicy(("A",), shared_name="antigen", individual_name="binder")
ref = read_cif("reference.cif")
inputs = [
    BondInput("demo", "complex", "bound", read_cif("bound.cif"), (shared, individual)),
    BondInput("demo", "isolated", "free", read_cif("free.cif"), (individual,)),
]
review = Review("review_output")
review.save(*review.evaluate(inputs, ref, policy))
```

人工填写后，重新读表并核验同一组输入。

```python
review = Review("review_output")
decisions, _, _ = review.evaluate(inputs, ref, policy, verify_all=True)
review.require_approved(decisions, {"demo"})
```
