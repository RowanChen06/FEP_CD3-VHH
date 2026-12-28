# 第 10 步 · h-NbBCII10

[本框架比较清单](../transformation_manifest.csv) · [构建入口](build_hybrid.py) · [共享参数](../../hybrid_config.toml) · [完整说明](../../hybrid_topology/README.md)

当前 9 条父子比较对应 18 个混合体系构建任务，其中 2 条比较改变溶质净电荷。每个比较的 `CD3-VHH/` 和 `VHH/` 各放一套拓扑。已登记的路径可先预览，实际构建须等第 9 步通过。

在仓库根目录只读检查本组与 H105 有关的转换。

```bash
./run_fep.sh h-NbBCII10 10 --comparison p602__to__p602_f035_rep11 --dry-run
./run_fep.sh h-NbBCII10 10 --all --check-inputs
```

该示例中，E105H 采用 HIE，溶质净电荷增加 1 e。从本支 A 的溶剂中确认 1 个 Na⁺ 同步去耦，并标记 `COION` 供复核。H105 对应复合物的 Amber 残基 295 和游离态的 105，脚本从每份编号表读取。

## 净电荷变化时先确认离子

E105H 的两支需要各确认一个 Na⁺。两个水盒的离子编号相互独立。当前 2 条变电荷比较共涉及 4 支，若全选预计需确认 4 行。第 9 步通过后，先用下面的命令生成建议。

```bash
./run_fep.sh h-NbBCII10 10 --comparison p602__to__p602_f035_rep11 --suggest
```

脚本按本支 A 端的第 8 步 `npt3.nc` 逐帧筛查稳定离子对。只编辑**本目录**的 `ion_review.csv`，在同目录的 `ion_candidates.csv` 查看排除原因和备选编号。第 4 步同名文件是建模时的距离报告，保留原样。

- K 列 `manual_atom` 留空即采用建议。改选时填写相同转换、相同支路下合格候选的 `atom`，编号从 A 端 `system.prmtop` 的 1 开始。
- L 列 `confirmed` 默认 `PENDING`。每个所需离子经人工确认后填 `YES`。M 列 `note` 可写理由。
- 保存后按下方命令只读验表。只有另行传入 `--run` 才可能构建。详见[筛选规则及过期处理](../../hybrid_topology/README.md#先确认体相离子)。

```bash
./run_fep.sh h-NbBCII10 10 --comparison p602__to__p602_f035_rep11 --check-review
```

`WAITING` 表示仍缺第 9 步报告。`NO_VALID_SET` 表示缺少满足约束的离子组合。构建后先看本目录的 `hybrid_build_summary*.csv`，再查看该比较目录下的 `mutations.csv`、`masks.json`、`coions.json` 和 `validation/`。`REVIEW` 的项目需人工核对，不能直接据此进入窗口计算。
