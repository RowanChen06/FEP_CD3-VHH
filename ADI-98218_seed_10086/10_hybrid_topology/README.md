# 第 10 步 · ADI-98218_seed_10086

[本框架比较清单](../transformation_manifest.csv) · [构建入口](build_hybrid.py) · [共享参数](../../hybrid_config.toml) · [完整说明](../../hybrid_topology/README.md)

当前 13 条父子比较对应 26 个混合体系构建任务，其中 8 条比较改变溶质净电荷。每个比较的 `CD3-VHH/` 和 `VHH/` 各放一套拓扑。已登记的路径可先预览，实际构建须等第 9 步通过。

在仓库根目录只读检查本组与 H105 有关的转换。

```bash
./run_fep.sh ADI-98218_seed_10086 10 --comparison p246__to__p246_f025_rep11 --dry-run
./run_fep.sh ADI-98218_seed_10086 10 --all --check-inputs
```

该示例中，S56T 与 S105H 同时发生。两支 H105 均采用 HIE，溶质净电荷变化为 0。H105 对应复合物的 Amber 残基 295 和游离态的 105，脚本从每份编号表读取。

## 净电荷变化时先确认离子

上述 S105H 比较无需确认离子。下面改用 S27D 和 S56D 的双突变示例，ΔQ 为 −2 e，每支各选两个 Cl⁻。当前 8 条变电荷比较共涉及 16 支，若全选预计需确认 20 行。第 9 步通过后，先用下面的命令生成建议。

```bash
./run_fep.sh ADI-98218_seed_10086 10 --comparison p246__to__p246_f025_rep2 --suggest
```

脚本按本支 A 端的第 8 步 `npt3.nc` 逐帧筛查稳定离子对。只编辑**本目录**的 `ion_review.csv`，在同目录的 `ion_candidates.csv` 查看排除原因和备选编号。第 4 步同名文件是建模时的距离报告，保留原样。

- K 列 `manual_atom` 留空即采用建议。改选时填写相同转换、相同支路下合格候选的 `atom`，编号从 A 端 `system.prmtop` 的 1 开始。
- L 列 `confirmed` 默认 `PENDING`。每个所需离子经人工确认后填 `YES`。M 列 `note` 可写理由。
- 保存后按下方命令只读验表。只有另行传入 `--run` 才可能构建。详见[筛选规则及过期处理](../../hybrid_topology/README.md#先确认体相离子)。

```bash
./run_fep.sh ADI-98218_seed_10086 10 --comparison p246__to__p246_f025_rep2 --check-review
```

`WAITING` 表示仍缺第 9 步报告。`NO_VALID_SET` 表示缺少满足约束的离子组合。构建后先看本目录的 `hybrid_build_summary*.csv`，再查看该比较目录下的 `mutations.csv`、`masks.json`、`coions.json` 和 `validation/`。`REVIEW` 的项目需人工核对，不能直接据此进入窗口计算。
