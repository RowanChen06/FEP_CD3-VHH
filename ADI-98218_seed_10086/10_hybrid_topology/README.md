# 第 10 步 · ADI-98218_seed_10086

[本框架比较清单](../transformation_manifest.csv) · [构建入口](build_hybrid.py) · [共享参数](../../hybrid_config.toml) · [完整说明](../../hybrid_topology/README.md)

当前 13 条父子比较对应 26 个混合体系构建任务，其中 8 条比较改变溶质净电荷。每个比较的 `CD3-VHH/` 和 `VHH/` 各放一套拓扑。已登记的路径可先预览，实际构建须等第 9 步通过。

在仓库根目录只读检查本组与 H105 有关的转换。

```bash
./run_fep.sh ADI-98218_seed_10086 10 --comparison p246__to__p246_f025_rep11 --dry-run
./run_fep.sh ADI-98218_seed_10086 10 --all --check-inputs
```

该示例中，S56T 与 S105H 同时发生。两支 H105 均采用 HIE，溶质净电荷变化为 0。H105 对应复合物的 Amber 残基 295 和游离态的 105，脚本从每份编号表读取。

`WAITING` 表示仍缺第 9 步报告。仅 `--run` 会生成文件。构建后先看本目录的 `hybrid_build_summary*.csv`，再查看该比较目录下的 `mutations.csv`、`masks.json`、`coions.json` 和 `validation/`。`REVIEW` 的项目需人工核对，不能直接据此进入窗口计算。
