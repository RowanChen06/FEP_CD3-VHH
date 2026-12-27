# 第 10 步 · h-NbBCII10

[本框架比较清单](../transformation_manifest.csv) · [构建入口](build_hybrid.py) · [共享参数](../../hybrid_config.toml) · [完整说明](../../hybrid_topology/README.md)

当前 9 条父子比较对应 18 个混合体系构建任务，其中 2 条比较改变溶质净电荷。每个比较的 `CD3-VHH/` 和 `VHH/` 各放一套拓扑。已登记的路径可先预览，实际构建须等第 9 步通过。

在仓库根目录只读检查本组与 H105 有关的转换。

```bash
./run_fep.sh h-NbBCII10 10 --comparison p602__to__p602_f035_rep11 --dry-run
./run_fep.sh h-NbBCII10 10 --all --check-inputs
```

该示例中，E105H 采用 HIE，溶质净电荷增加 1 e。默认从本支 A 的溶剂中选择 1 个 Na⁺ 同步去耦，并标记 `COION` 供复核。H105 对应复合物的 Amber 残基 295 和游离态的 105，脚本从每份编号表读取。

`WAITING` 表示仍缺第 9 步报告。仅 `--run` 会生成文件。构建后先看本目录的 `hybrid_build_summary*.csv`，再查看该比较目录下的 `mutations.csv`、`masks.json`、`coions.json` 和 `validation/`。`REVIEW` 的项目需人工核对，不能直接据此进入窗口计算。
