# ADI-98218_seed_10086 第 4 步

[建模入口](run_leap_build.py) · [编号核对](fill_amber_resseq.py) · [共享建模配置](../../simulation_config.toml) · [检查规则和汇总字段](../../leap_build/README.md)

本步读取[第 3 步的 LEaP 输入](../3_leap_pdb/stage3_handoff.csv)，沿用确认过的二硫键、HIS 模板与 NME 封端。[检查模板](inspect.leap.in) 用于获取 LEaP 内部编号，[建模模板](build.leap.in) 分别用于探测水盒和正式建模。并发由 [server.env](../../server.env) 中的 `FEP_CPU_JOBS` 管理。

在仓库根目录预览，或核查已有第 4 步完成记录。以下命令都不会调用 tleap。

```bash
./run_fep.sh ADI-98218_seed_10086 4 --all --dry-run
./run_fep.sh ADI-98218_seed_10086 4 --all --status --verify-all
```

正式全批建模后，先查看本目录的 `build_summary.csv` 和 `build_warnings.csv`。按 `endpoint` 定位到单个体系，核对 `initial_ions.csv`、`residue_map.csv`、`build_provenance.json` 与原始日志。复合物和游离态分别写入 [CD3-VHH](CD3-VHH/) 和 [VHH](VHH/)。
