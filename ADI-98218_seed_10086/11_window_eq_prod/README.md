# ADI-98218_seed_10086 · 第 11 步

[本框架](../README.md) · [转换清单](../transformation_manifest.csv) · [共用参数](../../window_config.toml) · [执行与验收](../../window_sampling/README.md) · [方法参考](../../window_sampling/REFERENCES.md)

本阶段只用 Amber 26 的 PMEMD 采样，保留 AmberTools 的 `edgembar` 所需跨状态能量。

本框架有 13 条父子代转换，其中 8 条改变净电荷。可先从仓库根目录只读预览以下三种情况。

| 比较 | 当前 VHH 变化 | 本支处理 |
| --- | --- | --- |
| `p246__to__p246_f015_rep11` | S27T | ΔQ = 0，单点对照 |
| `p246__to__p246_f025_rep11` | S56T、S105H | 按现有 HIE 模板 ΔQ = 0，得到两处突变合计的效应 |
| `p246__to__p246_f025_rep2` | S27D、S56D | ΔQ = −2，每支分别核对两个已确认的 Cl⁻ |

```bash
./run_fep.sh ADI-98218_seed_10086 11 --comparison p246__to__p246_f015_rep11 --dry-run
./run_fep.sh ADI-98218_seed_10086 11 --comparison p246__to__p246_f025_rep11 --dry-run
./run_fep.sh ADI-98218_seed_10086 11 --comparison p246__to__p246_f025_rep2 --dry-run
```

[第 10 步](../10_hybrid_topology/README.md)通过后，可将 `--dry-run` 换为 `--check-inputs` 检查当前构建和离子决定，再用 `--prepare` 只写本阶段输入。先看多位点或拼接几何的复核提示。数值验证 `--validate` 与正式采样 `--run` 各自调用 PMEMD。变电荷路径逐个移动离子，每次只改变一颗离子的坐标。

两支均采集全 λ 势能供 MBAR 估计。一个突变组合对应一个相对结合自由能，不能从同一条组合转换单独读出 S105H 的贡献。
