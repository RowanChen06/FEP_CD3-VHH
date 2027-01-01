# 第 11 步 · ADI 的 Amber FEP 窗口

[比较清单](../transformation_manifest.csv) · [脚本](prepare_windows.py) · [参数](../../config/window_config.toml) · [验收与续算](../../window_sampling/)

`--batch` 与第 10 步一致，默认 `sidechain_v1`。所有支路在 `--validate` 时回放侧链、移水和离子决定，进行[蛋白与水联合弛豫](../../window_sampling/#局部弛豫与共同起点)。`--run` 从本支同一份通过验证的坐标出发，为每个 λ 独立最小化、平衡及采样。

在仓库根目录预览 S27T。要检查其他转换，替换 `edge` 即可。

```bash
fw=ADI-98218_seed_10086
edge=p246__to__p246_f015_rep11
./run_fep.sh "$fw" 11 --comparison "$edge" --dry-run
```

| `edge` | 突变 | 复合物和游离态各自的处理 |
|---|---|---|
| `p246__to__p246_f015_rep11` | S27T | Δq = 0，单点对照 |
| `p246__to__p246_f025_rep11` | S56T、S105H | [H105 取 HIE](../3_leap_pdb/HIS_RESULTS.md)，Δq = 0。结果包含两个突变的合计效应 |
| `p246__to__p246_f025_rep2` | S27D、S56D | Δq = −2 e。每支分别验证两颗 Cl⁻ 的去耦和单侧约束 |

[第 10 步](../10_hybrid_topology/)完成后，依次将 `--dry-run` 换成 `--check-inputs` 和 `--prepare`，核对后者写出的 `run_manifest.json` 和窗口输入。

**以下操作会使用 GPU。** 先用 `--validate` 验收两支，通过后另用 `--run` 采样。`--status` 可只读检查分段和 MBAR 能量记录。
