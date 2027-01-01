# 第 11 步 · h-NbBCII10 的 Amber FEP 窗口

[比较清单](../transformation_manifest.csv) · [脚本](prepare_windows.py) · [参数](../../config/window_config.toml) · [验收与续算](../../window_sampling/)

以 **E105H** 为例。[两支均采用 HIE](../3_leap_pdb/HIS_RESULTS.md)，GLU⁻ → HIE 使溶质电荷增加 1 e。每支去耦一颗已确认的 Na⁺，用单侧平底约束限制其接近蛋白。结果对应固定的 HIE 微观态。

`--batch` 与第 10 步一致，默认 `sidechain_v1`。所有支路在 `--validate` 时回放侧链、移水和离子决定，进行[蛋白与水联合弛豫](../../window_sampling/#局部弛豫与共同起点)。`--run` 从本支同一份通过验证的坐标出发，为每个 λ 独立最小化、平衡及采样。

在仓库根目录只读预览或查进度。

```bash
fw=h-NbBCII10
edge=p602__to__p602_f035_rep11
./run_fep.sh "$fw" 11 --comparison "$edge" --dry-run
./run_fep.sh "$fw" 11 --comparison "$edge" --status
```

1. [第 10 步](../10_hybrid_topology/)完成后，用 `--check-inputs` 核对两支各自的 `coions.json` 和离子确认表。`--prepare` 只写输入，查看 `ions.RST`。复合物覆盖 CD3 和 VHH 的共用 Cα，游离态只覆盖 VHH。
2. **`--validate` 启动 GPU 验证。** 检查 λ=1 关闭约束后移动 Na⁺ 的能量与力，再看打开约束后的响应和周期像测试。
3. 两支通过后，另用 **`--run` 启动 GPU 采样**。保留生产段 `mdout` 供 MBAR 分析，复查 `window_status*.csv` 中的离子接触。
