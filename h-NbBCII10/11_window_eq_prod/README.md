# h-NbBCII10 · 第 11 步

[本框架](../README.md) · [转换清单](../transformation_manifest.csv) · [共用参数](../../window_config.toml) · [执行与验收](../../window_sampling/README.md) · [方法参考](../../window_sampling/REFERENCES.md)

本阶段只用 Amber 26 的 PMEMD 采样，保留 AmberTools 的 `edgembar` 所需跨状态能量。

本框架有 9 条父子代转换，其中 2 条改变净电荷。以 `p602__to__p602_f035_rep11` 的 E105H 为例，当前[确认的组氨酸](../3_leap_pdb/HIS_RESULTS.md)在两支均为 HIE。GLU⁻ → HIE 使蛋白净电荷增加 1 e。两支各将一颗 Na⁺ 变成无普通非键作用的虚原子，保留单侧平底约束。

在仓库根目录可先只读预览。预览只检查比较和模板，不会选择离子。

```bash
./run_fep.sh h-NbBCII10 11 --comparison p602__to__p602_f035_rep11 --dry-run
./run_fep.sh h-NbBCII10 11 --comparison p602__to__p602_f035_rep11 --status
```

1. 等[第 10 步](../10_hybrid_topology/README.md)完成后，用 `--check-inputs` 复核两支各自的确认表、掩码及 `coions.json`。复合物约束覆盖 CD3 和 VHH 的共用 Cα，游离态只覆盖 VHH。原子序号来自本支混合拓扑。
2. 用 `--prepare` 写本阶段输入，检查 `run_manifest.json`、`ions.RST` 和生产输入的 `mbar_lambda`。此操作不启动 Amber。
3. `--validate` 会调用 PMEMD。重点查看 λ=1 关闭约束后单独移动 Na⁺ 的能量和力，以及打开约束后的入墙和周期像对照。每支需独立通过。查看[完整验收条件](../../window_sampling/README.md#4-端点与补偿离子验收)。
4. 正式 `--run` 后保留生产段的所有跨状态能量。后续分析要复查离子接触、重叠和重复性。固定 HIE 给出的是指定微观状态下的相对结合自由能，pH 7.35 的多质子化态加权不包含在本步骤中。
