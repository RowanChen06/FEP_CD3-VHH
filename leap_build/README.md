# 第 4 步 · Amber 显式溶剂建模

[ADI 结果](../ADI-98218_seed_10086/4_build/) · [h-NbBCII10 结果](../h-NbBCII10/4_build/) · [建模参数](../config/simulation_config.toml) · [程序路径与 CPU 并发](../environment/server.env)

## 运行和复用

在仓库根目录用 `./run_fep.sh --list-frameworks` 查看框架名，替换示例中的 `fw`。以下命令只预览和核验。

```bash
fw=ADI-98218_seed_10086
./run_fep.sh "$fw" 4 --all --dry-run
./run_fep.sh "$fw" 4 --all --status --verify-all
```

首次建模用 `./run_fep.sh "$fw" 4 --all --run`。用 `--design ID` 替换 `--all` 可缩小范围，`--system VHH` 只处理游离态。默认并发取 `FEP_CPU_JOBS`，可用 `--jobs` 调整。

通过核验的端点将直接复用。第 4 步只比较配置中的 `[model]`、`[ions]` 和 `[checks]`，改后续 MD 参数不会触发重新建模。输入或产物不匹配时，先核对 `build.complete.json` 和 `build_provenance.json`，保留原结果。

## 建模原理

1. 复核第 2 步二硫键和第 3 步 HIS 模板，保留 D/E 链的 NME 和 H 链自由端。用 tleap 的内部编号映射核对重原子和连接关系。
2. 用 ff14SB、TIP3P 建截角八面体试盒，初始缓冲 14 Å。先加反离子中和，再用 `addIonsRand` 添加背景 NaCl。盐对数按目标浓度 0.154 mol/L × 试盒体积（L）× 阿伏伽德罗常数取整。
3. 核验正式拓扑、坐标、键、周期盒和电荷。下游使用 `system.prmtop` 与 `system.inpcrd`。保留这两份文件才能复用同一组随机离子位置，`solvated.pdb` 供查看。

## 怎样看汇总

| 文件或字段 | 判断方法 |
|---|---|
| `build_summary.csv` | `BUILT` 新建，`SKIP` 已核验并复用，`FAIL` 查看错误。`quality=REVIEW` 时查 `build_warnings.csv` |
| `realized_salt_M` | 按正式盒体积折算的背景盐浓度。`mobile_ion_strength_M` 另计中和离子 |
| `delta_charge_vs_parent_e` | 同一支子代减父代的溶质电荷。两支应一致，非零时进入[补偿离子复核](../hybrid_topology/) |
| `min_image_gap_A` | 溶质与周期镜像的最近重原子距离，默认低于 28 Å 提醒 |
| `initial_ions.csv` | 初始离子坐标和最近接触。距 CD3 和 VHH 均不超过 5 Å 标记为界面离子 |

默认还检查离子到溶质重原子小于 2.0 Å、离子间小于 2.5 Å、HIS 环到其他链小于 2.8 Å 等短接触。配合 `residue_map.csv` 定位原子，在[第 6 步](../md_workflow/)对照最小化结果。
