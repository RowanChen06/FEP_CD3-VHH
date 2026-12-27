# 第 4 步的共享建模代码

[ADI 入口](../ADI-98218_seed_10086/4_build/run_leap_build.py) 和 [h-NbBCII10 入口](../h-NbBCII10/4_build/run_leap_build.py) 分别读本框架的清单、已确认的结构和模板。两个入口共用 [simulation_config.toml](../simulation_config.toml)。复制项目时请保留根目录的配置和三个共享程序目录 `disulfide_review/`、`his_protonation/`、`leap_build/`。

## 参数放在哪里

| 文件 | 内容 |
| --- | --- |
| [simulation_config.toml](../simulation_config.toml) | 蛋白力场、溶剂模型、盒形、缓冲距离、盐、离子放置和距离提醒阈值 |
| [server.env](../server.env) 或本机的 `server.local.env` | Amber 路径、`TLEAP`、CPU 并发 `FEP_CPU_JOBS`、每进程线程 `FEP_OMP_THREADS` 和可选的版本备注 `FEP_AMBER_TAG` |
| 各框架第 2、3 步的确认表 | 二硫键和逐结构 HIS 模板。pH 取自第 3 步，默认 7.35。第 4 步复查已有决定，不调用 PROPKA 或 Reduce |

[config.py](config.py) 每批读一次配置，拒绝未知字段、非法组合项和非有限数。支持 ff14SB 或 ff19SB、TIP3P 或 OPC、截角八面体或直角盒。修改参数后先预览。Python 3.11 起自带 TOML 解析器，3.10 需安装各框架 `requirements.txt` 中的 tomli。

默认使用 ff14SB、TIP3P、截角八面体和 **14 Å** 缓冲。14 Å 是传给 `solvateOct` 的初始建盒参数，不保证后续每帧都保持该距离。离子使用相应水模型的 leaprc 提供的参数。

**0.154 mol/L NaCl** 约等于生理盐水 9 g/L。由试盒的周期晶胞体积换算盐对数，四舍五入到整数。`N = floor(c × V[Å³] × 10⁻²⁷ × N_A + 0.5)`。先为带电的溶质加入等量反离子，再额外加入 N 对 Na⁺ 和 Cl⁻。零盐时仍保持电中性。汇总中的 `realized_salt_M` 用正式晶胞体积与盐对数计算，`mobile_ion_strength_M` 用全部可移动单价离子的浓度之和除以 2，含中和离子。二者都只描述建模初态。

## 预览、建模和复用

在仓库根目录预览两套参数与体系清单。以下命令不读取结构，不调用 tleap，也不写结果。

```bash
./run_fep.sh ADI-98218_seed_10086 4 --all --dry-run
./run_fep.sh h-NbBCII10 4 --all --dry-run
```

- `--all` 与第 3 步相同，按 `transformation_manifest.csv` 合并重复引用的端点，跳过取消或禁用的比较。可改用一个或多个 `--design ID`，只选一支时加 `--system VHH` 或 `--system CD3-VHH`。
- `--status` 只读检查完成记录。`--verify-all` 可要求大文件也重算 SHA-256。只有 `--run` 会正式建模或更新本次汇总。只用 CPU，可用 `--jobs` 覆盖本次并发。直接运行 Python 且未设置并发时，第 4 步顺序处理。不会自动进入最小化。
- 已核验通过的体系跳过建模，仍计入汇总。原始 TOML 快照仍按字节校验，当前配置只对比 `[model]`、`[ions]`、`[checks]` 三节的全部有效值。仅修改注释或下游参数可复用。旧记录仅兼容本次读取配置和合并汇总的两处已核实版本变更，其他输入、模板、共享代码或输出不匹配时会拒绝复用。先保留旧结果和下游记录，再在独立副本评估新参数，避免混用。
- 失败时保留端点内的 `.build-*` 临时目录并打印路径。只有验证通过才发布 `build.complete.json`。整批配置或人工确认预检失败时不刷新旧表，需先看终端错误。

## 每个体系如何建模

1. 复核第 2 步二硫键和第 3 步 `leap.pdb`、HIS 决定、链顺序、TER 和 SSBOND。保留 D/E 链原有 NME，H 链两端自由。
2. [leap.py](leap.py) 用 `tleap -s` 和显式指定的 leaprc 导出临时 OFF。核对重原子、坐标和内部编号，允许补氢及 VHH 末端 OXT。与标准模板和端基推算的电荷比对，仅为确认过且尚未成键的 CYX 补 SG–SG 键。
3. 在相同模板下先探测水盒，再正式溶剂化并用 `addIonsRand` 放置反离子和盐。核对试盒与正式盒的体积。生成 `system.prmtop`、`system.inpcrd`，另存 `solvated.pdb` 供查看。大体系的 PDB 编号可能回绕，定位以正式拓扑和坐标为准。
4. [quality.py](quality.py) 与本框架 `fill_amber_resseq.py` 核对原子、编号、肽键、封端、二硫键、周期盒、总电荷、水位点数和离子数量。离子与重原子的距离取周期性最短距离。记录每个 HIS 环距其他链最近的短接触，例如 D89 附近。
5. [provenance.py](provenance.py) 分别解析检查、试盒、正式建模日志。保存可核实的程序信息、加载顺序和文件哈希。三个阶段的参数来源或内容不同会中止，无法确认来源时提醒复核。版本备注来自服务器配置。程序不假设 `addIonsRand` 支持外部固定种子，原样复现实例应保留并复用正式拓扑和初始坐标。

## 怎样看表

[report.py](report.py) 在正式运行后按清单顺序写表。全批默认写到各框架的 `4_build/build_summary.csv` 和 `4_build/build_warnings.csv`。单支全批追加体系名，定向选择追加 `_selection_<摘要>`，防止局部重试覆盖全批表。

- 先看 `status`。BUILT 表示新建，SKIP 表示已核验并复用，FAIL 表示失败。失败行列出错误，留空旧指标。
- 再看 `quality`、`review_codes` 和 `review_count`。PASS 表示本轮检查未发现待复核项。REVIEW 保留结果供人工检查，程序不会修改构象或重新随机放离子，也不自动阻断下一步。FAIL 不会发布新的完成记录。警告表含来源、行号、级别和详情，INFO 只作说明。
- `amber_inputs_sha256` 汇总 tleap 入口、可识别的二进制和实际加载的参数内容。同批出现不同摘要时提示 `MIXED_AMBER_INPUTS`，便于检查换机或软件升级后复用的结果。
- `delta_charge_vs_parent_e` 按本设计电荷减同一支父本电荷计算。父本未选或失败时留空。非零变化及两支变化不一致会列入批次复核，提醒后续 FEP 处理电荷变化。逐端点文件不含这些跨体系判断。
- `min_image_gap_A` 是未折回的初始溶质与其非零周期镜像之间最近的重原子距离，`image_atom_1` 和 `image_atom_2` 对应正式拓扑编号。若小于两倍建盒缓冲距离（当前 28 Å），列出 `IMAGE_GAP` 提醒。这个阈值用于检查初态的空间余量，不能等同于非键截断半径。
- 默认复核距离为离子到溶质重原子小于 2.0 Å、离子间小于 2.5 Å、HIS 环与其他链重原子小于 2.8 Å。离子同时距 CD3 和 VHH 重原子不超过 5.0 Å 时标为界面离子，界面判定排除 NME。游离态界面字段留空。这些都是可调整的筛查阈值，不能单凭距离判断结合稳定性。C–N 和 Sγ–Sγ 筛查范围与第 6 步一致，分别为 1.15–1.60 Å 和 1.80–2.30 Å。

| 端点目录中的文件 | 检查内容 |
| --- | --- |
| `inspect/disulfide_map.csv`、`residue_map.csv` | PDB、LEaP、Amber 编号和键的对应关系 |
| `initial_ions.csv` | 每个离子的 Amber 编号、坐标、最近原子、距离和界面标记。原子和残基从 1 开始编号 |
| `build_metrics.json`、`build_warnings.csv` | 单体系数值、几何提醒、零占有率原子以及日志警告 |
| `simulation_config.toml`、`build_provenance.json` | 原始配置快照、pH、程序与力场来源、随机放置方式 |
| `inspect/inspect.log`、`probe/probe.log`、`build.log` | 三次调用的完整输出，同时保留渲染后的命令文件 |
| `system.prmtop`、`system.inpcrd`、`solvated.pdb` | 后续计算的输入与可视化副本 |
