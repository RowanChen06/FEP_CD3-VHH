# 第 0–11 步操作说明

第 2 步复核使用同级的 [disulfide_review](../disulfide_review/)，第 3 步及下游校验使用 [his_protonation](../his_protonation/)。复制项目时保留相对位置。脚本根据本目录的 [设计清单](design_manifest.csv) 和 [结构索引](0_initial_CIF/structure_sources.csv) 找到输入和端点。各阶段单独调用。第 1–4 步已完成，共 28 个体系。可直接检查[二硫键决定](2_pdb/disulfide_review.csv)、[HIS 决定](3_leap_pdb/his_review.csv)和[第 3 步索引](3_leap_pdb/stage3_handoff.csv)。[第 4 步结果和复核要点](4_build/README.md)包含正式拓扑、初始坐标和[逐体系核验](4_build/stage4_handoff.csv)。第 5 步起请按[构建前进度](README.md#构建前进度)查看每个体系的后续任务，避免重复计算。

## 选择样本

- 第 0–9 步用 `--design ID` 选单个设计，可重复指定。用 `--all` 选择本 Framework 的父代和保留子代中的序列代表。两者互斥。第 3–9 步的 `--all` 从转化清单读取并去重比较端点和已登记的中间端点，忽略已取消或禁用的比较。
- 第 10、11 步用 `--comparison ID` 选择一条比较，可重复指定。也可用 `--all` 选择所有启用的比较。
- 第 0 步另外支持 `--kept`，包含所有父代与保留子代，保留同序列设计的原始文件。也可以用 `--design` 单独核查未保留样本。
- 第 1–11 步用 `--system CD3-VHH`、`--system VHH` 或 `--system both`，默认两支。只允许 `parent` 与 `representative` 角色。重复样本会显示对应的 `canonical_id`，避免覆盖同一目录。
- 每次都需指定操作模式。`--dry-run` 只显示路径或渲染模板，不读取坐标、不生成阶段文件、不调用计算程序。第 0 步用 `--check-only` 只读检查结构，第 1–8 步用 `--status` 只读检查完成记录，第 9 步用它只读复查末态。[第 2 步](2_pdb/README.md)、[第 3 步](3_leap_pdb/README.md) 用 `--suggest` 生成建议，用 `--check-review` 只读验表。[第 10 步](10_hybrid_topology/README.md)先用 `--suggest-sidechains` 生成侧链建议。`--run` 执行所选阶段。第 4 步的 `--run` 会调用 tleap，第 5、7、8、11 步会调用 PMEMD。第 11 步的 `--validate` 也会调用 PMEMD。

### 从第 0 步到第 2 步，哪些子代进入计算

在 [prepare_ecto.py](1_ecto_CIF/prepare_ecto.py) 中，`sequence_plan` 先按 `parent_id` 分组，父代优先。子代按第 0 步的 `ftag` 和数字 `replicate` 升序处理，`rep2` 排在 `rep10` 前。顺序与清单行号无关。

| 条件 | 筛选表中的 role | 独立生成两支结构 |
|---|---|---|
| 每个父代 | `parent` | 是 |
| 子代在 RFD4 上游标记为 `keep=0` | `not_kept` | 否，仅归档 |
| `keep=1`，完整 H 链与本父代相同 | `same_as_parent` | 否，复用父代 |
| `keep=1`，与父代不同，同序列首次出现 | `representative` | 是 |
| `keep=1`，与本父代下已选子代同序列 | `duplicate` | 否，复用先选的子代 |

打开 [逐个设计的筛选表](1_ecto_CIF/sequence_selection.csv)，看 `selected` 判断是否进入第 1 步，看 `reason` 和 `canonical_id` 追溯原因和代表。未通过的子代也可能与某个代表同序列，此时仍保留 `selected=0`。代表的选择只为复用同一序列，不评价构象质量和亲和力。

```bash
# 在当前 Framework 目录执行
python 1_ecto_CIF/prepare_ecto.py --all --dry-run       # 按清单预览，无文件写入
python 1_ecto_CIF/prepare_ecto.py --all --select-only   # 从原件核对 H 链，只更新筛选表
python 2_pdb/cif_to_pdb.py --all --dry-run              # 查看第 2 步接收的设计和体系
```

- RFD4 的 `keep` 已登记在 `design_manifest.csv`。第 1 步不重算上游评分。分组键为父代编号和完整 H 链序列的 SHA-256，不以文件名、CIF 字节或突变数判断序列相同。
- `--all --select-only` 逐份读取第 0 步的 `generated.cif`，核对文件校验值、H 链序列、长度和父子突变。未登记的父代或子代原件会触发错误。第 0 步原件和两份清单均保持不变。
- `--all --run` 自动执行筛选并写表，无需先运行 `--select-only`。校验值与既有筛选记录均未改变时可复用序列核查结果。用 `--all --status --verify-all` 可从原件复核并比对已有筛选表，不写文件。
- 第 1、2 步都会重算代表并核对设计清单的 `role`、`canonical_id`、`endpoint_subdir`。新批次可以先用 `--all --select-only` 独立算出这三列，脚本列出差异并输出筛选表，不修改设计清单。两份名单有冲突时，结构生成和转换会停止，避免把原有比较指向其他结构。`--design` 也不能绕过去重。

## 环境

优先从仓库根目录用 [run_fep.sh](../run_fep.sh) 调用。Pro 6000 统一使用 `amber26`，激活时自动加载 `amber.sh`。先运行 `./run_fep.sh doctor --strict`。换机和用户配置见[根目录说明](../README.md)。

直接在本框架目录用 Python 时，先在终端执行以下两行。示例只激活 Pro 6000 的共享环境。若有本机覆盖项或用户目录补装的工具，请使用根目录入口。

```bash
source /data1/lxg/miniconda3/etc/profile.d/conda.sh
conda activate amber26
```

[项目依赖](../environment/requirements.txt)包括结构解析用的 Gemmi 和轨迹读取用的 netCDF4。只有重新生成 HIS 建议时需要额外的 [PROPKA 与 Reduce](../his_protonation/README.md)。单独验表不需要这两个程序。

第 5–9 步需要根目录的 [md_workflow](../md_workflow/README.md) 与 [simulation_config.toml](../config/simulation_config.toml)。第 4 和 6 步分别调用 `TLEAP` 和 `CPPTRAJ`。第 5 步使用 `PMEMD_MIN`，第 7、8 步使用 `PMEMD`。第 0–3、9 步不需要 GPU。更换机器的操作见[根目录说明](../README.md)。

## 先预览

在本 Framework 根目录运行。示例从清单读取第一个父代，也可以把 `id` 改成已有的子代 `design_id`。

```bash
id=$(python -c 'import csv; print(next(r["design_id"] for r in csv.DictReader(open("design_manifest.csv")) if r["role"]=="parent"))')
python 0_initial_CIF/prepare_sources.py --design "$id" --dry-run
python 1_ecto_CIF/prepare_ecto.py --design "$id" --dry-run
python 2_pdb/cif_to_pdb.py --design "$id" --dry-run
python 3_leap_pdb/prepare_leap_pdb.py --design "$id" --dry-run
python 4_build/run_leap_build.py --design "$id" --dry-run
python 5_constrained_minimization/minimize.py --design "$id" --dry-run
python 6_min_check/check_min.py --design "$id" --dry-run
python 7_heating/heat.py --design "$id" --dry-run
python 8_npt_equilibration/equilibrate.py --design "$id" --dry-run
python 9_endpoint_check/check_endpoint.py --design "$id" --dry-run
```

### 第 0 步的原件和校验

各设计目录已有 `generated.cif`、`af3_ppi_refolded.cif`、`af3_apo_refolded.cif` 三份实体文件。只读取第一份进行准备。后两份供独立参考，不会自动回退到 AF3 文件。

```bash
python 0_initial_CIF/prepare_sources.py --kept --check-only
python 1_ecto_CIF/prepare_ecto.py --all --status --verify-all
```

若缺失 RFD4 原件，可在第 0 步指定 `--rfd4-root /path/to/rfd4-CD3-VHH` 或 `--fetch`，前者使用本地归档，后者仅在缺少文件时联网读取固定版本。只有改用 `--run` 才写入缺失原件。文件与清单不符时拒绝覆盖。第 1 步只使用本地原件。

### 第 1–11 步文件速查

每步脚本在阶段根目录。第 1–9 步的端点输出通常位于 `<阶段>/<体系>/<endpoint_subdir>/`，第 6 步位于 `6_min_check/min2/<体系>/<endpoint_subdir>/`。同一父代的端点可被多组比较引用。第 10 步改按 `<relative_dir>/<体系>/` 保存每条转换，显式分段时追加转换编号。

| 阶段入口 | 主要文件与检查 |
|---|---|
| [1 · prepare_ecto.py](1_ecto_CIF/prepare_ecto.py) | [筛选表](1_ecto_CIF/sequence_selection.csv)、`structure.cif`、`source.json`。核对代表编号、坐标来源、异常几何和占有率记录。|
| [2 · cif_to_pdb.py](2_pdb/cif_to_pdb.py) | [review_disulfides.py](2_pdb/review_disulfides.py) 生成 `disulfide_review.csv`、`disulfide_details.csv`、`disulfide_exceptions.csv`。仅在相关决定为 KEEP 且已确认时才写入或复用 `system.pdb`、`residue_map.csv`。Amber 编号暂留空。详见[复核流程](2_pdb/README.md)。|
| [3 · prepare_leap_pdb.py](3_leap_pdb/prepare_leap_pdb.py) | [review_his.py](3_leap_pdb/review_his.py) 生成主表 `his_review.csv`、明细 `his_details.csv` 与异常清单 `his_exceptions.csv`。CD3 每个位点统一确认，VHH 按设计和体系分别确认。只在 `--run` 时写出 `leap.pdb`、`templates.csv`、`his_decisions.json`。保留 CYX 配对和 NME、VAL/LEU 的处理。详见[第 3 步操作](3_leap_pdb/README.md)。|
| [4 · run_leap_build.py](4_build/run_leap_build.py) | 读取[共享建模参数](../config/simulation_config.toml)，核对 LEaP 编号、封端、HIS、二硫键、拓扑、水盒与离子。调用 [fill_amber_resseq.py](4_build/fill_amber_resseq.py) 回填编号。正式运行后查看 `build_summary.csv` 和 `build_warnings.csv`，详见[建模说明](4_build/README.md)。|
| [5 · minimize.py](5_constrained_minimization/minimize.py) | 主链约束 10 → 2，每轮最多 5000 步。两轮均参考 `system.inpcrd`，分别输出 `min1.*`、`min2.*`。查看 `min_summary_min2*.csv`。 |
| [6 · check_min.py](6_min_check/check_min.py) | 在 `6_min_check/min2/` 查看 `min_check_summary*.csv`。逐支核对三帧结构、末态键长、短接触、离子和梯度。复合物另查界面接触保留率。 |
| [7 · heat.py](7_heating/heat.py) | 以通过复核的 `min2.rst7` 为升温起点和约束参考。检查 `heat.out`、`heat.rst7`、`heat.nc` 和 `heat.mdinfo`。|
| [8 · equilibrate.py](8_npt_equilibration/equilibrate.py) | 顺序读取 `heat.rst7` → `npt1.rst7` → `npt2.rst7`，得到 `npt3.rst7`。可按端点[追加无约束 NPT](../md_workflow/#可选续跑与末态确认)。|
| [9 · check_endpoint.py](9_endpoint_check/check_endpoint.py) | 每个端点有 `endpoint_check.csv`。原版 `--all --run` 另写 `endpoint_summary_<体系选项>.csv`。续跑用 `--extension` 单独检查，在 `endpoint_selection.csv` 中确认版本。|
| [10 · build_hybrid.py](10_hybrid_topology/build_hybrid.py) | 每支依次确认侧链、普通离子和移水，变电荷时另确认补偿离子，再按比较建立两支混合拓扑。确认 `hybrid_build_summary*.csv`、端点投影和几何复核结果。详见[本框架示例](10_hybrid_topology/README.md)。|
| [11 · prepare_windows.py](11_window_eq_prod/prepare_windows.py) | 按需弛豫局部水，分支验收端点与补偿离子，按重复、窗口和分段保存 FEP 跨状态能量。见[本框架示例](11_window_eq_prod/README.md)。 |

### 第 10 步

在本 Framework 根目录先只读查看突变与电荷，再核验输入。

```bash
python 10_hybrid_topology/build_hybrid.py --comparison p246__to__p246_f025_rep11 --dry-run
python 10_hybrid_topology/build_hybrid.py --comparison p246__to__p246_f025_rep11 --check-inputs
```

共用 [hybrid_topology](../hybrid_topology/README.md) 和 [hybrid_config.toml](../config/hybrid_config.toml)。`--check-inputs` 需两端的第 9 步报告。`--status` 校验已发布的混合拓扑。筛选使用 NumPy、ParmEd 和 NetCDF 读取库，按 [requirements.txt](../environment/requirements.txt) 检查环境。

按 `--comparison ID` 选择已完成第 9 步的比较。表格在 `10_hybrid_topology/batches/<批次>/`，默认批次为 `sidechain_v1`。

1. `--suggest-sidechains` 生成构象候选。人工确认 `sidechain_review.csv`，执行 `--check-sidechains --verify-all`。遇到 `NO_VALID_SET` 先排查冲突。
2. `--suggest-solvent-ions` 生成普通离子建议。人工确认 `solvent_ion_review.csv`，含 `CLEAR`，再用 `--check-solvent-ions --verify-all` 核对。
3. `--suggest` 按确认后的位置生成移水和补偿离子建议。确认 `after_ions/water_review.csv`，包括 `CLEAR`。变电荷时另确认 `after_ions/ion_review.csv`。
4. `--check-review` 验表通过后，单独用 `--run` 构建混合拓扑。详见[第 10 步](10_hybrid_topology/README.md)。

### 第 11 步

在本框架目录中只读预览一条比较。其余模式和参数见[窗口说明](../window_sampling/README.md)和[共用配置](../config/window_config.toml)。

```bash
python 11_window_eq_prod/prepare_windows.py --comparison p246__to__p246_f015_rep11 --dry-run
```

使用与第 10 步相同的 `--batch`。先 `--check-inputs`，再 `--prepare` 写输入。`--validate` 联合弛豫局部蛋白与水并验证端点。验证通过后，`--run` 对每个 λ 窗口独立最小化、平衡和采样。两种计算模式都可用 `--gpus` 和 `--jobs`。用 `--status` 只读检查，可加 `--verify-all` 重算大文件摘要。

## 本机并发

- 第 5、7、8 步可用 `--gpus 0,2,4` 缩小选卡范围，`--jobs 2` 限制同时运行的端点数。默认每张合格的空闲卡运行一个端点。第 8 步的三段 NPT 在同一张卡上按顺序运行。正在使用的卡自动跳过，任务由其余可用卡动态领取。
- 同一用户跨框架并行运行时，默认共享按 GPU UUID 命名的文件锁。调度在本批启动时查询一次显卡，不会接管其他用户的任务。跨账号或其他软件不受这些锁约束，应预先划定可用卡号。
- 第 3 步的 `--suggest` 和第 4、6、9 步默认并发上限由 `FEP_CPU_JOBS` 给出。第 10 步按 A 端与支路复用输入，`FEP_HYBRID_JOBS` 默认为 1。其余 CPU 步骤默认顺序处理。可通过 `--jobs` 指定本次并发，单线程处理第 1 步可让相邻两支共用一次原件解析。
- `--dry-run` 不探测显卡。批量预览只展开每种体系、每种 H 链长度的首份相同模板。所有目标路径仍会列出。

## 验收和重试

- 第 1–8 步使用临时目录和 `*.complete.json`，记录主要脚本、输入和产物的 SHA-256。第 4 步起，对至少 1 MiB 且大小和修改时间均未变的文件使用快速核对。`--verify-all` 强制按内容校验。匹配的阶段会跳过。未登记的同名文件、输入变化和被改动的产物会阻止覆盖。第 5、8 步分段记录，可以从未完成的段继续。
- 写入端点时使用系统文件锁，进程退出会释放。失败时查看日志中打印的临时目录。因修改参数而需要重做时，先将对应端点的旧产物和完成记录一起移到备份目录，保留依赖的历史文件。脚本不自动删除结果。
- 第 6 步只放行 `PASS` 或 `APPROVED` 端点。仅对 `REVIEW`，人工复核后如决定放行，在 `6_min_check/min2/min_review.csv` 将 `decision` 填为 `APPROVE` 并填写 `reason`，详见[复核说明](../md_workflow/README.md)。
- 第 9 步 `PASS` 代表所列格式和几何检查通过。`REVIEW` 代表有需人工判断的接触或键长异常。`FAIL` 代表文件缺失、数据不一致或检查失败。只要存在 `REVIEW` 或 `FAIL` 就返回非零退出码。这些状态不能证明平衡充分，也不代表结合能排序。
