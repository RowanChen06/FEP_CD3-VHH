# CD3–VHH 相对结合自由能的文献与可复用代码

[第 11 步](README.md) · [参数](../config/window_config.toml) · [ADI 示例](../ADI-98218_seed_10086/11_window_eq_prod/README.md) · [h-NbBCII10 示例](../h-NbBCII10/11_window_eq_prod/README.md)

## 对当前项目最有用的结论

**项目执行路径仅使用 Amber 26 和配套 AmberTools。** 已有的两支体系适合分别做 A → B 平衡态 FEP。第 11 步保存每个抽样构象在全部 λ 下的势能。第 12 步可用 MBAR 估计两支自由能、相邻 BAR 交叉检查，再取复合物减去游离态。直接使用 AmberTools 分发的 FE-ToolKit 分析程序 `edgembar` 即可，不需要引入其他模拟引擎、分析库或拓扑转换。此次核对的公开项目中，尚未找到能直接接收本项目混合拓扑、同时实现 Amber 26 新软核控制和补偿离子单侧下限验收的抗体流水线。

本次按抗体与蛋白突变、带电转换、Amber 哈密顿量和能量分析四个方向检索。优先看 2023–2026 年的工作，保留直接给出 Amber 抗体 FEP 细节的 2022 年研究。下文区分全文、摘要、预印本、官方手册和公开源代码。相近抗体、模式蛋白和简化模型给出的数值都需要在 CD3–VHH 上独立验证。

## 1. 最接近本项目的研究

### Zhu 等，2022，Scientific Reports

[Large-scale application of free energy perturbation calculations for antibody design · 全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9302960/) · [SciSpace](https://scispace.com/papers/large-scale-application-of-free-energy-perturbation-6jbc5br4?utm_source=chatgpt&utm_medium=tool)

| 环节 | 论文中的实现 | 当前项目的选择和差别 |
| --- | --- | --- |
| 估计量 | Amber 记录相邻状态的能量，双向采样结合 BAR | 收集所有状态能量供 MBAR，仍可做相邻 BAR |
| 初始化和采样 | 逐窗推进，做正反向计算，Hamiltonian 副本交换每 0.4 ps 尝试一次 | 每窗从本支 A 浴的混合坐标独立启动，目前没有交换。不同随机种子无法完全替代不同起始构象 |
| 窗口 | 无净电荷改变 12 窗，改变时 24 窗，常规每窗 5 ns，取最后 4 ns，按误差延长 | 默认 16 状态是起点。可用 `charged_lambdas` 单独加密，按实际重叠和收敛性取舍 |
| 选离子 | 在已有离子或可替换的水中，按到蛋白及周期像的最短距离选最远者 | 两支分别按第 8 步 NPT 尾段和第 10 步人工决定，只接受已确认的本支离子 |
| 离子路径 | 文中明确在中性端把该离子电荷置零 | 本项目还要求普通范德华作用一起消失，须做离子移动测试。不能从电荷置零推断 LJ 也已消失 |
| 约束 | 对离子和蛋白中心附近一个 Cα 施加位置约束，报告弹簧常数 1 kcal/(mol·Å²) | 本项目使用多个 Cα 的单侧平底距离下限，逐对求和。几何、体积和势函数不同，参数不等价 |

两点值得带到后续工作。一是把有限计算量优先给重叠不足、重复分歧大或侧链慢交换的转换。二是用不同起始构象评估方向依赖。该论文没有给出本项目 10/16 Å 下限或 16 窗足够的依据。

### 相近的抗体与蛋白体系

| 文献和证据 | 方法观察 | 适用边界及建议 |
| --- | --- | --- |
| [Zeng 等，2023，Antibodies，全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10525649/) · [SciSpace](https://scispace.com/papers/evaluation-of-molecular-simulations-and-deep-learning-213bxmnggi?utm_source=chatgpt&utm_medium=tool) | 抗体识别 TRBC1/2，NAMD-FEP，文中报告 16 个窗口，每窗 0.2 ns 平衡、0.8 ns 采样，正反两个方向 | 靶点与 CD3 不同。作者讨论了变电荷误差和端点加密。不要把双向 16 区间等同于本项目含两端的 16 个状态 |
| [Sampson 等，2024，JMB，摘要](https://doi.org/10.1016/j.jmb.2024.168640) · [分析仓库](https://github.com/schrodinger/protein-fep-benchmark) | 蛋白复合物单点突变 FEP+ 基准，考虑可滴定残基的多种质子化态，标记异常点 | 可借鉴异常分类和人工复核。经验修正依赖其数据、引擎和力场，不直接套给 E105H |
| [Sampson 等，2026，JMB，摘要](https://doi.org/10.1016/j.jmb.2026.169982) · [SciSpace](https://scispace.com/papers/a-functional-investigation-of-antibody-fc-fcrn-variant-ayvinibj2i5y?utm_source=chatgpt&utm_medium=tool) | Fc–FcRn 变体研究中，考虑突变和邻近 His 的耦合改善了部分离群预测，另讨论游离构象 | 两支 HIE 一致可以定义一个明确的微观状态。它不能自动代表 pH 7.35 下所有微观状态加权的结合自由能 |
| [Zhang 等，2023，JCTC，全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC11219094/) · [代码与数据](https://github.com/choderalab/perses-barnase-barstar-paper) | 用 Perses/OpenMM 研究 Barnase–Barstar，分辨侧链转子、界面水和初态造成的采样差异，变电荷路径可将水变为离子 | 适合借鉴慢变量诊断和重复分析。水变离子与既有 Na⁺ 去耦的拓扑和参考态不同 |
| [Novack 等，2025，JCTC，摘要](https://doi.org/10.1021/acs.jctc.5c00703) | 设计小蛋白的扩展系综大批量计算，报告变电荷、炼金原子数量和慢侧链为不确定性来源 | 建议把多点、变电荷和单点中性转换分组复核，避免把汇总误差当作每个候选的误差 |
| [Fujie 与 Ohue，2026，ChemRxiv v2 预印本](https://doi.org/10.26434/chemrxiv.15009337/v2) · [SciSpace](https://scispace.com/papers/protmutmap-predicting-protein-binding-free-energy-changes-t53aol2cgju6?utm_source=chatgpt&utm_medium=tool) · [ProtMutMap](https://github.com/ohuelab/ProtMutMap) | 用多条突变路径和 Huber 回归构建相对自由能网络，公开按方向和支路组织的输入 | 未来有多个父代和冗余边时可参考。当前同一父代直连不同子代的星形图没有回路，不能靠拟合检验闭合 |

## 2. 变电荷时仍需检查什么

- [Petrov 等，2024，JCTC，全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10809403/)比较带电自由能计算策略，强调限制盒总电荷的变化、合理的盒尺寸、溶剂和盐条件。该结论支持两端电中性检查，无法保证某个特定 CD3–VHH 盒子足够大。
- [Grundschober 与 Petrov，2025，JCTC，全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12159973/)在模型体系中考察共同炼金离子的局限，尤其涉及高电荷体系。应记录补偿离子的放置和采样位置，必要时用另一颗合格离子或更大盒子作灵敏度对照。这里没有执行这些计算。
- E105H 的两支分别移除一个 Na⁺ 的普通非键作用，λ=1 仍保留相同形式的距离下限。该约束依赖蛋白构象。即便两支使用相同参数，约束的自由能贡献也可能不同。若用受限路径推断无约束结果，应分别评估每支两端引入与释放约束的代价、离子可用体积和盐环境。不能只扣平均约束能。
- 保持总电荷不变后，不自动叠加针对净电荷变动路径推导的校正。先核实哈密顿量、边界条件和要比较的热力学状态。只有一种盒子和一种离子选择时，剩余有限尺寸偏差尚未定量。

## 3. Amber 26 里 FEP 所需的参数

[Amber 26 手册 §27.1.9](https://ambermd.org/doc12/Amber26.pdf#page=574)单列 FEP 势能采集方法。`icfe`、`ifsc`、`timask` 和 `clambda` 控制炼金路径，`ifmbar=1`、`mbar_states`、`mbar_lambda` 请求一组状态的势能。只有导数的日志缺少 MBAR 需要的数据。手册还将旧的 `bar_intervall` 输入列为弃用选项。本项目只读取引擎可能回显的间隔，不写入这个旧参数。

[手册 §27.1.7，表 27.4 和 27.5](https://ambermd.org/doc12/Amber26.pdf#page=566)给出 `aces26=1` 的可选项和旧选项对应关系。[GPU 选项](https://ambermd.org/doc12/Amber26.pdf#page=571)说明 `gti_cut` 和 `gti_chg_keep` 的含义。当前对变电荷路径同时缩放 SC 内部的普通静电和范德华项，以处理同在软核区域的离子和侧链。该设置影响整个软核区域。探针要检查去耦端残余力及势能响应，还要检查 `gti_nmropt=0` 下约束跨 λ 和跨周期像的行为。手册说明无法替代目标 PMEMD 版本的实测。

[Lee 等，2023，ACES](https://doi.org/10.1021/acs.jctc.2c00697)和 [Tsai 等，2023，Amber 路径设计](https://doi.org/10.1021/acs.jctc.2c00725)的摘要提供缩放和软核设计背景。启用新版输入格式不会自动启动副本交换。[Matsunaga 等，2022，全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9842838/)可用于理解多状态 FEP 数据与 MBAR 估计的关系。

## 4. AmberTools 自带的分析工具

[Giese 等，2025，JCIM，全文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12232920/)介绍 FE-ToolKit 及其 `edgembar` 组件，论文注明软件随 AmberTools 分发。可查阅 [MIT 许可源代码](https://gitlab.com/RutgersLBSR/fe-toolkit)、[作者教程](https://rutgerslbsr.gitlab.io/fe-toolkit/quickstart)和 [Amber 26 第 43 章](https://ambermd.org/doc12/Amber26.pdf#page=1007)。实际服务器安装情况还需用 `doctor` 确认。

| 交接 | 本项目的用法 |
| --- | --- |
| Amber 26 PMEMD | 直接读取已核验的 Amber 拓扑和坐标，生产 `mdout` 中每帧含全部 λ 状态的势能 |
| `edgembar-amber2dats.py` | 按分段索引读取 `mdout`。输出 `efep_tlam_elam.dat` 中第一列为时间 ps，第二列为势能 kcal/mol。tlam 是采样 λ，elam 是评估 λ。逐一核实标签、行数和时间连续性，防止同名文件覆盖和 `--nmax` 截断。即使产生 `dvdl` 文件也不用于估计 |
| `edgembar --mode=MBAR` | 只使用 FEP 全状态能量。XML 的 `target` 是复合物，`reference` 是游离态。两支都按 λ 从 0 到 1 排列。显式设置 `--temp 300` 或配置中的实际温度，手册列出的默认值为 298 K |
| `edgembar --mode=BAR` | 用相邻状态能量核对 MBAR。可结合 `--halves`、`--fwdrev` 分析时间稳定性。时间顺序正反分段和从 B 独立起步的逆向模拟有不同含义 |

第 11 步记录上述交接信息，后续的文件整理和估计属于第 12 步。当前不调用这些分析程序。

## 5. 其他公开代码的调研记录

以下项目均不属于本项目的执行步骤或安装依赖。保留链接供查阅算法与质控思路。

| 优先级 | 项目和入口 | 推荐用法与限制 |
| --- | --- | --- |
| 算法对照 | [alchemlyb 的 Amber 解析器](https://github.com/alchemistry/alchemlyb/blob/master/src/alchemlyb/parsing/amber.py) | 用 `extract_u_nk` 逐段提取相对本状态的无量纲约化势能。先比对本机日志的状态列、间隔和单位，已经乘 β 的数据不要再次换算。这里不需要 `extract_dHdl` |
| 算法对照 | [PyMBAR](https://github.com/choderalab/pymbar) | 按实际去相关样本数给出 `N_k`，用 `compute_free_energy_differences`、`compute_overlap`、`compute_effective_sample_number` 检查 ΔG、重叠矩阵及有效样本数，另做相邻 BAR 对照 |
| 解析器回归检查 | [alchemtest](https://github.com/alchemistry/alchemtest) | 本次另用公开发布的 1.0.0 中 4 份 Amber BACE 去电荷日志检查[解析器](logs.py)。每份识别出 500 个完整的五状态能量块。这些文件只用于检查格式，无法验证 VHH 数值、Amber 26 新软核或约束 |
| 流程参考 | [abag-rbfep](https://github.com/liuchaoustc94-lab/abag-rbfep) 和 [pmx](https://github.com/deGrootLab/pmx) | 抗体–抗原项目提供 AB-Bind 清单、单点与双点任务、质控和 BAR 流程。依赖 GROMACS、pmx、`gmx bar`。不能直接使用这里的 Amber 拓扑。仓库列出的变电荷扩展仍需独立验证 |
| 方法对照 | [Perses 变电荷源代码](https://github.com/choderalab/perses/blob/main/perses/utils/charge_changing.py) | 对照如何从远离溶质的水中选择候选和改变原子分类。当前项目保留第 10 步的 NPT 筛选和人工决定 |
| 数据与异常分析 | [Protein FEP+ Benchmark](https://github.com/schrodinger/protein-fep-benchmark) | 可参考质子化态和异常案例分析。部分文件为 `.fmp`，复现相应分析需要 Schrödinger 环境 |
| 第 13 步备选 | [ProtMutMap 输入清单](https://github.com/ohuelab/ProtMutMap/blob/main/fep_inputs/manifest.tsv) | 参考有方向的边、支路、重复和输入追溯。确认方向、单位与共同参考后才能做网络拟合 |
| 排除 | [ANUBI](https://github.com/ZontaLab/ANUBI) | 其公开流程将 Monte Carlo 与 gmx_MMPBSA 结合，不能提供本任务所需的跨 λ 势能矩阵 |

## 6. 第 12 步使用 AmberTools 时的核查顺序

1. 按 `production_segments.json` 的顺序读取同一窗口的生产段，核对重启时间连续、没有重复帧，平衡段始终排除。对照原始日志中几个构象的 `U_j(x) − U_i(x)` 抽查解析结果，给 `edgembar` 的 `efep` 保持 kcal/mol。
2. 每支分别检查全部 λ 是否有样本、相邻状态是否连通、有无单向低重叠、前后半段和独立重复是否稳定。两支的原子数和状态空间不同，不能把两支样本拼成同一个 MBAR 计算。
3. 核对报告的自由能单位和符号，若已是 kcal/mol 就不再乘 RT。按 A → B 的统一方向核实两支之差。报告各支和差值的不确定度，并保留约束和有限尺寸的评估记录。相邻 BAR 与 MBAR 使用同一批采样，二者一致也不能排除共同采样偏差。

本次仅在文档中提供代码入口，未引入新的运行依赖或复制第三方实现。
