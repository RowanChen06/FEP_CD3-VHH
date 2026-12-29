# p246 历史三轮最小化与复核

保留 ADI 父代 p246 复合物和游离态的原始文件，以便与两轮重算比较。目录对应[归档前仓库快照 5bc5b2a](https://github.com/RowanChen06/FEP_CD3-VHH/tree/5bc5b2ae8f552b5f122b6c2dc6e8b5d9d40863b2/ADI-98218_seed_10086)。该提交标识归档来源。各轮实际参数、引擎、输入与输出摘要以原 `*.complete.json` 及对应日志为准。

| 位置 | 记录 | 文件数 |
|---|---|---:|
| [5_constrained_minimization](5_constrained_minimization/) | 两支的 `min1.*`、`min.*`、`min3_sd.*`、各轮指标与整批汇总 | 43 |
| [6_min_check/min3_sd](6_min_check/min3_sd/) | 两支的原始检查报告、汇总及人工复核表 | 29 |

历史文件名中的 `min.rst7` 是原第二轮末态，`min3_sd.rst7` 是原第三轮末态。此批未执行第四轮。原检查表以第三轮为准。完成记录内的相对路径保持原样，按归档前框架目录解释。

从本目录运行 `sha256sum -c SHA256SUMS` 可核对 72 个原文件。新计算只读取活动阶段的输入，从已建模的 `4_build/.../system.inpcrd` 开始，依次写入 `min1.*` 和 `min2.*`。历史坐标与人工决定不参与续算和放行。
