# 第 3 步 · h-NbBCII10 HIS 质子化

[确认表](his_review.csv) · [逐结构证据](his_details.csv) · [异常清单](his_exceptions.csv) · [E105H 与 CD3 的判断依据](HIS_RESULTS.md)

[调用脚本](review_his.py)对每份含 HIS 的 PDB 单独运行 PROPKA 和 Reduce，结合 pKa 与局部氢键判断。CD3 的 D89、E61、E81 各确认一次。VHH 的 H105 分两支复核，固定微观态 FEP 要求最终模板一致。

**本批 pH 7.35** 下，`p602_f035_rep11` 的 E105H 在复合物和游离态的 pKa 分别为 6.09 和 6.14，两支均选 HIE。GLU⁻ 变为中性 HIE，Δq = +1 e。该位点对探针半径敏感。主表 5 项由助手按授权代填，D89 的短接触仍需复查。

## 在仓库根目录复查

```bash
./run_fep.sh h-NbBCII10 3 --all --check-review --ph 7.35 --verify-all
./run_fep.sh h-NbBCII10 3 --all --status --verify-all
```

以上只验表和已有文件。新批次按以下顺序处理。

1. 两支第 2 步 PDB 齐备后，执行 `./run_fep.sh h-NbBCII10 3 --all --suggest --ph 7.35`。
2. 只编辑主表 G–I 列。接受 F 列时 G 留空，覆盖或补填时选 `HID`、`HIE` 或 `HIP`。H 填 `YES`，未决定则保留 `PENDING`，I 记录理由。
3. 用上方第一条命令验表，通过后用 `--run` 在相同 pH 下[生成输入](prepare_leap_pdb.py)。更新决定前先归档旧结果。[分组和缓存规则](../../his_protonation/)

## 按设计查看 LEaP 输入

20 份 `leap.pdb` 保留第 2 步重原子坐标。每份旁边的 `templates.csv` 和 `his_decisions.json` 记录最终模板与确认依据。[文件核验表](stage3_handoff.csv) · [第 4 步建模](../4_build/)

| 设计 | CD3–VHH | VHH |
|---|---|---|
| p602 | [复合物](CD3-VHH/p602/parent/leap.pdb) | [游离态](VHH/p602/parent/leap.pdb) |
| p602_f015_rep11 | [复合物](CD3-VHH/p602/offspring/f015_rep11/leap.pdb) | [游离态](VHH/p602/offspring/f015_rep11/leap.pdb) |
| p602_f025_rep8 | [复合物](CD3-VHH/p602/offspring/f025_rep8/leap.pdb) | [游离态](VHH/p602/offspring/f025_rep8/leap.pdb) |
| p602_f025_rep9 | [复合物](CD3-VHH/p602/offspring/f025_rep9/leap.pdb) | [游离态](VHH/p602/offspring/f025_rep9/leap.pdb) |
| p602_f035_rep0 | [复合物](CD3-VHH/p602/offspring/f035_rep0/leap.pdb) | [游离态](VHH/p602/offspring/f035_rep0/leap.pdb) |
| p602_f035_rep6 | [复合物](CD3-VHH/p602/offspring/f035_rep6/leap.pdb) | [游离态](VHH/p602/offspring/f035_rep6/leap.pdb) |
| p602_f035_rep8 | [复合物](CD3-VHH/p602/offspring/f035_rep8/leap.pdb) | [游离态](VHH/p602/offspring/f035_rep8/leap.pdb) |
| p602_f035_rep9 | [复合物](CD3-VHH/p602/offspring/f035_rep9/leap.pdb) | [游离态](VHH/p602/offspring/f035_rep9/leap.pdb) |
| p602_f035_rep10 | [复合物](CD3-VHH/p602/offspring/f035_rep10/leap.pdb) | [游离态](VHH/p602/offspring/f035_rep10/leap.pdb) |
| p602_f035_rep11 | [复合物](CD3-VHH/p602/offspring/f035_rep11/leap.pdb) | [游离态](VHH/p602/offspring/f035_rep11/leap.pdb) |
