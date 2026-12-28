# 第 2 步 · ADI-98218_seed_10086 二硫键与 PDB

[确认表 · 18 项](disulfide_review.csv) · [异常 · 29 条](disulfide_exceptions.csv) · [逐结构明细](disulfide_details.csv) · [PDB 和编号索引](stage2_handoff.csv)

[复核脚本](review_disulfides.py)按[预设配对](../residues.py)逐份测量第 1 步 CIF。CD3 每对键确认一次，VHH 每个设计确认一次，两支共用。通过后由[转换脚本](cif_to_pdb.py)写出 `system.pdb` 和 `residue_map.csv`。

## 在仓库根目录复查

```bash
./run_fep.sh ADI-98218_seed_10086 2 --all --check-review --verify-all
./run_fep.sh ADI-98218_seed_10086 2 --all --status --verify-all
```

第一条从 CIF 复算几何并验表，第二条核验已有 PDB。新批次先用 `./run_fep.sh ADI-98218_seed_10086 2 --all --suggest` 生成三张表。只改主表 G–I 列，接受 `KEEP` 时 G 留空，暂停填 `HOLD`，确认后 H 填 `YES`，I 写理由。验表通过后用 `--run` 转换。[判断阈值与复用规则](../../disulfide_review/)

## 本批次的复查重点

28 份 PDB 均已生成。确认表由助手按授权代填，全部保留预设连接。距离用于检查几何，氧化态仍按原模型假设。

| 配对 | Sγ–Sγ 范围（Å） | 短于 1.80 Å 的结构数 |
|---|---:|---:|
| CD3 D37–D73 | 1.6705–1.7834 | 14/14 |
| CD3 D93–D96 | 1.5887–1.8693 | 13/14 |
| CD3 E49–E98 | 2.0088–2.1811 | 0/14 |
| CD3 E119–E122 | 1.7773–2.0320 | 2/14 |
| VHH H22–H95 | 2.1349–2.2103 | 0/28 |

最短的是 [p246_f025_rep2](CD3-VHH/p246/offspring/f025_rep2/system.pdb) 的 D93–D96。`p246_f025_rep1` 的 E34–E35 和 H106–H107 肽键偏短，后者两支都有。在[第 6 步](../../md_workflow/)复查这些位置。

[复合物 PDB](CD3-VHH/p246/) · [游离态 PDB](VHH/p246/) · [第 3 步 HIS](../3_leap_pdb/)
