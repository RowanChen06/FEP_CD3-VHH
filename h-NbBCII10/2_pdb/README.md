# 第 2 步 · h-NbBCII10 二硫键与 PDB

[确认表 · 14 项](disulfide_review.csv) · [异常 · 20 条](disulfide_exceptions.csv) · [逐结构明细](disulfide_details.csv) · [PDB 和编号索引](stage2_handoff.csv)

[复核脚本](review_disulfides.py)按[预设配对](../residues.py)逐份测量第 1 步 CIF。CD3 每对键确认一次，VHH 每个设计确认一次，两支共用。通过后由[转换脚本](cif_to_pdb.py)写出 `system.pdb` 和 `residue_map.csv`。

## 在仓库根目录复查

```bash
./run_fep.sh h-NbBCII10 2 --all --check-review --verify-all
./run_fep.sh h-NbBCII10 2 --all --status --verify-all
```

第一条从 CIF 复算几何并验表，第二条核验已有 PDB。新批次先用 `./run_fep.sh h-NbBCII10 2 --all --suggest` 生成三张表。只改主表 G–I 列，接受 `KEEP` 时 G 留空，暂停填 `HOLD`，确认后 H 填 `YES`，I 写理由。验表通过后用 `--run` 转换。[判断阈值与复用规则](../../disulfide_review/)

## 本批次的复查重点

20 份 PDB 均已生成。确认表由助手按授权代填，全部保留预设连接。距离用于检查几何，氧化态仍按原模型假设。

| 配对 | Sγ–Sγ 范围（Å） | 短于 1.80 Å 的结构数 |
|---|---:|---:|
| CD3 D37–D73 | 1.5684–1.7942 | 10/10 |
| CD3 D93–D96 | 1.5484–1.7689 | 10/10 |
| CD3 E49–E98 | 1.9916–2.1341 | 0/10 |
| CD3 E119–E122 | 1.8423–2.0119 | 0/10 |
| VHH H22–H96 | 2.0691–2.1395 | 0/20 |

最短的是 [p602_f035_rep0](CD3-VHH/p602/offspring/f035_rep0/system.pdb) 的 D93–D96。`p602_f035_rep9` 的 H15–H16 和 H96–H97 肽键分别为 1.6552 和 1.0977 Å。每份 PDB 另有 14 个零占有率的侧链原子，位于 H1、H65、H87、H112。在[第 6 步](../../md_workflow/)复查这些位置。

[复合物 PDB](CD3-VHH/p602/) · [游离态 PDB](VHH/p602/) · [第 3 步 HIS](../3_leap_pdb/)
