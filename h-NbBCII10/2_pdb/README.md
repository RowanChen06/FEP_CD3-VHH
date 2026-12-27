# 第 2 步 · 二硫键复核与 PDB 编号

本项目已接入通用二硫键复核。按第 1 步筛选后的 10 个设计、20 个体系独立生成建议。当前只接入脚本，尚未为此框架生成二硫键复核表或第 2 步 PDB。

- `disulfide_review.csv` 是人工主表，每对共享 CD3 键确认一次，VHH 每个设计的每对键确认一次。
- `disulfide_details.csv` 按体系列出实测距离、键角、χ₃ 及参考结构信息。复合物和游离态分别测量。
- `disulfide_exceptions.csv` 只列带警告的结构与配对。当前距离提醒范围为 1.80–2.30 Å。

## 操作

从仓库根目录执行。生成建议、检查决定和写入结构是三个独立操作。每个操作都使用本项目的清单及输出目录。

```bash
# 基于第 1 步 CIF 生成复核表，不写 PDB
./run_fep.sh h-NbBCII10 2 --all --suggest

# 只读复查，待确认、HOLD、来源变化或只读列有误均返回非零状态
./run_fep.sh h-NbBCII10 2 --all --check-review --verify-all
```

**只编辑 `disulfide_review.csv` 的 G、H、I 三列。** 接受 F 列的 `KEEP` 时 G 列留空，H 列逐项从 `PENDING` 改为 `YES`。需要暂停时 G 列填 `HOLD`，I 列可写理由。共享键的决定应用于整批 CD3，VHH 的决定应用于该设计的两支。确认仅保留预定连接，不能解除距离超限或更改配对。

- `--all` 沿用第 1 步按父代筛选后的代表设计。建议先完成整个 Framework 的评估再确认。使用 `--design ID` 追加或复查单个设计时，原有共享配对的成员仍会核对。即使指定 `--system`，复核也检查两支。
- `--verify-all` 会从 CIF 重新核算几何。否则在核对来源、配对和只读数据后复用已测数值。重复建议保留依据未变的人工选择。三张表请一起归档。
- 全部相关决定通过后才可另行执行第 2 步 `--run`。已有且核验一致的 `system.pdb` 和 `residue_map.csv` 会跳过，不覆盖已有文件。`--status` 只检查已有产物，不能代替人工确认。第 3 步生成 HIS 建议、写 LEaP PDB 和第 4 步建模前也会核对二硫键决定。
- [本阶段调用脚本](review_disulfides.py) 通过[公共入口](../fep_common.py) 调用[根目录二硫键子程序](../../disulfide_review/)。项目配对来自 [residues.py](../residues.py)，转换仍由 [cif_to_pdb.py](cif_to_pdb.py) 完成。
