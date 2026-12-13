# 从已安装的本地版本导出 Parquet，按坐标查记录

`bm admin columnar` 在本地读取指定版本的 SQLite 索引，按批写出 Parquet。它不会切换活动版本，也不会更新上游数据库。原有的 SQLite 导入、查询、冻结和 [ClinVar 差量比较](clinvar-delta.md) 仍只需要 Python 标准库。

## 离线复查一个 ClinVar 位点

先在仓库根目录安装可选依赖。安装步骤可能需要访问软件包源。准备好依赖后，以下演练只读取随仓库提供的历史数据。

```bash
python -m pip install '.[columnar]'
work=$(mktemp -d)
python examples/public-drift/demo.py --work "$work/case"
export BIOMOUNT_DATA_DIR="$work/case/recipient/data"
bm admin columnar export --dataset clinvar-variants --release private-slice \
  --assembly GRCh38 --out "$work/clinvar" > "$work/export.json"
id=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["projection_id"])' "$work/export.json")
bm admin columnar verify "$work/clinvar" --expect "$id"
bm admin columnar query "$work/clinvar" --expect "$id" \
  --chrom 7 --start 140781691 --end 140781691 --limit 10
```

查询应命中一条 `VCV000598618.1`，审核星级为 1。示例使用两个历史位点构成的模拟私有切片。真实项目请使用自己的数据目录、发布标签和独立保留的投影摘要。也可在仓库根目录用 `python -m biomount columnar` 代替 `bm admin columnar`。

## 查询 gnomAD 切片

如果已通过 `biomount data slice gnomad` 导入 GRCh38 的 gnomAD r4 外显子切片，且登记的标签为 `panel`，可在该项目的 `BIOMOUNT_DATA_DIR` 下读取该发布。请将输出写到登记库外的新目录。

```bash
bm admin columnar export --dataset gnomad-sites:gnomad_r4:exome \
  --assembly GRCh38 --release panel --out ./exomes
bm admin columnar verify ./exomes
bm admin columnar query ./exomes --chrom 11 --start 5227001 --end 5227003
```

- 查询范围采用 **1 基闭区间**，按代表位点的起始位置匹配。ClinVar 使用 `PositionVCF`。gnomAD 使用本地索引的等位基因表示，若为 SPDI 则用碱基间起点加一。左移后的 indel 起点可能与原始 VCF 行不同。跨越区间但起点在区间外的记录不会返回。
- ClinVar 保留指定组装上每个 VariationID 的聚合记录。没有位置的记录仍写入文件，无法通过坐标命中。复核原始重复行和完整成员关系请查本地源库。
- gnomAD 每个代表等位基因一行，保留所选分层中报告的 AC、AN、AF 和过滤信息。`joint_ac` 与 `joint_an` 来自额外的 joint 字段。未报告的值保留为空。切片缺失或查询结果为空都无法证明该等位基因在人群中不存在。
- 默认最多返回 100 行，可用 `--limit` 指定 1 到 1000。结果中的 `truncated` 为真时，请缩小窗口。Arrow 在扫描时按坐标过滤，DuckDB 在内存中排序并限制输出。查询不接受自定义 SQL。

## 完整性和范围

导出目录含 `records.parquet` 和 `manifest.json`。后者记录组装、版本、源文件和索引摘要、行数、Parquet 字节摘要及投影 ID。导出每批最多 4096 行。数据文件大小和单条记录长度仍会影响内存用量。

查询和验证都要求保留原始本地发布，重新核对源文件与索引、投影清单、文件清单、Parquet 字节摘要、列类型和行数。完整计算摘要需要顺序读取文件，即使查询只命中一行。`verify` 还从已验证的 SQLite 索引逐行重建投影，比对每条记录。`query` 跳过逐行重放。外部转入的目录应先执行 `verify` 并使用独立可信的 `--expect`。本地哈希无法证明发布者身份或数据的临床适用性。

列式投影会保留受关注的位点和研究范围。请按原数据的权限和分发条款保存，避免把查询结果写入公共日志。
