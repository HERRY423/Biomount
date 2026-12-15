# 从已安装的本地版本导出 Parquet，按坐标查记录

`bm data columnar` 在本地读取指定版本的 SQLite 索引，按批写出 Parquet。它不会切换活动版本，也不会更新上游数据库。原有的 SQLite 导入、查询、冻结和 [ClinVar 差量比较](clinvar-delta.md) 仍只需要 Python 标准库。

## 离线复查一个 ClinVar 位点

先在仓库根目录安装可选依赖。安装步骤可能需要访问软件包源。准备好依赖后，以下演练只读取随仓库提供的历史数据。

```bash
python -m pip install '.[columnar]'
work=$(mktemp -d)
python examples/public-drift/demo.py --work "$work/case"
export BIOMOUNT_DATA_DIR="$work/case/recipient/data"
bm data columnar export --dataset clinvar-variants --release private-slice \
  --assembly GRCh38 --out "$work/clinvar" > "$work/export.json"
id=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["projection_id"])' "$work/export.json")
bm data columnar verify "$work/clinvar" --expect "$id"
bm data columnar query "$work/clinvar" --pinned --expect "$id" \
  --chrom 7 --start 140781691 --end 140781691 --limit 10
```

查询应命中一条 `VCV000598618.1`，审核星级为 1。示例使用两个历史位点构成的模拟私有切片。真实项目请使用自己的数据目录、发布标签和独立保留的投影摘要。也可在仓库根目录用 `python -m biomount columnar` 代替 `bm data columnar`。

## 选择校验范围

| 命令 | 校验内容 | 使用场景 |
| --- | --- | --- |
| `verify` | 重算本地原件、SQLite 索引和整个 Parquet 的 SHA-256，检查全部证明，逐行重放源记录并检查行组范围 | 首次接收、定期完整检查 |
| `query` | 核对当前登记的指定发布，检查全部文件摘要及 v2 证明，不逐行重放 | 需要确认本地发布仍与导出时一致 |
| `query --pinned --expect ID` | 核对指定 v2 投影的清单、文件大小、认证过的页脚和实际读取的数据块 | 对已经验证并独立保存 ID 的投影做点查或小批量查询 |

两种查询都核对目录文件清单、投影 ID、列类型和行数。仅给出 `--expect` 会保留默认全量检查。旧的 v1 文件仍可 `query` 和 `verify`，使用按块校验前需要从本地发布重新导出。

请从可信导出或完整复核后独立保管的记录取得 ID。外部提供的目录应先针对可信本地发布执行 `verify`，核对独立渠道给出的摘要。直接从待查目录复制 ID 无法防止整个目录被替换。按块查询固定在所选投影，不检查当前登记库，也不能发现所有未读块的损坏。结果的 `verification.scope` 为 `pinned_blocks`，`source_rechecked` 为 `false`。本地摘要无法证明发布者身份或临床适用性。

在同一进程连续查询时，可以复用已校验的页脚、行组范围、文件描述符和内存数据库。接续上面的示例运行。

```bash
python - "$work/clinvar" "$id" <<'PYTHON'
import sys
from biomount.columnar import open_pinned

with open_pinned(sys.argv[1], expect=sys.argv[2]) as query:
    for pos in (140781691, 140781692):
        hit = query("7", pos, pos, limit=10)
        print(pos, len(hit["records"]), hit["verification"])
PYTHON
```

句柄只能在上下文内顺序使用。数据和证明块的缓存限于单次调用。第一次结果计入打开页脚的读取量，后续调用沿用已经认证的元数据。目录被替换时，已打开的句柄仍指向原文件。重新打开句柄才会选择当前目录中的文件。

## 查询 gnomAD 切片

如果已通过 `biomount data slice gnomad` 导入 GRCh38 的 gnomAD r4 外显子切片，且登记的标签为 `panel`，可在该项目的 `BIOMOUNT_DATA_DIR` 下读取该发布。请将输出写到登记库外的新目录。

```bash
bm data columnar export --dataset gnomad-sites:gnomad_r4:exome \
  --assembly GRCh38 --release panel --out ./exomes
bm data columnar verify ./exomes
bm data columnar query ./exomes --chrom 11 --start 5227001 --end 5227003
```

- 查询范围采用 **1 基闭区间**，按代表位点的起始位置匹配。ClinVar 使用 `PositionVCF`。gnomAD 使用本地索引的等位基因表示，若为 SPDI 则用碱基间起点加一。左移后的 indel 起点可能与原始 VCF 行不同。跨越区间但起点在区间外的记录不会返回。
- ClinVar 保留指定组装上每个 VariationID 的聚合记录。没有位置的记录仍写入文件，无法通过坐标命中。复核原始重复行和完整成员关系请查本地源库。
- gnomAD 每个代表等位基因一行，保留所选分层中报告的 AC、AN、AF 和过滤信息。`joint_ac` 与 `joint_an` 来自额外的 joint 字段。未报告的值保留为空。切片缺失或查询结果为空都无法证明该等位基因在人群中不存在。
- 默认最多返回 100 行，可用 `--limit` 指定 1 到 1000。结果中的 `truncated` 为真时，请缩小窗口。Arrow 依据行组统计跳过不相交的行组，统计缺失时保守读取。DuckDB 在内存中过滤、排序并限制输出。查询不接受自定义 SQL。

## 数据块如何校验

v2 导出目录含 `records.parquet`、`records.merkle` 和 `manifest.json`。清单记录组装、版本、源文件和索引摘要、行数、Parquet 字节长度、整文件 SHA-256 与 Merkle 根。投影 ID 覆盖这些字段。导出时只需顺序读一遍 Parquet 即可同时计算整文件摘要和树。

- 每个 64 KiB 数据块的叶摘要为 `SHA256(0x00 || 块内容)`。最后一块保留实际长度。证明文件逐层保存 32 字节摘要，每页至多 128 个。上层摘要为 `SHA256(0x01 || 该页摘要字节)`，最后一页不填充。表的字节长度确定每层偏移和证明文件总长度。
- 查询从可信根向下校验每个所需证明页，再核对数据块。只将已校验的字节交给 Arrow。DuckDB 关闭外部访问，只接收 Arrow 批次。时间戳和文件长度无法代替内容校验。
- 读取量取决于 Parquet 页脚大小、命中行组和证明路径。宽区间、位置分散、行组范围重叠或缺失统计时仍可能读取大部分文件。小表可能完整落在一个块内。行组范围判断会遍历页脚中的行组元数据。
- `data_bytes_read` 和 `proof_bytes_read` 是读取器取得的实际字节数，可能含重复读取，不含 JSON 清单，也不代表物理磁盘流量。`groups_read` 统计选入扫描的行组。原件、投影和查询结果都可能暴露研究范围，请按原数据的权限和分发条款保存。

## 离线测量

在仓库根目录运行。脚本仅在临时目录生成合成 TSV、真实 SQLite 索引及 Parquet 投影，先执行完整校验，再逐点比对三种查询结果。

```bash
python -m benchmarks.columnar --rows 350000 --queries 11
```

一次共享 Linux 环境实测使用 Python 3.12.14、PyArrow 26.0.1 和 DuckDB 1.5.6。35 万条合成记录产生 86 个行组，Parquet 共 9,335,852 字节，证明文件 4,640 字节，原 TSV 和 SQLite 共 89,199,819 字节。11 个不同坐标的按块查询每次只选入一个行组，数据加证明读取中位数为 296,524 字节。

同一轮中，预热后默认查询、每次重新打开投影的按块查询和复用句柄的查询中位数分别为 293.07、61.49 和 17.38 毫秒。新 Python 进程运行一次按块查询约 1.32 秒，完整 `verify` 约 3.90 秒。测量没有清除操作系统页缓存，共享负载会影响时间。此次规模不足以证明 10 GB 文件上的延迟目标。


The writer converts 4,096 Python rows at a time to typed Arrow buffers and
combines them into 65,536-row Parquet groups. Only the tail may be smaller.
Scanning keeps its small batch size. Existing Merkle descriptors remain
valid for their original files. Re-exporting creates a new file and digest.
