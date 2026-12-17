# 回到某天复核证据

现可用 [ClinVar 月档示例](../internal/round4-validation.md)将固定等位基因面板从 `variant_summary` 原件投影到 `clinvar-summary`。记录键为 `A` 加十进制 AlleleID。该目录和 `clinvar` 的版本化 XML 目录分别保留。月表的有效日来自 NCBI 目录 `Released` 的日期部分，覆盖一天。没有对应行、多行、未列入面板分别显示 `missing_record`、`ambiguous`、`outside_panel`。跨期 VariationID 缺失或变化时，差异状态保留为 `undetermined`。

同一份历史记录可以回答三个不同的问题。上游在某日记录了什么，本地在那天结束时已经收录了什么，以及某个程序何时完整收到了哪些字节。三个问题使用不同证据。

| 时间 | 来源和精度 | 解释 |
| --- | --- | --- |
| 有效期 `effective` 至 `until` | UTC 日期，含起点、不含终点 | ClinVar 发布 XML 优先采用根节点的 `ReleaseDate`。没有这个字段时须由操作者声明日期，标记为 `declared`。默认只覆盖一天 |
| 收录时间 `known` | 导入进程的 UTC 时钟，精确到微秒的表示 | 记录本机校验输入并纳入此版本历史的时间。导入旧档案不会把本机收录日期提前 |
| 送达时间 `delivered` | 实际完整写入后读取本机 UTC 时钟 | CLI 以标准输出刷新成功为边界。Python 调用者也可返回完整接收的字节数。两者都不能证明人已经阅读或认可内容 |

## 离线复现

在仓库根目录运行。两份文件是同一条 APP 记录的历史修订，并非完整发布。这里用各自的 `DateLastUpdated` 声明两个观察日期。它们不能证明上游首次公开日，也不代表两日之间逐日连续覆盖。

~~~bash
work=$(mktemp -d)
store="$work/history"
raw=examples/hybrid-discovery/local

bm exp timeline ingest --store "$store" --source clinvar \
  --input "$raw/clinvar-2.xml.gz" --effective 2021-05-10
bm exp timeline ingest --store "$store" --source clinvar \
  --input "$raw/clinvar-62.xml.gz" --effective 2026-12-07

bm exp timeline view --store "$store" --source clinvar --key VCV000018088 \
  --at 2021-05-10 --at 2026-12-07 --out "$work/views"
cat "$work/views/@2021-05-10/clinvar/VCV000018088/record.json"
cat "$work/views/@known:2021-05-10/clinvar/VCV000018088/record.json"
cat "$work/views/.diff/@2021-05-10..@2026-12-07/clinvar/VCV000018088/record.json"

bm exp timeline read --store "$store" --source clinvar --key VCV000018088 \
  --at 2026-12-07 --receipt "$work/delivery.json"
bm exp timeline verify --store "$store" --view "$work/views" --receipt "$work/delivery.json"
~~~

`@日期` 使用目前收录的档案回看有效日。两次修订的 `fields.review_stars` 分别为 1 和 2。`@known:日期` 同时要求该版本在有效日当天 UTC 结束前已经收录。今天才导入旧档案时，早年的本地视图会显示 `not_known`。文件视图写入新目录，可直接用 `cat`、`grep` 或 `diff`，需要支持路径名中冒号的文件系统。读取这些普通文件不会自动登记送达。

- `--at` 可在 `view` 中重复，系统为相邻日期生成两套比较。`--known-at` 可为 `view` 和 `read` 另设本机收录截止点，如 `2026-12-08` 或 `2026-12-08T10:24:30.123456Z`。本地同日视图不会越过这道截止点。
- `gap` 表示已有资料但没有覆盖所查日期的有效期。`missing_record` 仅表示该期没有所查主键，不能推断为撤回。`conflict` 会列出仍然重叠的版本。两侧只要有一侧缺乏唯一观察值，比较就返回 `undetermined`，`read` 也不会为该缺失值签发送达记录。
- `read` 只向标准输出发送原记录，生成独立回执。`verify` 可重放历史视图和回执，核对当时的版本链前缀、记录摘要，以及项目证据的实际 `ReadSet`。随后追加版本或更正不会覆盖旧回执。核验出错时命令返回 2。

## 建立可核查的版本历史

输入支持[观测站四种来源](../observatory-sources.md)及 `snapshot`。每次导入一份原文件或项目快照。保留资料来源和权威日期说明，并尽可能用 `--sha256` 指定独立渠道获得的源文件 SHA-256 或快照 ID。对于含 `ReleaseDate` 的 VCV XML，可省略 `--effective`，另传的日期必须一致。无发布日期的 EFetch 切片会核对记录更新日期等下限。撤稿表中可识别的通知日期不得晚于声明日期。其他来源的声明日期需要人工核查，工具无法从一个当前版本推算真实历史。

若档案能支持一段有效期，可明确指定 `--effective 2025-02-01 --until 2025-03-01`。日期以自然日为单位。缺少覆盖时不会沿用上次结果，也不在相邻版本间插值。无凭据时请保留默认单日范围。

同日追加不同内容会保留所有候选，直到有人依据来源明确更正。用 `ingest --correct 旧版本ID` 指定要替代的同来源、同生效日版本。多个冲突可重复指定 `--correct`。有效区间也可更正。`known` 早于更正的查询仍能重放之前的判断。版本 ID 来自 `ingest` 输出中的 `release_id`。重复导入相同的活跃版本会返回原 ID。

项目模式下每个历史目录限同一项目和参考组装。使用 `--source snapshot --input 快照目录` 导入，以清单中的证据路径作为 `--key`，如 `gene/HBB/record.json`。同日视图位于 `@known:日期/project/项目名/gene/HBB/record.json`。整个快照和原有敏感信息都将复制到历史目录，请限制该目录、导出视图及回执的访问。只有快照读取使用标准 `ReadSet`，公开档案使用独立的整条记录摘要和送达回执。

## 验证边界

历史目录保存原始字节、按主键建立的本地索引和按收录顺序连接的 SHA-256 版本链。`verify` 会核对原件、重建公开来源索引并校验视图和回执。重建需要临时磁盘空间和兼容的 SQLite 及解析器版本。使用 `--expect` 固定当前链头，使用 `--expect-view` 和 `--expect-receipt` 固定独立保存的视图与回执 ID。完整性验证依赖独立保存的摘要来发现整条链被重写或回滚。

本机时间受系统时钟影响，哈希链无法独立证明历史发生时间。此流程不提供可信第三方时间戳、法律效力认定或真实文件系统挂载。仓库未随附历年完整档案，也未对十余年全库回填做容量验证。
