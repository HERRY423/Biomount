# ClinVar 独立留出集

这里用公开月度归档建立一批新的双人复核案例。抽样只读 2021 年 6 月基线。先锁定名单，再按名单读取后期归档。两个阶段各生成一个独立摘要。整个脚本仅访问本地文件，最后只生成盲审材料和空表。尚无人工标签、独立一致率或临床有效性结论。

## 从轻量样本离线重放

在仓库根目录运行。将 `SAMPLE` 指向随复核材料提供的 `sample/`，其中含 `selection.json`、`baseline.tsv`、`followup.json` 和 `current.tsv`。不需要数百 MB 的全表。

```bash
work=$(mktemp -d)
python examples/claim-holdout/build.py replay --sample "$SAMPLE" --out "$work/run"
```

脚本按固定样本 ID 校验两份切片和行摘要，从基线单独生成 `rules.json`，为两侧分别运行离线 `data install` 与 `freeze`，再调用 `bm claim adjudicate prepare`。临时数据目录相互隔离。两份小表不声明完整发布。记录中没有真实 VCV 修订号，程序不会生成 `VCV` 列。项目与规则、`sample/`、两份 `snapshots/`、`blind/` 及本次运行的 `manifest.json` 一并保存在新目录。软件变化可能改变快照和面板 ID，请按本次面板 ID 归档表格。

交给每位复核者的材料包括[说明](review.md)、`blind/source.tsv`、`blind/sources.json`、`blind/cases.json` 和对应的一份空表。两份原始切片可用于复核定位。按所在机构的授权及快照来源条款管理分发，保留 ClinVar 和 MyGene.info 来源说明。请勿把程序判定或另一位复核者的回答混入材料。

## 从月度全表核对

两份输入各需带同名加 `.json` 的元数据文件，至少包含原始 URL、归档目录的 Released 时间、压缩字节数、压缩文件 SHA-256 和除表头外的行数，对应键为 `url`、`released`、`bytes`、`sha256`、`rows`。如提供 `uncompressed_sha256`，同时校验解压内容。源文件 SHA-256 是本地校验指纹，不能证明发布者身份或首次公开时间。

```bash
work=$(mktemp -d)
python examples/claim-holdout/build.py select \
  --baseline "$ARCHIVES/variant_summary_2021-06.txt.gz" --out "$work/selection"
python examples/claim-holdout/build.py attach --selection "$work/selection" \
  --current "$ARCHIVES/variant_summary_2026-12.txt.gz" --out "$work/sample"
python examples/claim-holdout/build.py replay --sample "$work/sample" --out "$work/run"
```

| 归档 | Released 日 | 文件 SHA-256 |
| --- | --- | --- |
| [基线](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/2021/variant_summary_2021-06.txt.gz) | 2021-06-03 | `85f222343c1c25c1a82ac9aa5b8d33b933eab59a329d9315015939e8b47f0f02` |
| [随访](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/variant_summary_2026-12.txt.gz) | 2026-12-03 | `7d914c8f4bb038110e3a3f79ae6771459a0c4df5b457f72a484fd16cc0cbf647` |

- `selection.json` 的 SHA-256 为 `51386c296315d27b64849e0a04cb79152b9bfb43376b373019598734233e64a8`。该文件记录旧面板摘要、基线归档指纹、各基因候选数、哈希次序、逐条身份、来源行号及内容摘要。
- `followup.json` 的 SHA-256 为 `1dd5a3b4bb59f5a4cc387cb0ffcf9d1f333990f56d93556ca53eaa50838d40b1`。它同时绑定基线选择摘要与后期来源。只有确需使用预留的 2024 年 1 月替代归档时，才在重放中用 `--expect` 明确提供该次 `attach` 的样本 ID。不同随访日期须单独标明。
- 切片保留月表原始表头与整行字节。来源行号从 1 开始，表头为第 1 行。每行 SHA-256 计入原始行尾。基线切片按入组选取顺序排列，后期切片按来源行序排列。需要复查全体候选或缺失情况时，重新执行 `select` 和 `attach`，与交付的四个小文件逐字节比较。仅凭切片不能独立证明全表没有其他行。

## 预定抽样规则

1. 从基线 1,908,821 行中筛选 GRCh38、单个默认基因、明确的单碱基替换。染色体为 1 至 22、X 或 Y，VCF 位置为正数，参考碱基和替代碱基均为 A、C、G、T 且不同。VariationID 和 AlleleID 都必须是正数，且在 GRCh38 中各仅出现一次。分类和审核文字必须可按[原公开对照面板的映射](../../benchmarks/recheck_vcv.py)解释。
2. 排除[旧面板](../../benchmarks/results/recheck-vcv-pairs.json)两侧任一 VariationID 或 AlleleID 重合的行。得到 88,368 个候选。对每个候选计算 ASCII 串 `biomount.claim-holdout.v1|VariationID|AlleleID` 的 SHA-256，两个编号均使用十进制原值。按哈希升序先为每个默认基因取一条，再按相同全局顺序补齐 50 条。40 个基因均有代表。该分层抽样不代表全库分布。
3. 每条规则要求分类代码等于基线，审核星级仍落在基线所在的二星分界组。只按已选 VariationID 查找后期所有 GRCh38 行。即使后期缺失、多行、坐标变化或分类无法解释，也不补抽、不删案例，不用后期结果调整规则。缺失或多行时，人工核对表保留案例和日期，后期两个值留空。
