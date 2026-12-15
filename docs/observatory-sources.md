# 公共观测站如何读取四种输入

每个版本在同一目录提供下表的四份本地文件。[解析模块](../biomount/_feeds/observatory_sources.py) 根据文件头识别 gzip 和未压缩数据。表格采用 UTF-8，允许 BOM。解析器逐条产生主键和公开字段，存储层拒绝同一来源同一版本中的重复主键。周度采集与发布步骤见[发布说明](observatory-publishing.md)。

| 文件 | 公开数据与主键 | 比较范围 |
| --- | --- | --- |
| `clinvar.xml.gz` | [NCBI ClinVar VCV](https://www.ncbi.nlm.nih.gov/clinvar/docs/ftp_primer/) 的无版本 accession，如 `VCV000018088` | VariationID、修订号、记录类型和状态、胚系分类及审核星级、两种口径的提交者数、其他分类的摘要 |
| `mane.txt.gz` | [NCBI MANE](https://www.ncbi.nlm.nih.gov/refseq/MANE/) 的无版本 RefSeq 核酸转录本号 | HGNC ID、基因符号、两套转录本号及其版本、MANE 状态。保留同一基因的多个转录本和非编码转录本 |
| `hgnc.tsv` | [HGNC complete set](https://www.genenames.org/download/archive/) 的 `HGNC:数字` | 基因符号、状态、可用的 Ensembl 基因 ID。基因改名可在原 ID 上比较 |
| `retractions.csv` | [Crossref Retraction Watch](https://www.crossref.org/documentation/retrieve-metadata/retraction-watch/) 的 `Record ID` | 原文和通知各自的 DOI、PMID、日期，以及事件类型。更正、关注声明、恢复与撤稿分别保留 |

## ClinVar 的取值边界

核对依据为 NCBI [周版 XSD 2.6](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/xsd_public/ClinVar_VCV_weekly.xsd)。文件名中的 `ClinVarVCVRelease` 与该模式的根节点 `ClinVarVariationRelease` 不同。解析器支持这两个根名、`ClinVarResult-Set` 和单一 `VariationArchive`，核对 `Accession` 与 `VariationID` 是否一致，并把 `Version` 纳入比较。单条示例和 EFetch 结果只适合抽样验证。

- 仅取 `ClassifiedRecord` 或 `IncludedRecord` 下直属的 `Classifications`。这个节点必需，但其中的四类分类都允许缺省。保留仅含体细胞分类、致癌性分类、`NoClassification` 的记录，以及有变异主体和空分类集合的记录。缺少胚系汇总时，胚系分类、审核状态和星级均为 `null`。组件等位基因、RCV 或单份 SCV 的分类不能填补缺值。
- `vcv_submitters` 来自 `VariationArchive@NumberOfSubmitters`，计整条 VCV 的提交者。`germline_submitters` 只读直属 `Classifications/GermlineClassification@NumberOfSubmitters`。两者各自缺失时保留 `null`，不会互相替代。审核星级按[固定映射](../biomount/data/clinvar-review-stars.v1.tsv)换算，未知审核状态的星级为 `null`。
- 兼容部分旧版 `InterpretedRecord` 和 `IncludedRecord` 的 `Interpretations/Interpretation` 结构。只选择唯一的 `Clinical significance`，保留对应审核状态，未单列胚系提交者数时不推算。尚未对各年完整旧版发布做兼容验证。
- 不要求 VCF 坐标，也不按单个等位基因过滤。非胚系汇总仅记录描述与审核状态的摘要。完整 XML、病例、提交详情和评论不进入差量。比较结果只能说明这些字段在两份输入中的差异。

## 表格字段与校验

- MANE 的 summary 文件至少含 `symbol`、`HGNC_ID`、`RefSeq_nuc`、`Ensembl_nuc`、`MANE_status`。基因组装位置不进入主键。更换 RefSeq 主编号会产生两个单侧记录。若同版出现多行共享去版本后的主编号，构建会中止，需核查具体映射。
- HGNC 至少含 `hgnc_id`、`symbol`、`name`、`status`。名称只用于识别表头。缺少 `ensembl_gene_id` 时对应字段为 `null`。
- Retraction Watch 至少含 `Record ID`、`OriginalPaperDOI`、`OriginalPaperPubMedID`、`RetractionNature` 和 `RetractionDate`。CSV 支持带引号的逗号及换行，容许官方导出在 `Notes` 后的空尾列。缺少 DOI 或 PMID 的事件仍按内部编号保留。日期规范为年、月、日，DOI 转小写并移除常见解析器前缀。标题、作者、机构、原因及备注不进入差量。

对未识别的分类、审核状态、事件标签及不合格式的可选标识等，保留带 `sha256:` 前缀的摘要以识别变化。摘要不能当作原值解释。识别失败的必需主键、表头冲突、行宽错误、XML 结构错误、空输入和损坏的 gzip 都会使整次导入失败。表格单字段长度受 Python 的 CSV 解析上限约束。必须一直读到文件末尾，再采用比较结果。

校验已覆盖仓库内的两次 APP 修订、NCBI [单条 VCV 示例](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/xml/sample_xml/VCV_XML_VCV000091629.xml) 以及 MANE 1.5、HGNC 和 Crossref 文件开头的少量完整行。[离线测试](../tests/test_observatory_sources.py) 使用仓库样例和合成边界用例，无需联网。字段检查和数量下限都不能证明发布完整。尤其是恰好在行边界截断的表格，需结合上游大小、校验和或独立版本记录核对。尚未用四份同周完整原始发布跑通此解析流程。

## Check an offline Parquet release

Install the columnar extra in a trusted environment. Obtain a release separately
from any study data. Select one independent trust path.

~~~bash
bm watch study.vcf.gz --assembly GRCh38 --observatory release --expect "$ID" --text
bm watch paper.md --observatory release --trusted-root trusted_root.json --out review
bm watch paper.md --observatory release --signature manifest.sig \
  --allowed-signers allowed_signers --identity "$PUBLISHER" --fail-on any
~~~

An embedded Cosign bundle always requires an independent trust root and the
official workflow identity. For an offline laboratory, generate a detached SSH
signature using `claim_signing.sign("observatory", manifest_bytes, identity, key)`.
Keep the allowed signers file separate from the incoming folder. A digest pin
establishes byte identity. It does not identify the author. Use
`--max-age-days 14` for an operational freshness check. Historical comparisons
can omit that flag. Sample data requires `--allow-sample`.

The verifier authenticates the canonical manifest and reads every listed shard
before opening a study. A disposable SQLite index contains only public changes.
A VCV may be identified from local alleles on either assembly. A mention of
the new VCV version is counted separately. Other matches are review leads.
HGNC and MANE accept stable IDs and transcript accessions. Retraction Watch
matches original PMIDs and DOIs, including corrected identifiers on either
side. In text it recognizes `PMID:12345`, links to PubMed, `doi:` labels,
DOI resolver links and common bare DOIs in bibliographies. It preserves
balanced parentheses within a DOI. It does not turn unlabelled page numbers
or other integers into PMIDs. A citation identifies a paper to review and
cannot establish that the cited work supports an assertion.
Distinguish corrections, concerns, retractions, and reinstatements
in the private details. No hit is evidence of coverage only when a separate
coverage assertion exists. This changes-only path records missing IDs as
uncovered and never infers a validated match, unchanged study, or retraction.
For private detail use `--show-local-labels --out NEW_DIRECTORY`.
