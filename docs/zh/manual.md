# Biomount · 离线核对生物证据与研究结论
<!-- mcp-name: io.github.HERRY423/biomount -->

[离线入门](#用公共变更公告检查私有研究) · [研究规则复核](claims.md) · [从更新追到结论和图表](research-updates.md) · [跨机构签名与离线验签](#跨机构签名与离线验签) · [English](../../README.md)

**数据库更新后，论文里哪句话需要改？** Biomount 在本地比较两版记录，列出仍然成立、已失效和缺少证据的条件。同事可以拿着同一份规则和快照，离线复算报告。

## 先找出需要复查的行

在源码目录执行下面的示例，或先[下载 0.4.1](https://github.com/HERRY423/Biomount/releases/tag/v0.4.1)，核对 SHA256SUMS 并安装 wheel。安装后也可直接运行 `bm radar --demo`。

```sh
python -m biomount radar --demo
python -m biomount radar --demo --clinvar-from 2026-11 --out review.json
python -m biomount radar --demo --clinvar-from 2026-11 --check review.json
```

默认演示有 29 条发现，优先看其中 3 条。参考文献中的原文有撤稿公告，VCV000004645 从致病变为意义未明，VCV000021487 出现分类冲突。每条提示都有输入文件序号和行号。演示还会发现两个旧基因名、一个转录本版本不一致和一条 CIViC 记录变动。

原始 nf-core 测试表的 960 行通过 BH 校验，22 行同时缺失两种概率。演示附有独立复算结果。按上游的无截距设计、模拟转录本长度和六份测试样本重做拟合，982 行的基因编号与五个数值列全部对齐。22 行的 Cook 距离都超过阈值 18，关闭 Cook 过滤后原始 p 值全部恢复。只提供原表时，这 22 行仍显示为原因未定。

换成自己的文件时，可同时检查多份材料。下面的第二行把扫描范围缩到最近两期快照。

```sh
bm radar paper.bib cohort.vcf deseq2.tsv
bm radar deseq2.tsv --diagnostics diagnostics.tsv
bm radar paper.bib cohort.vcf deseq2.tsv --clinvar-from 2026-11 --json
```

内置资料编制于 2026 年 12 月 18 日。ClinVar 默认比较 2020 年 12 月与 2026 年 12 月，也可选 2026 年 11 月作为起点。其他来源各有自己的快照日期。VCF 使用明确的组装版本、位置与等位基因做匹配。结果中的 `outside_delta` 表示没有匹配到变化，原因可能是未变，也可能是覆盖不足。`counts` 按出现位置计数，`unique_records` 按来源记录去重。默认展示 10 条，`--limit` 控制展示数量。收据可能含有研究标识，请按原始材料的权限保存。

默认扫描可全程离线。若改用已发布的签名分片，查询范围可能透露访问模式，需要显式开启开放模式并同意分段请求。详见[来源、校验与隐私边界（英文）](../radar.md)。

### 追踪中途出现又消失的冲突

VCV000001333 在 2026 年 4 月和 12 月的汇总标签一致，7 月至 10 月曾有冲突。用 4 月单独选定的 100 万个位点回放 9 份月度快照，发现 106 个位点中途变化后回到起始分组，其中 102 个涉及冲突。另有 583 个位点至少一次无法比较。

进一步核对 4 月全部合格坐标时，GRCh37 有 4,139,397 个，GRCh38 有 4,139,142 个。两套坐标均找到相同的 139 个回到起始分组的 VCV，合计 282 次分组变化，其中 133 个 VCV 曾涉及冲突。同一记录只计一次。可[独立重读 9 份原始月表并逐行校验（英文）](../bioclaimbench-v2.md#audit-every-eligible-baseline-site-in-both-assemblies)。

使用已核对摘要的[本地逐月分片（英文）](../radar.md#follow-a-site-across-months)时，执行 `bm radar cohort.vcf --shards history --expect "$MANIFEST_SHA256" --out history.json`。`intermediate_change` 保留首尾分组相同的中途变化。遇到 `history_gap` 时，比较停在第一个缺口，请先核对缺失原因和位点身份。常规五源筛查仍使用内置目录。

## 复核五种原始研究材料

如果已有可信的 DESeq2 拟合对象，在同一个 R 会话中加载 `source("biomount/deseq2_diagnostics.R")`。使用原对比和实际过滤参数执行 `biomount_deseq2_diagnostics(dds, c("condition", "treated", "control"), "deseq2.tsv", "diagnostics.tsv", alpha=0.1)`。此函数针对默认 Cook 阈值、按均值独立过滤和 BH 校正。请替换示例中的对比字段和组名。核对时加 `--source diagnostics=diagnostics.tsv`，可同时用 `--source family=feature-ids.txt` 提供独立的全集清单。输入表和诊断文件要一起保护。

```sh
bm pack list
bm pack run acmg/clingen-svi-bayesian --demo --summary
bm pack run rnaseq/nf-core-de --demo --summary
bm pack run protein/af3-design --demo --summary
bm pack run paper/live-shield --demo --summary
bm pack run target/evidence-graph --demo --summary
```

去掉 `--summary` 查看逐项判定，用 `--out` 写入新收据，用 `--check` 复算。实际运行时把 `--demo` 换成原始文件，按需要加 `--source 角色=文件` 和 `--set 字段=值`。阅读判定前先看每项规则回答的问题。

| 规则 | 核对重点 |
| --- | --- |
| 变异证据 | 按 ALT 拆分 AF、CSQ 和群体频率，分开显示正负分值。证据冲突或缺失时暂停输出后验概率。 |
| RNA | 核对检验全集与精度，根据明确标记区分 Cook 离群和独立过滤。单细胞复核需要供体和条件标签。 |
| 蛋白 | 1WQJ 的预测 ipTM 为 0.87。预测和参考结构的一条链分别有 62 和 70 个残基。保留文献报告的 865 nM，结合力仍待定。只有组分、拷贝数和文件摘要匹配的实测 Kd 才参与判断。 |
| 稿件 | `supported` 表示找到了应复核的记录。样例中的两篇原文分别有撤稿和恢复公告。 |
| 靶点 | 联结 Open Targets、UniProt、GTEx 和 Chronos。示例覆盖 DepMap 24Q4 全部 1,178 个模型，NRAS 效应中位数为 −0.20591。提供 `--source models=Model.csv` 后还会在每组内先取中位数，再对 1,129 组等权汇总，结果为 −0.20536。两种口径均未达到 −0.5 阈值。GTEx 组织筛选不会改变模型面板。 |

完整输入列、阈值和来源见[规则包指南（英文）](../claim-packs.md)。[BioClaimBench 2.0（英文）](../bioclaimbench-v2.md)提供历史记录复算、百万位点检查、方法学盲题和配对评测。执行 `python -m benchmarks.bioclaimbench.v2 controls` 可离线运行软件对照。模型评测需要另外保存独立运行的原始回答。

让代理读同一组示例时，执行 `python -m biomount --mode offline serve --profile examples/discovery/screens.json`。在 MCP 客户端中先向 `schema_search` 提交 `{"domain":"screen"}`，再向 `epistemic_exec` 提交 `{"script":[{"op":"screen","name":"changes"},{"op":"screen","name":"rna"}]}`。主机在启动时复算，后续只提供固定摘要。真实数据要使用审阅过的 `--out` 文件的 SHA-256，重启服务后文件变化会让原摘要失效。请注意客户端是否会把结果转发给外部模型。详见[主机授权说明（英文）](../mcp-agent.md#read-a-fixed-local-screen)。

## 找出需要重写的两段话

从**本次源码工作区**执行以下命令。演示读入两版已归档的 ClinVar 记录和一份 nf-core 结果，运行中不会调用语言模型。

```sh
python -m examples.discovery.living --out note
```

先看 `note/revised/report.md`，再打开同目录下的 JSON 文件。VCV000598618 从第 1 版更新到第 10 版，星级从 1 升至 2，提交方从 1 增至 3。

| 位置 | 更新结果 | 作者需要做什么 |
| --- | --- | --- |
| 第 3、6、7 段 | 星级、提交方数量和日期已替换 | 核对读数 |
| 第 4、11 段 | “不足两星”从成立变为不成立 | 重写两句依赖这一条件的判断 |
| 其余 13 段 | 绑定的内容没有变化 | 沿用原文 |

在模板里写 `@val:stars`、`@table:record` 和 `@status:below_two`。只有状态引用和显式声明的 `depends` 会触发解释复核。数值或表格会随上游更新。编译器保留原句，让作者处理冲突。它会提示未绑定的数字和可能越界的措辞。作者仍需对自由文本负责。

```sh
bm --mode offline serve --profile note/host.json
```

在 MCP 客户端里用 `schema_search` 查询 `{"domain":"all"}`，然后把 `note/program.json` 交给 `epistemic_exec`。程序只接受有限的 JSON 操作。主机决定可见的数据、工具和接收策略。`bm serve --classic` 保留旧的 14 工具目录。完整模板、统计检查和复算方法见[活文档指南（英文）](../living-reports.md)。

## 让第二个代理独立核对签名证据

```sh
python -m pip install '.[agents]'
python -m examples.discovery.facts --out packets --note note
python -m examples.discovery.facts --replay packets
```

这个合成示例用两把临时密钥对同一规则的两组观测签名。第二个进程只读取签名包和示例公钥，重新验证后生成与 `packets/adjudication.json` 一致的裁决。相反证据出现后，系统暂停自动放行。重复消息不会产生额外票数。真实部署需从独立渠道取得公钥，并使用接收方的日期。打开 `packets/table-audit.json` 可以看到接收方独立复算 nf-core 原表的结果。960 行参与 BH 检验，22 行保留缺失。原表未提供观测日期与撤回检查，接收方仍会暂停自动放行。若要每次都在准入前独立复算，请在接收策略中加入 `"require_table_replay":true`，并在主机上固定公开参照表的锁和摘要。

私有采集经人工确认后，主机先预览逐字段公开清单，再用预览摘要创建新的公开锁。MCP 程序无权自行批准公开。详见[签名、脱敏、远程交接与五种框架接入（英文）](../signed-facts.md)。

## 用旧版格式核对一条结论

从当前源码目录安装（`python -m pip install .`），在新建的公开练习目录内锁定两个版本，给引用加上收据，复算并交给同事。需要验证历史稿件时可继续使用带签名标记的正文。

~~~sh
bm init study
cd study
bm lock
bm cite --locked biomount.lock --key .review-key > draft.txt
bm verify --grounded --locked biomount.lock --key .review-key draft.txt
bm claim --locked biomount.lock --out proof
bm watch --locked biomount.lock
bm trace --locked biomount.lock
bm publish --locked biomount.lock --out crate
bm publish --locked biomount.lock --verify crate
~~~

练习中 `VCV000598618` 的审核星级从 1 升为 2，所以“低于两星”失效，“至少一星”仍成立。把草稿中的星级改为 4 再核对，工具会指出没有匹配的收据。只把两份公开快照、规则、锁文件及 `crate` 交给同事，并通过独立渠道传递摘要。密钥 `.review-key` 由可信主机保管，不能给写作模型或打包分享。这里的发布只写本地文件。缺证据时应报告无法确定，临床使用需另行评估。

### 离线示例

在当前源码仓库根目录用 Python 3.9 或更高版本运行历史演示。它使用随包公开记录，无需联网或安装。

~~~bash
python -m biomount watch --demo --text --html review.html
~~~

打开 `review.html`，可以看到 **3 个字段匹配、4 个字段未覆盖**。ClinVar 记录 `VCV000598618` 的审核星级从一星升到二星，分类保持不变。原来写的“低于两星”需要更正，“至少一星”依然成立。另一条记录的四个字段超出本次覆盖范围，需要另查原始记录。演示采用未签名的历史数据，临床判断需要独立复核。

| 研究任务 | 安装当前源码后的入口 |
| --- | --- |
| 把本地 VCF 或文稿与可信公告对照 | [`bm watch`](#用公共变更公告检查私有研究) |
| 写一份 `.claim` 规则，检查两版证据 | [`bm claim` 演练（英文）](../quickstart.md#test-two-conditions-on-the-same-record) |
| 生成可复算报告、导出单文件审阅页 | [`bm report`（英文）](../report-compiler-v2.md) |

团队可用 [`bm serve`（英文）](../mcp-agent.md) 接入 MCP 客户端，通过 [`bm data`（英文）](../observatory-publishing.md) 管理证据版本。旧项目可继续使用原有 [JSON 研究规则](claims.md)。其他模块见[可选工具（英文）](../optional-tools.md)，历次技术评审和验证记录已移至[归档目录](../internal/README.md)。

## 四项产品能力的离线演练

运行 `python examples/pillars/demo.py --work review-run`，打开 `review-run/graph.html` 查看同一条记录为何产生四种复核结果。`fields.html` 可逐项核对 50 对公开历史记录，`watch.html` 显示公告命中与覆盖缺口。[验收与适用范围](../internal/product-pillars.md)列出了实测结果、合成对照和未验证项目。

- [严格报告编译](../report-compiler-v2.md)与[单文件审阅](../report-browser.md)
- [三值断言](../claims-v3.md)、[持久化索引](../claim-index.md)与[论文和 Notebook 草稿](capture.md)
- [领域索引](domain-evidence.md)与[单细胞、空间数据投影](omics.md)

## 进阶用法

[mcpfs 五项升级与实测](../mcpfs-architecture.md)覆盖无挂载常驻工具调用、按需查询、读取范围记录、本机 Parquet 分块核验和 KVM 运行条件。Linux 上可用 `biomount mount ~/bio --dynamic --observe` 离线按标识查找文件。普通读取只供追查，正式引用仍须固定快照并登记字段。

需要用现有命令行工具浏览证据时，Biomount 也提供 MCP 服务，可用 [openai/mcpfs](https://github.com/openai/mcpfs) 挂载。

- 每个数据库查询都变成一条 shell 命令，例如 `~/bio/tools/gene_lookup --gene TP53`；
- 精选基因档案变成普通文件，例如 `cat ~/bio/resources/bio/gene/TP53/summary.md`；
- 分析 SOP 变成经 SHA-256 校验的 skill，例如 `cat ~/bio/skills/variant-annotation/SKILL.md`。

可在 shell、Nextflow、Snakemake、R、Python 或 HPC 作业中复用这些命令。下方列出完整工具目录。

```text
~/bio/
├── search                                   # 离线检索工具、资源、skill 的名称和描述
├── tools/                                   # 29 个可执行查询（--help 查看 schema）
│   ├── gene_lookup  gene_search
│   ├── protein_lookup  protein_sequence  structure_search  pathways
│   ├── region_sequence
│   ├── variant_normalize  variant_annotate  clinvar_search  gnomad_variant  gnomad_constraint
│   ├── compound_lookup  pubmed_search
│   ├── literature_network  literature_paper  literature_path  literature_export
│   ├── spatial_qc  spatial_spots  spatial_neighbors
│   ├── spatial_expression  spatial_autocorrelation
│   ├── rna_qc  rna_expression  rna_differential
│   └── scrna_cells  scrna_composition  pathway_enrichment
├── resources/bio/
│   ├── about/{README.md,status.json,releases.json}
│   ├── project/<project>/transcriptome/<study>/  # 项目选定的 RNA 证据与图表
│   ├── panel/genes.tsv
│   └── gene/<SYMBOL>/{summary.md,record.json}   # 默认 40 个常用基因，可配置
└── skills/
    ├── biomount-basics/SKILL.md
    ├── variant-annotation/SKILL.md          # 变异注释 SOP（对照 ACMG/AMP 证据项）
    └── gene-dossier/SKILL.md
```

## 在隐私模式查询本地知识

给服务进程设置 `BIOMOUNT_PRIVACY=local`，或在 CLI 子命令前加 `--private`。此模式关闭 Biomount 的 HTTP 请求、后台重试、共享 HTTP 缓存和服务日志。无网络、无缓存的首次启动即可查询随包的 40 个人类基因身份及其数据库 ID。缺少本地覆盖时返回 `local_miss`。基因档案会逐项标记蛋白、ClinVar、gnomAD 等组成部分的可用性。

~~~bash
python -m biomount --private call gene_lookup --gene HGNC:4827
python -m biomount --private read bio://gene/HBB/record.json
python -m biomount --private call variant_normalize --variant "11-5227002-T-A,NC_000011.10:5227001:T:A"
~~~

| 本地数据 | 如何启用 | 可查询的内容 |
| --- | --- | --- |
| HGNC 完整 TSV | `BIOMOUNT_HGNC_TSV` 指向已下载的 complete-set TSV | 已批准的符号、名称和交叉 ID，支持别名搜索 |
| ClinVar 本地索引 | `BIOMOUNT_CLINVAR_INDEX` 指向 `index-clinvar` 的输出 | 基因档案中的分级计数 |
| 参考基因组 | `biomount index-reference --build GRCh38 --fasta genome.fa.gz --store refs`，设置 `BIOMOUNT_REFERENCE_DIR=refs` | 用整条参考序列的 refget 摘要核对 FASTA，随后可离线读取区间和归一化。内置示例仅含 GRCh38 的三个短区间 |
| 已冻结的项目 | 设置 `BIOMOUNT_L0_SNAPSHOT` 为快照目录，`BIOMOUNT_L0_ID` 为预期 SHA-256 | 普通工具可读已收录的基因档案、蛋白 FASTA 和变异注释，溯源保留原快照 ID 和数据来源 |

Linux 挂载可用 `BIOMOUNT_PRIVACY=local scripts/mount.sh ~/bio`。Windows PowerShell 可用 `$env:BIOMOUNT_PRIVACY = "local"`。此设置约束 Biomount 的网络访问。宿主 agent 的联网权限由运行环境控制。显式运行 `freeze`、保存 CLI 输出或使用 shell 历史都会在本地留下相应内容。

## 设置挂载出口和按需安装数据

通过 `BIOMOUNT_MODE` 或子命令前的 `--mode` 选择模式。项目可以设置 `privacy`，挂载采用较严格的一方。项目的 `sample_derived` 接受 `genes`、`variants`、`proteins`、`literature`、`papers`、`spatial`、`transcriptomes`。选择 RNA 研究且省略 `sample_derived` 时，默认将其视为样本数据。非空声明至少启用 `private`。CLI 的 `call --project`、MCP 工具、资源读取、预热和冻结遵循同一策略。

| 模式 | 可用数据及外部请求 |
| --- | --- |
| `open`（默认） | 优先使用已启用且覆盖该查询的本地数据。公共查询可以访问已登记的上游。`BIOMOUNT_PREFER=remote` 选择原有在线查询路径。 |
| `private` | 使用本地数据。项目显式设置 `"allow_public_ids": true` 后，可向指定上游发送校验过的公共标识，例如向 PubChem 查询 CID，向 MyGene 补充 RefSeq 摘要。基因或蛋白本身被声明为样本来源时，同一项目关闭这项补充。参考坐标、等位基因、自由文本均禁止发往公共服务。 |
| `offline` | 全部 HTTP 请求都被拒绝，包括访问本地 HTTP 镜像。数据库文件、内置参考区间和已验证快照可用。 |

`private` 下可显式配置本地 Ensembl REST。回环 IP 和宿主机登记在 `BIOMOUNT_LOCAL_HOSTS` 中的内网主机可用。多个主机名用逗号分隔。显式把 `BIOMOUNT_ENSEMBL_URL` 或 `BIOMOUNT_ENSEMBL_GRCH37_URL` 设为公网地址会使受限模式启动失败。本地 VEP REST 收到坐标变异前，Biomount 会用磁盘上的同组装参考核对 REF。缺失参考时该记录返回 `ref_unavailable`。公共 ID 的查询顺序也会披露研究兴趣，需要完全隔离时可选择 `offline`。旧的 `--private` 和 `BIOMOUNT_PRIVACY=local` 保留原有的零 HTTP、零共享缓存和 `local_miss` 行为。

~~~bash
python -m biomount check --mode private --project examples/hematology.project.json
python -m biomount --mode offline call gene_lookup --gene HBB
~~~

**本地数据目录**由 `BIOMOUNT_DATA_DIR` 指定，默认是 `~/.local/share/biomount`。`data install` 导入已有文件，`data pull` 在联网的维护环境按名称下载。下载前会展示来源条款。对于滚动发布的文件，填入原始文件的发布标识，使用 `--sha256` 可校验已知摘要。UniProt 可从响应头取得发行版本。以 HGNC 为例，以下命令中的文件、版本和网址对应操作者选定的同一份发布物。

~~~bash
python -m biomount data install hgnc --input "$HGNC_TSV" --release "$HGNC_RELEASE" --source-url "$HGNC_URL"
python -m biomount data list
python -m biomount data verify hgnc
python -m biomount data use hgnc "$HGNC_RELEASE"
~~~

| 数据集名称 | 可离线完成的查询 |
| --- | --- |
| `hgnc`、`mane` | HGNC 名称、别名、旧名和交叉 ID，GRCh38 上由 MANE 发布的转录本对。RefSeq 摘要缺失会在 `components` 标明。 |
| `inciteful` | 按项目读取已采集的论文排名、书目元数据和引用路径，导出 BibTeX 或 RIS。支持 OpenAlex、DOI、PMID 和 PMCID。 |
| `gnomad-constraint` | gnomAD v4 格式的 GRCh38 canonical 转录本约束指标，包括 pLI 和 LOEUF。导入时指定所选发布的 URL，例如 v4.1.2 的约束表。 |
| `clinvar` | 从 `variant_summary` 建立分类计数和检索索引。支持基因符号、`HBB[gene]`、rsID、VariationID 和无版本 VCV。自由文本的 Entrez 查询须使用在线模式。 |
| `uniprot-human` | 审核过的人类蛋白身份、名称、长度和重建的 FASTA。可用 accession 或唯一主基因名查询。未收录的功能和结构域标为 `not_local`。 |
| `reactome` | 从 `UniProt2Reactome_All_Levels.txt` 读取人类蛋白的通路。使用 accession 可直接查询，已安装的 HGNC 或 UniProt 可解析基因符号。 |
| `reference:GRCh37`、`reference:GRCh38` | 导入选定组装的普通或 gzip FASTA，按完整染色体校验版本化 refget 摘要，支持区间读取和 REF 校验。可按需只安装部分染色体。 |

安装成功后原子切换活动版本，正在执行的查询继续使用已经选定的版本。原文件、索引和 SHA-256 保存在发布目录。`data verify` 会重算文件摘要并重建索引。查询的 `provenance.data_versions.datasets` 和快照的 `data_versions.by_record` 引用实际使用的发布物。默认安装的基因面板仍含 40 个标识。可用 `check --mode private` 查看当前项目组装下各工具的覆盖范围。

### 在 Linux 上启用本地变异注释和基因目录

**VEP** 使用 Ensembl 的 Perl API 常驻处理分批 VCF。先准备同一组装的离线 cache、已用 `samtools faidx` 建索引的 FASTA，以及 Biomount 做 REF 校验所需的本地参考区间或染色体。以下变量分别指向 cache 根目录、FASTA、cache 发布号和本机已有的官方镜像。在原生 Perl 环境已安装 Ensembl VEP 模块时，可以省略 `--image`。

~~~bash
python -m biomount --mode offline data configure-vep --build GRCh38 \
  --release "$VEP_CACHE_RELEASE" --cache-dir "$VEP_CACHE_ROOT" \
  --fasta "$VEP_FASTA" --image "$VEP_IMAGE"
python -m biomount --mode offline data verify vep
python -m biomount --mode offline call variant_annotate --variant 11-5227002-T-A
~~~

登记时会启动引擎，检查人类组装并记录 cache、FASTA 和索引的 SHA-256 指纹。镜像固定到本地 image ID 或 SIF 摘要，容器以只读方式挂载输入。登记后的 cache 和 FASTA 应按不可变发布物管理。MCP 服务复用同一 worker。同步调用若返回 `BIOMOUNT_PENDING`，用相同参数重试可复用后台结果。一次性 CLI 调用等到本批处理结束。坐标输入、版本化 SPDI 和主染色体基因组 HGVS 单碱基替换可进入 worker。查询超出已登记的 VEP 转录本缓存区间时，保留已经验证的等位基因身份，并返回 `local_miss`。本地 gnomAD 切片能唯一定位的 rsID 也可注释，多义 rsID 会报告 `ambiguous_rsid`。缺少本地映射的 rsID 和转录本 HGVS 在受限模式查找已选快照，缺失时返回 `local_miss`。注释的 `provenance.data_versions.local_vep` 包含引擎、cache、参数、插件和输入指纹。

`--runtime auto` 在省略镜像时使用原生 Perl。对本地 OCI 镜像，按 Docker、Podman 的顺序查找已安装的 ID。对本地 `.sif`，查找 Apptainer 或 Singularity，并固定文件的 SHA-256。也可显式指定运行时：

~~~bash
biomount data configure-vep --build GRCh38 --release "$VEP_CACHE_RELEASE" \
  --cache-dir "$VEP_CACHE_ROOT" --fasta "$VEP_FASTA" --runtime apptainer --image "$VEP_SIF"
~~~

Podman 使用 `--runtime podman --image "$VEP_IMAGE"`。SIF 默认用真实 VEP worker 依次探测 userns、fakeroot 和站点默认权限下的 `--net --network none`。每个新 worker 在接收输入前报告网络命名空间和非回环接口数。自动探测全部失败时登记失败，原有配置保留。在站点已封锁外网的计算节点，可显式用 `--isolation node-offline` 声明该主机的出口条件。此选择绑定主机名，依赖集群管理员的防火墙保证。`data verify vep` 重算输入摘要并实际启动引擎，溯源记录 `network_isolation`、保障来源 `network_assurance` 及观察到的非回环接口数。原生 Perl 标记为 `vep-offline`。stdio 服务在后台启动已登记的本地 worker，`status.json` 的 `vep_workers.GRCh38.state` 变为 `ready` 后可直接提交首批。小面板可提前载入实际特征块，全基因组 cache 按位点读取。项目只预热有变异的组装，快照直接回放冻结结果。

**gnomAD 位点**按项目或 BED 从人类 sites-only VCF、gzip 或 BGZF 文件建立 SQLite 切片。BED 使用从零开始的半开区间。导入和查询共用本地参考上的 VRS 2.0 归一化，重复区中等价的 VCF、SPDI 和 rsID 可取回同一等位基因的计数。相同分层的等价记录若统计冲突，导入会失败并保留原活动发布。项目基因优先采用 GRCh38 的基因 GTF 跨度，其次采用本地 MANE 转录本跨度。精确的外显子或捕获范围可通过 BED 给出。`--data-version` 标识提供方版本，`--release` 标识本地切片。

~~~bash
python -m biomount --mode offline data slice gnomad --dataset gnomad_r4 --stratum exome \
  --release panel-v4.1 --data-version 4.1 --input "$GNOMAD_SITES_VCF" \
  --source-url "$GNOMAD_SITES_URL" --bed "$PANEL_BED"
python -m biomount --mode offline data verify gnomad-sites:gnomad_r4:exome
python -m biomount --mode offline call gnomad_variant --variant 11-5227002-T-A
~~~

项目筛选可将 `--bed "$PANEL_BED"` 换为 `--project examples/hematology.project.json`。切片保留各 ALT 的 AC、AN、AF、纯合计数、FILTER 和输入提供的 FAF95。v4 联合计数来自 VCF 中的 `AC_joint/AN_joint` 或独立 joint 文件。缺数显示为 `null`。默认把未收录的位点视为覆盖缺口。只有确认 VCF 含有所选范围和分层的全部记录时才传入 `--complete-regions`。查询结果会报告各分层覆盖状况，原始 VCF 的 SHA-256 保存在切片的 `source.jsonl` 首行和查询证据中。

本地按 GRCh 组装、refget 和 VRS 2.0 统一索引与查询。同一重复区插入的左式、右式、上下文 SPDI 和可唯一解析的 rsID 都可查到同一计数。`allele_sources` 可追到原始 VCF 行、从 1 起计的 ALT 序号、源文件 SHA-256 和发布版本。同一身份的计数冲突会中止安装，活动版本保持可用。

要报告某分层在有足够检出数据的区域未观察到变异，切片时同时传入 `--complete-regions --callability-bed "$ALL_SITES_AN_BED" --min-an "$MIN_AN"`。BED4 使用同一发布和分层的全位点 allele number，四列依次为染色体、0-based 起点、开区间终点和实测 AN，以制表符分隔。每条染色体内坐标递增且区间互不重叠。文件开头须提供以下四行，值与切片参数对应。

```text
#assembly=GRCh38
#dataset=gnomad_r4
#stratum=exome
#data_version=4.1
```

`--min-an` 指定区间每个碱基的最少已调用等位基因数，缺省为 1，研究项目应按分析要求选取。Biomount 核对 REF、所有等价位置及 indel 两侧锚点，并检查区间内影响判断的未解析记录。`absence_basis` 给出身份和区间，`coverage_details` 保留对应的 AN 区段、最低实测 AN、门槛及覆盖文件摘要。该分层的阴性证据指向给定数据发布。仅声明区域完整、缺数据或 AN 不足时，`found` 为 `null`，复查将相应频率标为 `NOT_COMPARABLE`。全局 `found: false` 还要求 joint 或该数据集的全部所需分层满足条件。已有切片继续支持阳性查询和原哈希校验，需要补充可调用性时可用新的本地 `--release` 从原输入重切，保留原 `--data-version`。

**全基因组目录**用已安装的 HGNC complete set 构建。额外安装 `gene-spans:GRCh38`、`mane`、`gnomad-constraint`、`clinvar`、`uniprot-human` 后重新构建，可加入基因坐标、转录本、约束、分类计数和蛋白功能。基因坐标来自 GTF 的 gene 行，采用 1-based 闭区间。仅有 HGNC 时可使用其 `mane_select` 字段中的版本化转录本对。该字段的来源写入记录。

~~~bash
python -m biomount --mode offline data install gene-spans:GRCh38 \
  --input "$ENSEMBL_GTF" --release "$ENSEMBL_RELEASE" --source-url "$ENSEMBL_GTF_URL"
python -m biomount --mode offline data build-catalog
python -m biomount --mode offline read bio://gene/HBB/record.json
scripts/mount.sh ~/bio --mode offline
~~~

`record.json` 和 `summary.md` 在构建时生成，MCP 分页列目录并返回准确字节数。重建后重新挂载可采用新的目录版本。使用项目挂载时，面板中的基因另有 `live.json`，可按挂载策略补充 RefSeq 摘要。全基因组挂载需要用 `scripts/install_mcpfs.sh` 构建仓库固定版本的驱动。脚本为显式启用的本地目录提供 256 MiB 发现预算，普通面板使用上游的 64 MiB 预算。`biomount mount` 和两个 mcpfs 驱动都支持用 `--catalog-budget-mib` 与 `--max-nodes` 调整整次挂载的发现预算和节点上限。可在 Linux 运行 `python tests/fuse_smoke.py --catalog`，测量挂载时间、冷读 p95、递归遍历及外网套接字操作数。[Linux 验收记录](../../benchmarks/results/linux-local.json)

**禁止对 `resources/bio/gene/` 做 `grep -r`。全表筛选请用 `resources/bio/index/*.tsv`，单基因精读请打开 `resources/bio/gene/<SYM>/record.json`。**

`biomount mount` 和 `biomount serve` 默认在启动时固定本地数据发布、基因目录及本地 VEP 选择。文件、查询工具和状态共用这一选择。`bio://about/status.json` 中的 `release_selection.datasets` 是本次会话使用的版本，`available_datasets` 是当前活动版本。维护期间保留旧发布目录，重挂或重启服务后采用新版本。远端 HTTP 响应不受本地版本锁约束。需要完整复现时请使用已验证的离线快照。

需要跟随本地更新时使用 `biomount mount ~/bio --live` 或 `biomount serve --live`。此时多次读取可能跨越更新，目录成员仍在挂载时确定。`--live` 不能与 `--snapshot` 或 `--workspace` 合用。实时服务会比较物化目录的来源版本和文件摘要，过期后按当前数据读取基因记录。`biomount data list` 和实时服务状态的 `release_mismatches` 列出差异。`biomount data verify gene-catalog` 在来源不一致时返回失败，执行 `biomount data build-catalog` 可恢复汇总视图。

每个读取线程可复用只读 SQLite 连接。整次挂载的 `BIOMOUNT_CATALOG_MMAP_MIB` 默认为 32，各线程共享这一映射额度。设为 0 可关闭 mmap，有效范围为 0–2048 MiB。`resources/bio/index/` 中的四个 TSV 按基因符号排序，每个蛋白编码基因占一行，可用 `awk` 或 `join` 筛选。

| 文件 | 可筛选的字段 |
| --- | --- |
| `genes.tsv` | HGNC、Ensembl、GRCh38 染色体与 1-based 闭区间、MANE Select 的 Ensembl 和 RefSeq 转录本 |
| `constraint.tsv` | pLI、LOEUF、mis_z、数据覆盖状态 |
| `clinvar_counts.tsv` | ClinVar 精确分类的致病、可能致病及 VUS 计数、数据覆盖状态 |
| `proteins.tsv` | 已匹配的 reviewed UniProt accession、长度、数据覆盖状态 |

~~~bash
awk -F '\t' 'NR>1 && $6=="ok" && $4!="" && $4+0<0.35 {print $1,$4}' ~/bio/resources/bio/index/constraint.tsv
~~~

缺失值留空，已安装来源中的有效零计数写为 `0`。汇总使用同一目录版本的来源，见 `resources/bio/about/releases.json`。项目挂载只列所选面板。

**出口台账**默认写入缓存目录下的 `audit/egress.jsonl`，可以用 `BIOMOUNT_EGRESS_LEDGER` 改路径。每次实际 HTTP 尝试前记录放行，拒绝在缓存、版本探测和后台调度之前记录。缓存命中和纯本地查询不增加外发次数。受限模式的 HTTP 缓存单独放在权限为 `0700` 的 `private/` 目录。

~~~bash
python -m biomount audit egress
python -m biomount audit egress --since 2026-12-01T00:00:00Z
python -m biomount audit egress --check-variant rs334
~~~

查询内容以 HMAC 入账。审计会校验整条链及其尾部检查点。`--check-variant` 统计已标记的 VEP 和 gnomAD 等位基因请求中该输入的决策次数。放行次数表示获准尝试传输，不能据此确认上游收到了数据。可在独立位置保存已核验的 `head`，再用 `audit egress --expect-head "$HEAD_DIGEST"` 对照同一份封存的台账。密钥由 `BIOMOUNT_LEDGER_KEY` 提供，或在台账旁自动生成权限为 `0600` 的密钥文件。轮换时启用新的台账路径和密钥，保留旧台账及对应密钥以供复核。

常规状态资源 `bio://about/status.json` 及项目的 `status.json` 提供模式和逐主机统计。策略拒绝在 MCP 中标识为 `policy_denied`，CLI 返回 77。项目含样本来源时，`freeze` 的清单带有 `contains_sample_data`。使用 `freeze --redact-sample` 可导出按序号组织的精选注释，包括变异的注释状态与影响等级、基因组件状态或蛋白长度。此选项覆盖整个项目，省去标识、坐标、序列、自由文本、原始响应及含示例的 SOP。导出的注释仍带样本衍生标记。

## 用等位基因身份归并证据

`variant_normalize` 接受 GRCh37/GRCh38 主染色体上的显式小变异。VCF 风格输入使用 1 基坐标，SPDI 使用带版本的 RefSeq accession 和 0 基碱基间坐标，支持按序列或长度指定删除。通过参考校验后，输出同一参考序列上的 contextual SPDI、GA4GH VRS 2.0 Allele 对象及其 ID。重复区 indel 展开到完整歧义区间。REF 不符、参考缺失或歧义未消除的输入在结果中保留原因，且没有标准身份。跨组装映射、结构变异和跨线粒体原点的 indel 超出此实现范围。

例如 `11-5227002-T-A` 与 `NC_000011.10:5227001:T:A` 在 GRCh38 上产生同一个 VRS ID。项目的 `evidence.json` 按 VRS ID 汇总输入别名和证据路径。能用本地参考确认等价的输入共用同一份注释文件。VEP 或 ClinVar 的注释状态与身份校验分别记录。

## 用固定快照评测 agent

在仓库根目录运行下列命令。演示会离线冻结包含等价写法和错误 REF 的人类变异面板，经 MCP stdio 读取文件生成提交，并运行两次评分。第二次只改动一个引用的 SHA-256，作为负对照。

~~~bash
python -m benchmarks.snapshot_eval --route mcp --store ./audit-demo
~~~

运行结果给出 `directory`、`snapshot_id` 和 `submission`。用 `biomount eval --snapshot DIR --expect ID --describe` 读取任务和提交 schema。用 `biomount eval --snapshot DIR --expect ID --submission answer.json` 对自己的答案评分。评分检查快照完整性、提交结构、逐行字段值、引用路径与文件摘要。退出码 0 表示通过，1 表示提交未通过，2 表示无法评分。既有快照仍可验证和读取，运行此评测需要含评分规则的新快照。

在已安装 mcpfs 且有 FUSE 的 Linux 主机上，改用 `--route mcpfs` 即可通过实际挂载读取同一任务，也可以用 `--snapshot DIR` 复用现有快照。规则和 schema 随 variant-annotation skill 一起冻结。此演示衡量固定证据的读取与报告准确性。

## Inciteful 文献网络

仓库附带一份由 Inciteful 实际返回的 VEP 与 MANE 文献样本。它包含五个排名视图、一次路径查询和 54 个不同的论文 ID。52 篇有书目和可导出的引用，另外两篇在图上有记录，上游书目服务返回了 `not_found`。示例项目只选择 `vep-mane` 这一网络。[数据样本](../../sample/vep-mane.inciteful.json) · [项目配置](../../examples/vep-mane.project.json)

~~~bash
python -m biomount --mode offline data import-inciteful --input sample/vep-mane.inciteful.json --release 2026-12-08
python -m biomount --mode offline data verify inciteful
python -m biomount --mode offline data list-networks
python -m biomount call --project examples/vep-mane.project.json literature_network \
  --network vep-mane --analysis network_similar --limit 5
python -m biomount call --project examples/vep-mane.project.json literature_path \
  --network vep-mane --from_paper W2417483443 --to_paper W4224014283
python -m biomount read --project examples/vep-mane.project.json \
  bio://project/annotation-methods/literature/vep-mane/references.bib
~~~

| 视图 | 解释 |
| --- | --- |
| `similar` | 深度 1 的快速相似度。示例使用两个种子，Inciteful 合并每个种子的排名；其中出现了地质学论文，需要结合题名判断相关性。 |
| `network_similar` | 在深度 2 的图上按共享引用关系排序。示例使用英文题名过滤词 `variant`、`transcript`、`annotation`、`genome`，过滤条件保存在 `upstream.filters`。 |
| `important`、`recent` | 网络内 PageRank，以及上游近三年窗口内的 PageRank。 |
| `reviews` | 按论文引用了多少篇图内文献排序，可用于寻找综述候选。文章类型和撤稿标记见 `bibliographic_metadata`。 |
| `references`、`citations` | 可按需采集种子引用的论文和引用种子的论文，按 OpenAlex 全局被引次数排序。 |

每个视图保存上游方法、图快照日期、近期覆盖日期、过滤条件、诊断和截断标记。示例的深度 2 图有 9,202 篇论文、40,637 条引用；`captured_count` 是该视图实际归档的行数，`returned_count` 是本次读取的行数。快速视图上游未报告的图规模保留为 `null`。各视图的分数只解释对应排序，`bibliographic_metadata.cited_by_count` 则是书目记录上的全局被引数。

路径的 `paths` 按查询起终点排列，`edges` 始终按 `citing → cited` 表示引用方向。示例从 VEP 查到 MANE 时，真实引用边为 MANE → VEP。已采集但未找到路径的查询返回空路径；未采集的论文对返回 `local_miss`。[VEP 原文](https://doi.org/10.1186/s13059-016-0974-4) · [MANE 原文](https://doi.org/10.1038/s41586-022-04558-8)

有官方服务访问权限的机器可显式采集其他公开论文。`pubmed_search` 返回的 DOI 或 PMID 可以直接作为 `--seed`。以下示例使用开放模式更新公开图，再将输出带回离线机。每次导入定义一个完整活动版本，可重复传入 `--input` 合并多个命名网络。

~~~bash
python -m biomount --mode open data capture-inciteful --name annotation-update \
  --seed W2417483443 --seed W4224014283 --analysis network_similar --analysis important \
  --title-any variant --title-any transcript --connect W2417483443 W4224014283 \
  --limit 12 --output annotation-update.json
python -m biomount --mode offline data import-inciteful --release annotation-v2 \
  --input sample/vep-mane.inciteful.json --input annotation-update.json
~~~

采集使用固定的 Inciteful MCP 地址，种子组合和标题词按 S3 管理。文献资源和四个文献查询工具只访问本地版本。项目的 `literature` 字段选定可查询的网络，挂载或冻结后可读取 `literature/<网络名>/network.json`、`references.bib` 和 `references.ris`。网络记录的 `publication_gaps` 列出缺项，指定论文的导出遇到缺项会返回 `local_miss`。跨批次重名的 BibTeX 键会附加 OpenAlex ID，并在 `bibtex_key_changes` 记录对应关系。脱敏快照省略项目的文献选择和书目。[Inciteful MCP](https://incitefulmed.com/academic/mcp)

## 项目面板与离线快照

用项目文件声明本次研究需要的基因、参考组装、变异和 UniProt accession。仓库中的血液学示例选择 HBB、GRCh38 上的 11-5227002-T-A 和 P68871。查看目录只读取配置，第一次读取生物学记录时才访问上游。

实时项目为资源路径建索引。首次列举后，读取指定记录或订阅路径可直接定位项目成员。联邦导入时，项目组装、源记录及其父对象的组装声明、等位基因内嵌前缀和 RefSeq 登录号必须相容。冲突候选保存在发现回执中，状态为 `unresolved`。

~~~bash
python -m biomount list --project examples/hematology.project.json
python -m biomount warm --project examples/hematology.project.json
python -m biomount read --project examples/hematology.project.json protein/P68871/evidence.json
BIOMOUNT_PROJECT="$PWD/examples/hematology.project.json" scripts/mount.sh ~/bio --background
ls ~/bio/resources/bio/project/hematology/
~~~

项目根目录下的 `project.json` 保存所选实体，`evidence.json` 将每个实体映射到证据文件。基因有 JSON 档案和 Markdown 摘要，变异路径包含组装和等位基因，蛋白目录包含 FASTA 和记录整份 FASTA 文件哈希的证据文件。超长或含冒号的变异名称用 SHA-256 作为目录名，完整标识保留在索引里。变更面板后重新挂载。

~~~bash
python -m biomount freeze --project examples/hematology.project.json --store ./frozen > capture.json
SNAPSHOT_ID=$(python -c 'import json; print(json.load(open("capture.json"))["snapshot_id"])')
SNAPSHOT="$PWD/frozen/$SNAPSHOT_ID"
python -m biomount verify "$SNAPSHOT" --expect "$SNAPSHOT_ID"
python -m biomount read --snapshot "$SNAPSHOT" protein/P68871/sequence.fasta
BIOMOUNT_SNAPSHOT="$SNAPSHOT" scripts/mount.sh ~/bio-frozen --background
~~~

冻结会保存解析后的档案、各项查询用到的原始响应、可取得的上游版本信息及 SOP 文件。清单中的 `evidence` 将证据记录映射到去重的响应文件。观测时间与缓存命中情况单独写入 `receipts/`，因此同一项目在证据和软件版本一致时可重建同一 ID。复制整个 ID 目录，并把原 ID 单独传给接收者，即可离线验证。校验对象是文件完整性。部分数据库缺数或报错时，需同时查看基因档案中的 `components`、变异的 `annotation_status` 和版本文件中的 `errors`。快照 MCP 只提供归档资源和 SOP。

快照的 `manifest.json` 通过 `data_versions.by_record` 索引每份记录的版本，通过 `source_notices` 列出本次采集涉及的数据提供方、条款和引用要求。`freeze` 会把来源提示写到标准错误，标准输出仍是 JSON。软件与上游数据的使用说明见 [NOTICE](../../NOTICE)。

克隆仓库后即可离线验证随附的 [合成血液学快照](../../sample/README.md)。四种访问方式的实验方法、运行命令和已测范围见 [对照实验](../../benchmarks/README.md)。

新快照的 `release_lock` 固定整次冻结使用的数据集和索引摘要、参考序列 refget、基因目录、VEP 引擎和 cache、Layer 0 快照，以及分析规则实现和项目参数。冻结开始后切换活动版本只影响后续冻结。需要复现历史选择时，使用 `biomount freeze --project project.json --store frozen --use hgnc=RELEASE`，可重复指定不同数据集。归档验证会核对逐记录版本和归一化等位基因所用的参考序列。脱敏包只公开版本锁摘要。

```bash
biomount verify "$BASELINE" --ids
biomount verify "$BASELINE" --compare "$CURRENT"
```

比较会先逐文件验证两份归档，然后分别回答三个问题。

| 标识 | 比较字段 | 核验内容 |
| --- | --- | --- |
| `snapshot_id` | `archive_equal` | 完整归档字节，包括可追溯的原始响应、审计 MAC 和 SOP |
| `evidence_digest` | `evidence_equal` | 同一组装下按实体归一的科学观察，包括临床分类、版本化转录本、分层频率、缺数状态和蛋白序列 |
| `execution_digest` | `execution_equal` | 软件实现、Python、SQLite、操作系统、架构、采集模式及数据与规则版本锁 |

实验室可使用各自的审计密钥独立重建，再比较后两项。`scientific_content_equal` 继续提供含阈值与项目声明的历史比较口径。旧快照可以从归档记录计算观察摘要，缺少执行描述时 `execution_equal` 为 `null`。脱敏包的观察和执行比较均返回 `null`。

## 双版本证据工作区、空间组学与工作流

从 `review/README.md` 看本轮优先复核的变化，再用 `queue.tsv` 查具体字段，`coverage.tsv` 查缺口，`affected-claims.tsv` 查受影响的结论。`review/by-entity/` 按稳定标识提供双版本对照。完整的 `diff/` 和两侧 `snapshots/` 保留原路径。普通目录、MCP 资源和 FUSE 读取同一批已校验的文件。

```bash
id=$(biomount workspace build --baseline "$BASELINE" --current "$CURRENT" --out study-view)
biomount workspace verify study-view --expect "$id" --replay
cat study-view/review/README.md
biomount mount ~/bio --workspace study-view --background
root="$HOME/bio/resources/bio/workspace/$id"
head "$root/review/queue.tsv" | cut -f1-8
awk -F '\t' 'NR==1 || $2=="lost"' "$root/review/coverage.tsv" | cut -f1-8
```

浏览不会自动产生引用。`biomount evidence read` 和 `cite` 可以用 `--workspace "$root" --side baseline --item N` 选取队列中的具体字段，并把读集保存在工作区外。`workflow plan` 按依赖输出 `reuse`、`rerun` 或 `review`。详见[研究者复核指南](evidence-workspace.md)。

[空间转录组工具与可运行示例](../../examples/spatial-expression/README.md)支持经典人类 10x Visium。导入位置表与缩放参数，可选区域标注和原始表达计数（Matrix Market 或 10x HDF5）。每个切片目录提供交互地图、逐点质控、基因和区域表达汇总。导入时绑定物理切片、参考包、处理管线和全分辨率像素坐标系。已用公开 HumanPilot 151673 切片复核 4,992 个阵列点和 3,639 个组织内点。Nextflow 与 Snakemake 示例覆盖组织点数变化、点数不变但掩膜成员互换、参考系更换、重新编码和恢复执行。[运行空间组学复核与两个工作流](../../examples/spatial-workflow/README.md)

### 转录组、单细胞与通路分析

[离线运行 RNA 双版本示例](../../examples/rna/README.md)。从原始基因计数和样本表开始，查看每个供体的表达量、细胞组成、差异检验与通路命中。项目目录的 `transcriptome/<study>/summary.md` 串联质控图、差异图、富集图和完整 TSV。单细胞数据先按供体、条件和已标注的细胞类型汇总。没有足够重复的分组保留未检验原因。

导入支持 AnnData H5AD 和 Seurat RDS，差异分析可选原生 DESeq2、edgeR 或默认的双侧置换检验。指定手工 GMT 或通路派生配方和 `gsea` 后，可逐细胞类型复核排名、富集方向、NES、核心基因和校正结果。通过[多方法和留一供体分析](../../examples/rna/README.md#稳健性和细胞类型交互)核对方向和显著性，直接检验条件与细胞类型交互。`data import-rna --reuse RELEASE` 核对模型、留一拟合和通路假设的实际输入，按受影响的家族重做多重校正。

新导入的 RNA 研究支持按列分块读取，`rna_expression` 和 `rna_differential` 可用 `--genes '["f01","SYN02"]'` 批量查询。空间研究支持[本地 SpatialData、区域版本和配准坐标](../../examples/spatial-expression/README.md#spatialdata-和配准坐标)。

### 数据库更新影响追踪

[从通路发布追到图 2A](research-updates.md) 会离线演练六次切换。先查看 `review/by-claim/` 和 `review/by-output/`，再查具体成员、原始 p 与校正 q 的变化。Reactome、GO 注释和 Ensembl 映射可按发布固定或跟踪。采用候选通路、替换图表和登记新基线分别处理。示例保留旧图、新图、行级证据和工作流回执，可移交到没有原登记库的机器离线核对。

~~~bash
work=$(mktemp -d)
python examples/rna/release_demo.py --work "$work/release" > "$work/events.json"
cat "$work/release/handoff/README.md"
python -m biomount --mode offline impact verify --bundle "$work/release/handoff"
~~~

每次本地登记库的活动版本切换都留下带哈希的事件。用 `biomount impact register` 将项目或已有快照、结论引用和产物依赖绑定到起始版本。之后导入新数据或切换版本时，已登记项目自动生成可挂载的报告。`impact trace` 可以从结论或产物反查证据与步骤。`impact sync` 按顺序补齐尚未处理的版本。请参阅[运行更新、复核和回滚示例](impact.md)。

### 跨机构签名与离线验签

接收方需要从独立渠道确认移交包的摘要、签名者身份和 OpenSSH 公钥。请把允许的公钥、签名收据和移交目录分开保管。下例中的 `BUNDLE_ID` 和 `PRINCIPAL` 应由接收方预先设置。请用实际路径替换示例路径。

~~~bash
biomount --mode offline attest verify handoff --expect "$BUNDLE_ID" \
  --identity "$PRINCIPAL" --allowed-signers allowed_signers --receipt proof.json
~~~

签名确认身份和内容。它不会加密文件，也无法证明研究结论可靠。若需独立核时，验签时同时提供 `--timestamp` 与 `--tsa-ca`。默认英语界面的交接页可在生成前设置 `BIOMOUNT_LANG=zh` 切换中文。复核会保留原始显示语言，用户填写的结论原文不会改写。参阅[当前签名演练（英文）](../verified-handoff.md)或 [0.3.0 中文演练](https://github.com/HERRY423/Biomount/blob/v0.3.0/docs/verified-handoff.md)。

### 用公共变更公告检查私有研究

如需检查自己的文件，请先取得可信公告。0.3.0 的历史演示不能用于扫描用户文件，也没有附带托管周报。用 `bm watch --demo --text --out exercise` 和 `bm report build exercise --out review.html` 可在本地查看演示。请参阅[当前入门（英文）](../quickstart.md)或 [0.3.0 中文入门](https://github.com/HERRY423/Biomount/blob/v0.3.0/docs/quickstart.md)。

在接收端运行 `biomount advisory install`，用可信签名或独立取得的摘要核验公告。`biomount audit advisories --stream clinvar --all` 离线检查已登记的基线、引用、结论和产物。普通挂载的 `resources/bio/drift/` 只提供已安装的公共数据。开启 `--live` 可跟踪本地导入，研究信息保留在接收端。

~~~bash
work=$(mktemp -d)
python examples/public-drift/demo.py --work "$work/case"
cat "$work/case/recipient/review/README.md"
~~~

[公共监测和离线审计指南](advisories.md) 介绍每周固定面板、人工审阅与签名、同一 VCV 跨切片核对、草稿及注释 VCF 的标识检查。示例使用历史数据和模拟的私有项目。

## 从联邦探索到每周离线复查

在开放的 `wide` 环境检索公开基因、论文、试验或药物，保存完整 JSON 结果。将响应带入本地，按来源和 JSON Pointer 选择候选。项目导入会在离线模式核对变异参考组装和 REF，将同一等位基因归并到 VRS 2.0 身份，并记录每个选择或未解决的原因。样本关联的探索文件应保存在项目的受控目录中。

项目和来源声明、记录及祖先对象的组装、显式的 `hg19:` 或 `hg38:` 前缀、版本化染色体 accession 和 `assembly_pointer` 必须相容。举例来说，标记为 GRCh37 的来源行里即使出现 `hg38:11-5227002-T-A`，也会保留为 `unresolved`。冻结与脱离原环境的归档验证都会复核已采纳候选与原始响应的关系。

```sh
biomount project ingest --input examples/hybrid-discovery/plan.json --out app-case
biomount --mode offline freeze --project app-case/project.json --store snapshots > app-receipt.json
base=$(jq -r .directory app-receipt.json)
biomount verify "$base" --expect "$(jq -r .snapshot_id app-receipt.json)"
biomount --mode offline recheck "$base" --against current --out app-monitor
```

这个例子需要本地 chr21 参考和配套证据发布。仓库也附有可立即离线核验的真实 APP 证据包。包内 `evidence.json` 将 BioMCP 原始响应的 SHA-256 和指针连到核心生成的记录，`manifest.json` 列出来源条款。每周复查使用独立更新的 ClinVar、MANE、gnomAD 和 PubMed 发布，报告同时列出变化与覆盖缺口。详见[完整案例与定时器](../../examples/hybrid-discovery/README.md) 和 [hybrid-discovery SOP](../../biomount/skills/hybrid-discovery/SKILL.md)。

## 复核冻结后的证据

`biomount recheck` 校验两个快照，逐条列出证据变化、方向、数据版本和原始记录摘要。`--against current` 先按基线的项目定义、用本地数据冻结出第二个快照。缺少本地覆盖、历史字段或可确认的身份时，报告会标为 `NOT_COMPARABLE`。两版都缺失的字段仍阻止自动复用，单独统计在 `summary.coverage.missing_both` 中，不计入新增实质项。

~~~bash
biomount recheck frozen/$BASELINE --against frozen/$CURRENT --out drift
biomount recheck frozen/$BASELINE --against current --use clinvar=2026-12-02 --use mane=v1.5 --out drift
biomount recheck --store frozen --against current --out weekly --only-material --fail-on identity,contradicted,coverage_lost
~~~

读取 `drift/DRIFT.md` 可查看实质变化，`drift/drift.json` 保留全部结果。项目可声明频率和 LOEUF 阈值、调整规则，并把证据方向关联到明确的结论。使用方法、ClinVar 历史数据导入和退出码见[证据漂移复核](recheck.md)。

## 工具一览

当前源码的 `bm serve` 默认提供 14 个核心工具。需要文献网络、转录组或空间查询时，显式使用 `--full-catalog` 或指定 `--project FILE`。下表覆盖完整目录。

| 工具 | 数据源 | 用途 |
| --- | --- | --- |
| `gene_lookup` | MyGene.info + Ensembl | 基因身份卡：各类 ID、坐标、canonical/MANE 转录本、RefSeq 摘要 |
| `gene_search` | MyGene.info | 按关键词/别名检索基因 |
| `variant_normalize` | 版本化参考序列，GA4GH VRS 2.0 | 校验 REF，返回 contextual SPDI、VRS ID 和等价输入 |
| `protein_lookup` | UniProtKB | 功能、定位、疾病、结构域、PDB/AlphaFold 交叉引用 |
| `protein_sequence` | UniProtKB | 蛋白 FASTA（支持 isoform） |
| `region_sequence` | Ensembl | 参考基因组区段 FASTA（GRCh38/37，可取反向互补和侧翼序列） |
| `variant_annotate` | Ensembl VEP | 后果、HGVS c./p.、MANE、SIFT/PolyPhen、ClinVar 意义、gnomAD AF，另做 **REF 一致性校验** |
| `clinvar_search` | NCBI ClinVar | 胚系分类、审核等级、疾病、肿瘤性意义 |
| `gnomad_variant` | gnomAD（按参考组装选择数据集） | 外显子组/基因组 AC/AN/AF、纯合子数、filters、FAF95 popmax |
| `gnomad_constraint` | gnomAD | pLI、LOEUF、o/e、错义 Z 分数 |
| `structure_search` | RCSB PDB + AlphaFold DB | 实验结构（按分辨率排序）和 AlphaFold 模型（含 pLDDT） |
| `pathways` | Reactome | 蛋白所在通路 |
| `compound_lookup` | PubChem | CID、分子式、分子量、SMILES、InChIKey、理化性质 |
| `pubmed_search` | PubMed | PMID、标题、期刊、年份、作者、DOI |
| `literature_network`、`literature_paper` | 本地 Inciteful / OpenAlex 发布 | 读取按种子生成的排名、论文标识、文献类型、撤稿状态和全局被引数 |
| `literature_path`、`literature_export` | 本地 Inciteful / OpenAlex 发布 | 查询已采集的引用路径，按给定论文顺序导出 BibTeX 或 RIS |
| `spatial_qc`、`spatial_spots` | 本地 Visium 或 SpatialData 切片 | 查看覆盖、坐标和逐点质控，可按条码、区域或选定坐标系内的范围筛选 |
| `spatial_neighbors` | 本地 Visium 或 SpatialData 切片 | 查六边形阵列一阶邻居、原生或配准距离与基因表达 |
| `spatial_expression`、`spatial_autocorrelation` | 本地 Visium | 汇总组织或区域的表达与检测率，计算 Moran’s I |
| `rna_qc`、`rna_expression` | 本地 RNA 研究 | 查看设计、质控、供体计数和 CPM，支持单细胞伪批量汇总 |
| `scrna_cells`、`scrna_composition` | 本地单细胞计数 | 按条码检查质控，核对各供体的细胞占比和覆盖 |
| `rna_differential` | 本地供体比较 | 查 DESeq2、edgeR 或置换结果，可选择逐方法、留一供体、稳健性和交互表 |
| `pathway_enrichment` | 手工或派生的基因集 | `--method ora` 查看方向性重叠，`gsea` 查看排名富集，`interaction-gsea` 比较条件效应在细胞类型间的差异 |

原生 MCP 的 `tools/list` 返回 `nextCursor` 时继续翻页。选定空间切片或 RNA 研究的项目优先返回表达分析工具。冻结快照只提供只读资源，配置报告规则的双版本工作区还提供声明复核工具。

查询结果的 `provenance` 记录后端、获取时间、缓存命中和原始响应的 SHA-256。公共标识请求可包含已登记的公开参数。参考区间、个体数据和自由文本请求只记录目标来源和负载 HMAC。列表类工具支持 `--format tsv`。对 TSV 或 FASTA 查询加 `--with_provenance`，可把原样文本和溯源一起导出为 JSON。

```bash
python -m biomount call variant_annotate --variant 17-7674220-C-T --format tsv --with_provenance > annotation.json
python -m biomount call protein_sequence --protein P69905 --with_provenance > sequence.json
jq -rj '.text' annotation.json > annotation.tsv
```

直接使用 MCP 时，纯文本结果也可从 `_meta["biomount/provenance"]` 读取溯源。挂载命令可以用相同的 `--with_provenance` 参数导出自包含结果。基因 `record.json` 的 `components` 指明各来源的查询状态，便于区分查无记录、上游失败和有效的零计数。

29 个工具都在 `--help` 和 `user.mcp.output_schema` 中声明结构化输出。JSON 查询支持 `--view compact`，最多预览三行，`omitted` 给出未展示行数。变异卡汇总整批状态，并按 MANE Select、canonical、影响等级选择代表转录本，同级使用稳定转录本 ID 排序。`next_steps` 提供回到完整证据的调用或资源 URI。原生 MCP 的文本结果同时提供 `content` 原文和 `structuredContent.text`；仓库固定的挂载驱动保留 TSV、FASTA、BibTeX、RIS 的原始标准输出。

~~~bash
~/bio/tools/gene_lookup --gene HBB --view compact | jq '.summary,.next_steps'
getfattr --only-values -n user.mcp.output_schema ~/bio/tools/variant_annotate | jq .
~~~

### 核对参考组装和数据版本

单独传入 `--build GRCh37` 时，`gnomad_variant` 默认查询 `gnomad_r2_1`，GRCh38 对应 `gnomad_r4`。兼容的环境变量可以指定同组装的子集。单独传入 `--dataset` 会采用其原生组装。同时传两者时，组合冲突会在联网前报错。项目挂载的查询工具默认继承项目组装。命中和未命中结果都带 `reference_assembly` 和 `gnomad_dataset`。v4 的合并频率取自上游 joint AC/AN，较早数据集的相加方式标为 `sum_of_reported_strata`。[上游数据集与组装映射](https://github.com/broadinstitute/gnomad-browser/blob/8990f191f5bd9af6671138075ecb26ef1c2b3179/graphql-api/src/datasets.ts)

`provenance.data_versions` 记录查询取得的版本信息。Ensembl release 和 Entrez 更新时间来自各自的元数据端点，元数据通常缓存 24 小时，观测值改变后数据查询使用新的缓存分区。UniProt 提供 release 响应头时，该版本随响应一起缓存。VEP 嵌入的 gnomAD 频率和基因约束查询都可能缺少具体 release，相应字段为 `null`。直接查询 gnomAD 的默认数据集只描述该工具的选库规则。

## 快速开始（Linux）

```bash
cd biomount
bash scripts/install_mcpfs.sh            # 按 Cargo.lock 编译仓内 mcpfs
scripts/mount.sh ~/bio --background      # 挂载
python3 -m biomount warm                 # 可选：预热 40 个基因档案的缓存
examples/demo.sh                         # 两分钟功能演示
scripts/unmount.sh ~/bio
```

基础命令需要 Python ≥ 3.9。编译当前源码中的 mcpfs 需要 Rust、Cargo、C 编译器和 `readelf`，部分环境还需要 CMake。TLS 使用 rustls 和系统信任根。挂载需要 FUSE 3（`fusermount3`）和访问 `/dev/fuse` 的权限。

已发布的 0.3.0 Linux 包仍要求 x86-64、兼容的 glibc 和 OpenSSL 3。新版 x86-64 与 ARM64 构建须分别通过 [manylinux 兼容性检查](../distribution.md#build-the-optional-linux-runtime)。

**macOS / Windows**：mcpfs 只支持 Linux，可以在 OrbStack、Lima 或 WSL2 的 Linux 里挂载。也可以跳过挂载，直接调用 CLI，这种方式没有 5 秒限制：

```bash
python3 -m biomount call gene_lookup --gene TP53
python3 -m biomount call variant_annotate --variant 17-7674220-C-T --format tsv
python3 -m biomount read bio://gene/BRCA1/summary.md
```

### 常用示例

```bash
BIO=~/bio
$BIO/tools/gene_lookup --gene EGFR | jq '.mane'
$BIO/tools/variant_annotate --variant '7-140753336-A-T,rs28934574,NM_000546.6:c.743G>A' --format tsv
echo '{"query":"BRCA1[gene] AND \"clinsig pathogenic\"[Properties]","max":50,"format":"tsv"}' | $BIO/tools/clinvar_search
examples/annotate_vcf.sh my.norm.vcf.gz > annotated.tsv     # 批量注释 VCF
examples/annotate_vcf.sh my.norm.vcf.gz --with_provenance > annotated.jsonl  # 每批一份带溯源的结果
```

`annotate_vcf.sh` 适合小型、已规范化的 VCF。脚本按 ALT 拆分，报告跳过的 `.` 和 `*` 数量，拒绝不支持的符号等位基因。只有合法列头且没有记录时可以成功返回零条。缺文件、解压失败、列数不符或任一批失败均以非零状态退出。输入和结果暂存在私有临时目录，所有批次成功后才写入标准输出。重定向会提前清空目标文件，替换已有结果时请先写入新文件，成功后再改名。

在 Python 和 R 中调用的方法见 `examples/pipeline_usage.py` 和 `examples/pipeline_usage.R`。

### 多 server 合并挂载

`biomount mount` 和 `scripts/mount.sh` 使用相同参数。在 PATH 中安装 BioMCP CLI 后，`--with-biomcp` 将其作为独立的 `wide` 服务，与 `core` 共用一个挂载点。`core` 负责本地证据、身份核对和冻结，`wide` 提供自己的检索与数据源。开放模式允许使用由同伴自行管理的网络与凭据。挂载只发现服务目录，调用由所选工具路径决定。

```bash
scripts/install_mcpfs.sh
biomount mount ~/mcp --mode offline --govern-peers --with-biomcp
# 另一个终端
ls ~/mcp/wide/tools
~/mcp/core/tools/gene_lookup --gene HBB --view compact
```

受限模式覆盖整个挂载点。项目隐私级别、`sample_derived`、环境和命令行中最严格的模式生效，快照按离线处理。默认拒绝添加未受治理的同伴，包括远程 HTTP 服务。使用 `--govern-peers` 或在本地 stdio 声明中设置 `managed = true` 时，代理要求主机实际支持 `unshare -Urn`，以清理后的环境启动可信本地程序。代理放行协议发现、同伴枚举的固定资源读取和已列出的无参工具。带自由参数的工具、模板 URI 和客户端回调会被拦截。允许与拒绝的请求决定进入同一份 HMAC 台账。网络命名空间隔离 IP，本地程序仍拥有运行账户的文件权限。

若要在受限挂载中查询公开标识，参见[BioMCP 受控查询](../verified-handoff.md#managed-biomcp)。`--biomcp-public` 仅适用于显式启用治理的 `--with-biomcp` 和允许公开标识的活动项目。可按项目内的已核实基因符号执行 `get`、`search`，按项目内的标准 UniProt 编号执行 `get`。离线模式、样本衍生的基因或蛋白列表、自由文本和任意命令不会获得此权限。

只有显式指定 `--unsafe-unmanaged-peers` 才允许受限挂载使用未治理的服务。此时同伴调用越过策略和审计，HTTP 同伴可以外发数据。离线模式仍会在主机支持时隔离这些 stdio 进程的 IP 网络，启动诊断显示每个例外的实际状态。

`--project FILE`、`--snapshot DIR`、`--workspace DIR` 分别选择项目、冻结快照和双版本工作区。`--extra-server 名称 '程序 参数'` 可重复添加本地 stdio 服务。`--stack mount.toml` 接受下面的声明；Python 3.9、3.10 可使用同结构 JSON。`command` 是 argv 数组。`initialize_first` 可用于要求首条消息为 `initialize` 的服务，BioMCP 快捷方式已启用此选项。

~~~toml
[[servers]]
name = "wide"
command = ["biomcp", "serve"]
initialize_first = true

[[servers]]
name = "lims"
url = "https://lims.example.org/mcp"
bearer_token_env = "LIMS_TOKEN"
~~~

`~/mcp/search` 搜索已发现的目录。合并视图中的重名工具以服务名区分，例如 `tools/core:gene_lookup`。本地同伴进程启动时清除核心的 `BIOMOUNT_*` 环境变量。联邦中的进程使用挂载用户的操作系统权限，`--mode offline` 约束核心的数据请求。Life Sciences Databases 的研究技能和对话中的 Inciteful 连接器需要独立可达的 MCP 端点才能作为同伴挂载；已有的 Inciteful 捕获可继续在核心离线读取。

`status.json` 和项目 `live.json` 返回 `ttlMs=0`。`--live` 下基因记录、汇总索引和发布信息也使用零 TTL。固定目录、技能及冻结快照返回一天 TTL，其他动态证据返回 5 秒。锁定版 `mcpfs` 自身的缓存上限为 30 秒，并订阅近期读取的最多 8 个可缓存 URI。核心针对已订阅的动态资源发送更新通知。已打开的句柄继续读取原版本。

### 在 VM 中使用（virtio-fs，凭据只留在宿主机）

```bash
mcpfs-virtiofs --guest-helper /usr/local/bin/mcpfs --uid 1000 --gid 1000 \
  stdio:// "$XDG_RUNTIME_DIR/bio.sock" -- env PYTHONPATH=$PWD python3 -m biomount
# guest 内：mount -t virtiofs -o ro mcpfs /mnt/bio
```

示例只展示后端接线。客体无网卡时仍能借宿主服务查询外部数据。处理敏感材料前应限定宿主可提供的资源、工具和输出，单独检查挂载权限及网络策略。

## mcpfs 请求时限与重试

以下说明适用于同步挂载客户端。使用支持异步任务和进度通知的 MCP 客户端时，请参考[协议接入指南（英文）](../mcp-agent.md)。

当前源码的挂载命令在未配置两个 MCP 超时时采用 5 秒空闲期限和 30 秒总时限。只有请求令牌匹配的进度通知才会延长空闲期限。直接启动底层驱动时，默认总时限为 5 秒。详见[空闲期限与总时限（英文）](../mcpfs-deadlines.md)。

1. **截止时间**：上游查询预算 `BIOMOUNT_DEADLINE` 默认 4 秒。单服务挂载在上述默认配置下将未指定的上游等待时间调整至 25 秒，给排队和回传留出余量。
2. **后台补完**：如果上游请求还没结束，工具返回 `BIOMOUNT_PENDING` 和非零退出码，但请求会在后台继续执行，结果写入磁盘缓存（SQLite，默认保存 7 天）。
3. **重试命中**：用相同参数重试可以复用已经完成的上游查询。多阶段查询可能仍需等待后续请求。`scripts/bioretry` 会自动完成重试，资源文件读取（`cat` 返回 EIO）也适用。
4. **请求合并**：相同的并发请求只发送一次。同一次调用里的多个上游请求并行发出。

MCP 的 PENDING 响应携带 `retry_after_s`。`scripts/bioretry` 使用这个等待时间，也支持用 `BIORETRY_SLEEP` 覆盖。慢请求结束后，上游错误会在进程中短暂保留，重试可以取得具体错误。挂载工具由 mcpfs 决定退出码，`scripts/bioretry` 在用尽尝试并确认 PENDING 时返回 75。CLI 的 `call` 和 `read` 默认等到查询结束。加 `--wait 秒数` 后，超时返回 75 并结束本次 CLI 子进程，已经写入 SQLite 的结果可供下次复用。长任务可用 `warm --project` 先预热版本、基因、变异和蛋白。项目预热遇到上游错误或部分组件获取失败会返回 1。

~~~bash
python -m biomount call gnomad_variant --variant rs334 --build GRCh37 --wait 30
python -m biomount warm --project examples/hematology.project.json
~~~

VEP、gnomAD 和 NCBI 各有独立的 HTTP 并发配额，其余请求共用剩余配额。`bio://about/status.json` 的 `upstreams` 给出各来源的排队数、执行数，以及最近 64 次完成请求的 p50、p95 和错误比例。延迟以秒计，从 worker 开始执行算起，包含限速等待和 HTTP 重试。NCBI 的启动间隔在同一服务进程内共享。

### 为大面板准备 ClinVar 计数

默认模式分别查询 Entrez 的 pathogenic、likely pathogenic 和 VUS 属性。计数缓存默认保留 7 天。需要按特定发布文件批量复核时，可用已下载的官方文件建立本地索引。[ClinVar 文件说明](https://www.ncbi.nlm.nih.gov/clinvar/docs/ftp_primer/)

~~~bash
python -m biomount index-clinvar --input variant_summary.txt.gz --output clinvar-counts.sqlite
BIOMOUNT_CLINVAR_INDEX="$PWD/clinvar-counts.sqlite" python -m biomount warm --project examples/hematology.project.json
~~~

在线口径标为 `entrez_properties`。本地口径标为 `variant_summary_exact_class`，只统计文件中有基因标记、分类精确对应的 VariationID，同一基因跨组装去重，复合或相互矛盾的标签不计入这三类。两种口径的覆盖范围和更新周期不同。快照归档每个基因的分类 ID 清单和解压后源 TSV 的 SHA-256。完整源文件需单独保留，可用源文件重新构建索引。

## 配置（环境变量）

| 变量 | 默认值 | 说明 |
| --- | --- | --- |
| `BIOMOUNT_GENES` / `BIOMOUNT_GENES_FILE` | 40 个基因 | 投影到 `resources/bio/gene/` 下的基因 panel |
| `BIOMOUNT_DEADLINE` | 4.0 | 上游等待预算（秒），应给挂载客户端留足响应时间 |
| `MCPFS_REQUEST_IDLE_MS` | 5000 | 补丁版资源和工具 RPC 的空闲期限（毫秒） |
| `MCPFS_REQUEST_MAX_MS` | 底层驱动默认等于空闲期限，挂载命令见[请求时限](#mcpfs-请求时限与重试) | 响应总时限（毫秒），最大 120000 |
| `BIOMOUNT_CACHE_DIR` | `~/.cache/biomount` | 缓存目录 |
| `BIOMOUNT_CACHE_TTL_DAYS` | 7 | 缓存有效期（天） |
| `NCBI_API_KEY`、`BIOMOUNT_EMAIL` | 空 | 设置 NCBI key 后，限速从 3 次/秒提高到 10 次/秒 |
| `BIOMOUNT_ENSEMBL_URL` | rest.ensembl.org | 可改为镜像或本地部署的 Ensembl REST |
| `BIOMOUNT_GNOMAD_DATASET` | gnomad_r4 | 直接查询的首选数据集；显式 build 优先，选择兼容数据集 |
| `BIOMOUNT_WORKERS` | 16 | HTTP worker 总预算，四类队列各至少一个 |
| `BIOMOUNT_CLINVAR_COUNTS_TTL_DAYS` | 7 | 已知发布版本的在线分类计数缓存天数 |
| `BIOMOUNT_CLINVAR_INDEX` | 空 | 可选的本地 ClinVar 计数索引路径 |
| `HTTPS_PROXY` | 空 | 标准代理变量，Python urllib 会自动读取 |

**网络与代理**：用 `python3 -m biomount check` 测试各上游的连通性和延迟。国内访问 NCBI、EBI、Broad 可能较慢，缓存加预热能明显改善使用体验。

## 测试与验证

```bash
python3 tests/test_offline.py   # 解析器和 MCP 协议（离线运行）
python -m pytest -q              # 全部离线回归测试
python3 tests/fuse_smoke.py     # Linux，需已构建 mcpfs 并可访问 /dev/fuse
scripts/run_probe.sh            # 端到端测试：经过 mcpfs 自身的 VFS crate（不需要 FUSE）
```

`tests/vfs_probe` 直接链接 `mcpfs-vfs` crate，在容器或 CI 中无需内核 FUSE 即可执行目录发现、工具脚本生成、资源与技能读取、调用和摘要校验。运行日志随环境和版本变化，请以当前运行结果为准。

## 已知问题和限制

- **mcpfs 的 bug**：如果 server 声明了 Skills 扩展但没有 `directoryRead` 字段，mcpfs 会 panic（`vfs/src/mcp.rs` 中写了 `settings["directoryRead"]`）。biomount 显式返回 `{"directoryRead": false}` 来规避，升级条件与检查方法见 [mcpfs 兼容记录](../upstream-workarounds.md)。
- **变异注释状态**：对 VCF 风格输入，先核对所选参考组装的 REF，再提交给 VEP。`annotation_status` 为 `ref_mismatch` 或 `ref_unavailable` 时只返回状态行，`no_annotation` 表示 VEP 未返回该输入的注释。批量结果保留这些状态行和成功注释。多 ALT 记录按 ALT 分行；同位点证据须有匹配的坐标和 REF/ALT。多 ALT 记录中无法归属的 ClinVar 标签会被省略，互相冲突的频率会标在 `frequency_conflicts` 中。
- **NCBI 凭据**：API key 和联系邮箱由 HTTP 传输层注入。各上游只公开登记的查询参数。响应回显私有请求值时会停止归档，旧缓存首次打开时会迁移。
- **其他限制**：
  - 目录只在挂载时发现一次，修改基因 panel 后需要重新挂载。临时查看某个基因可以用 `--resource bio://gene/GATA1/summary.md`。
  - 目前以人类和公共 API 为主，没有用户态鉴权。
  - mcpfs 本身是开发演示版本，不适合直接用于生产。
- **适用范围**：本工具只用于研究和效率提升，不是临床诊断工具。报告结果前请回到原始数据库核实。

## 代码结构

```text
biomount/
├── biomount/        server.py（stdio JSON-RPC）· tools.py · resources.py · fetch.py（缓存与截止时间）· skills/
├── scripts/         install_mcpfs.sh · mount.sh · unmount.sh · bioretry · run_probe.sh
├── examples/        demo.sh · annotate_vcf.sh · example.vcf · pipeline_usage.{py,R}
└── tests/           test_offline.py · vfs_probe/（Rust 端到端测试）
```

新增数据源的方法：在 `tools.py` 里用 `@tool(...)` 注册一个函数，用 `fetch`/`fetch_many` 发请求，返回 dict 或 `Text`。在 `sources.py` 登记允许公开的查询字段，在 `source-notices.tsv` 登记条款。需要凭证时通过 Request 的 `secrets` 或 `secret_headers` 传入 Secret。截止时间、后台补完、缓存和 provenance 由 fetch 层处理。
