# biomount：把生物数据库挂成一个文件系统

`biomount` 是一个 MCP server，专门为 [openai/mcpfs](https://github.com/openai/mcpfs) 设计。用 mcpfs 挂载以后：

- 每个数据库查询都变成一条 shell 命令，例如 `~/bio/tools/gene_lookup --gene TP53`；
- 精选基因档案变成普通文件，例如 `cat ~/bio/resources/bio/gene/TP53/summary.md`；
- 分析 SOP 变成经 SHA-256 校验的 skill，例如 `cat ~/bio/skills/variant-annotation/SKILL.md`。

shell、Nextflow/Snakemake、R/Python 脚本、HPC 作业和只有 shell 的 AI agent（如 Codex）都可以直接用同一套命令，不需要再写 API 客户端，也不用管理 token。

```text
~/bio/
├── search                                   # 离线检索工具、资源、skill 的名称和描述
├── tools/                                   # 14 个可执行查询（--help 查看 schema）
│   ├── gene_lookup  gene_search
│   ├── protein_lookup  protein_sequence  structure_search  pathways
│   ├── region_sequence
│   ├── variant_normalize  variant_annotate  clinvar_search  gnomad_variant  gnomad_constraint
│   └── compound_lookup  pubmed_search
├── resources/bio/
│   ├── about/{README.md,status.json,releases.json}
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

## 项目面板与离线快照

用项目文件声明本次研究需要的基因、参考组装、变异和 UniProt accession。仓库中的血液学示例选择 HBB、GRCh38 上的 11-5227002-T-A 和 P68871。查看目录只读取配置，第一次读取生物学记录时才访问上游。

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

快照的 `manifest.json` 通过 `data_versions.by_record` 索引每份记录的版本，通过 `source_notices` 列出本次采集涉及的数据提供方、条款和引用要求。`freeze` 会把来源提示写到标准错误，标准输出仍是 JSON。软件与上游数据的使用说明见 [NOTICE](NOTICE)。

克隆仓库后即可离线验证随附的 [合成血液学快照](sample/README.md)。四种访问方式的实验方法、运行命令和已测范围见 [对照实验](benchmarks/README.md)。

## 工具一览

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

查询结果的 `provenance` 记录脱敏后的请求 URL、方法、请求体（如有）、获取时间、缓存命中和原始响应的 SHA-256。列表类工具支持 `--format tsv`。对 TSV 或 FASTA 查询加 `--with_provenance`，可把原样文本和溯源一起导出为 JSON。

```bash
python -m biomount call variant_annotate --variant 17-7674220-C-T --format tsv --with_provenance > annotation.json
python -m biomount call protein_sequence --protein P69905 --with_provenance > sequence.json
jq -rj '.text' annotation.json > annotation.tsv
```

直接使用 MCP 时，纯文本结果也可从 `_meta["biomount/provenance"]` 读取溯源。挂载命令可以用相同的 `--with_provenance` 参数导出自包含结果。基因 `record.json` 的 `components` 指明各来源的查询状态，便于区分查无记录、上游失败和有效的零计数。

### 核对参考组装和数据版本

单独传入 `--build GRCh37` 时，`gnomad_variant` 默认查询 `gnomad_r2_1`，GRCh38 对应 `gnomad_r4`。兼容的环境变量可以指定同组装的子集。单独传入 `--dataset` 会采用其原生组装。同时传两者时，组合冲突会在联网前报错。项目挂载的查询工具默认继承项目组装。命中和未命中结果都带 `reference_assembly` 和 `gnomad_dataset`。v4 的合并频率取自上游 joint AC/AN，较早数据集的相加方式标为 `sum_of_reported_strata`。[上游数据集与组装映射](https://github.com/broadinstitute/gnomad-browser/blob/8990f191f5bd9af6671138075ecb26ef1c2b3179/graphql-api/src/datasets.ts)

`provenance.data_versions` 记录查询取得的版本信息。Ensembl release 和 Entrez 更新时间来自各自的元数据端点，元数据通常缓存 24 小时，观测值改变后数据查询使用新的缓存分区。UniProt 提供 release 响应头时，该版本随响应一起缓存。VEP 嵌入的 gnomAD 频率和基因约束查询都可能缺少具体 release，相应字段为 `null`。直接查询 gnomAD 的默认数据集只描述该工具的选库规则。

## 快速开始（Linux）

```bash
cd biomount
scripts/install_mcpfs.sh                 # 克隆并编译 mcpfs（固定在已验证的 commit）
scripts/mount.sh ~/bio --background      # 挂载
python3 -m biomount warm                 # 可选：预热 40 个基因档案的缓存
examples/demo.sh                         # 两分钟功能演示
scripts/unmount.sh ~/bio
```

依赖：Python ≥ 3.9，只用标准库。mcpfs 编译还需要 git、C 编译器、pkg-config、OpenSSL 头文件，挂载需要 FUSE 3（`fusermount3`）。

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

在 Python 和 R 中调用的方法见 `examples/pipeline_usage.py` 和 `examples/pipeline_usage.R`。

### 多 server 合并挂载

可以把 biomount 和其他 MCP server（例如实验室内部的 LIMS server）挂到同一个目录：

```bash
mcpfs-fusefs mount ~/mcp \
  --server bio stdio:// --command env PYTHONPATH=$PWD python3 -m biomount \
  --server lims https://lims.example.org/mcp --bearer-token-env LIMS_TOKEN
```

工具重名时，mcpfs 会自动加 server 前缀，例如 `tools/bio:search` 和 `tools/lims:search`。

### 在 VM 中使用（virtio-fs，凭据只留在宿主机）

```bash
mcpfs-virtiofs --guest-helper /usr/local/bin/mcpfs --uid 1000 --gid 1000 \
  stdio:// "$XDG_RUNTIME_DIR/bio.sock" -- env PYTHONPATH=$PWD python3 -m biomount
# guest 内：mount -t virtiofs -o ro mcpfs /mnt/bio
```

这种方式下，VM 可以完全断网，所有外部查询都由宿主机代为完成，方便审计。

## 关键设计：怎样适配 mcpfs 的 5 秒硬超时

mcpfs 对每个 MCP 请求的超时固定为 5 秒，不能配置。实测中，gnomAD 和 VEP 的单次请求经常需要 5–8 秒，体量大的 UniProt 条目有时会超过 30 秒。biomount 的处理方式如下：

1. **截止时间**：每次 MCP 调用默认给上游查询 4 秒（`BIOMOUNT_DEADLINE`），给挂载客户端留出返回响应的时间。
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
| `BIOMOUNT_DEADLINE` | 4.0 | 每次调用的等待上限（秒），必须小于 5 |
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

`tests/vfs_probe` 是一个直接链接 `mcpfs-vfs` crate 的 Rust 小程序，流程和 FUSE 挂载完全一样：发现目录、生成工具脚本、读取资源和 skill、调用工具、校验 skill 摘要。只是不经过内核 FUSE，所以在容器或 CI 里也能跑。`tests/probe_output.log` 是一次冷缓存运行的完整输出。

## 已知问题和限制

- **mcpfs 的 bug**：如果 server 声明了 Skills 扩展但没有 `directoryRead` 字段，mcpfs 会 panic（`vfs/src/mcp.rs` 中写了 `settings["directoryRead"]`）。biomount 显式返回 `{"directoryRead": false}` 来规避，升级条件与检查方法见 [mcpfs 兼容记录](docs/upstream-workarounds.md)。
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
└── tests/           test_offline.py · vfs_probe/（Rust 端到端测试）· probe_output.log
```

新增数据源的方法：在 `tools.py` 里用 `@tool(...)` 注册一个函数，用 `fetch`/`fetch_many` 发请求，返回 dict 或 `Text`。在 `sources.py` 登记允许公开的查询字段，在 `source-notices.tsv` 登记条款。需要凭证时通过 Request 的 `secrets` 或 `secret_headers` 传入 Secret。截止时间、后台补完、缓存和 provenance 由 fetch 层处理。
