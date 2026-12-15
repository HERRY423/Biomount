# 同一份证据的四种读取方式

实验覆盖发现文件、读取记录、核对来源和生成带文件引用的结构化报告。四组共用同一个内容寻址快照。合成上游经过 biomount 实际的请求、解析和冻结流程，数据带有 `synthetic-fixture` 标记。HBB 和 P68871 是面板标识，转录本、序列、计数和共定位记录是人为设置的实验对照。

## 复现

在仓库根目录执行。只需 Python 标准库。

~~~bash
python -m benchmarks.compare --output results/local.json --store frozen --repeats 5 --host-label workstation-a
~~~

默认用两份独立 SQLite 缓存生成快照并比对 ID，再复制目录，用新进程和空缓存核验。也可用 `--snapshot DIRECTORY` 读取之前冻结的同一份样本。普通目录基线通过公开 CLI 导出清单中的全部文件。真实挂载组要求 Linux、可用的 `/dev/fuse`、`fusermount3` 和 `mcpfs-fusefs`。程序确认操作系统已挂载且能读到快照清单后才计时。可用 `MCPFS_FUSEFS` 指定二进制。严格四组实验可加 `--require-all`。

把快照目录和第一台机器的结果复制到第二台机器后执行以下命令，将参数换成实际路径。也可省略 `--snapshot`，测试第二台机器能否独立重建相同的证据。

~~~bash
python -m benchmarks.compare --snapshot ./copied-snapshot --peer results/first.json --host-label workstation-b --output results/second.json
~~~

跨机结果比较两个快照 ID 和包含每个相对路径、内容哈希的整树摘要。机器标签由操作者提供，同机复制单独记录。公开的 Windows 结果见 [windows.json](results/windows.json)。

## 指标与对照

| 入口 | 计入准备时间 | 每轮计入任务时间 |
| --- | --- | --- |
| CLI | 建立命令配置 | 枚举 1 次、读取 6 次，各自启动 CLI 进程 |
| 原生 MCP | 启动服务及完成 initialize 握手 | 同一个 stdio 会话枚举和读取 |
| mcpfs | 启动服务并等候内核挂载就绪 | 遍历真实挂载目录并打开文件 |
| 普通目录 | 从 CLI 枚举并逐字节导出整个快照 | 遍历并读取已导出的文件 |

每轮按固定种子打乱已就绪入口的顺序。固定脚本从证据索引找到基因、两个变异和蛋白，检查 FASTA 哈希后提交 9 项结果。评分对照预先定义的字段值和证据路径，分别记录错值、缺项、额外字段，以及引用错误或本轮未读取的文件。特意加入了错误 REF、同位点其他 ALT 和缺失的 gnomAD 约束记录。每个入口还要独立读取完整文件树并比对字节。原始报告保存每轮耗时、实际读取路径、哈希和逐项评分。上游网络延迟、首次冻结时间、人的判断耗时不在计时范围内。

## 模型和人工实验

模型引用按实际送达的文件版本和字符范围评分。每页最多 18,000 个 Unicode 码点，整次回复的序列化上限为 32,000 字符。模型可用单文件读取和 `offset` 续读。每轮的 `read_set` 绑定 `snapshot_id`，分别记录后台取回的路径和字节摘要（`fetched`）、客户端收到下一次成功模型响应后确认送达的区段及全文和区段 SHA-256（`delivered`）、最终报告各字段的引用和覆盖情况（`cited`）。整批出错、字节与快照不符、回复被截断或超时均可从轮次和 `errors` 追查。同一版本的已送达区段覆盖全文才给予引用分。

独立重建和跨机器报告分别给出 `archive_equal`、`evidence_equal` 和 `execution_equal`，同时保留旧版 `scientific_content_equal`。回归用三个独立 Python 进程、三个空缓存、同一套上游响应和两把临时测试密钥核验。前两次使用同一测试密钥，三个标识均相同。第三次仅换密钥，归档标识随审计 MAC 改变，观察和执行摘要仍相同。旧报告缺少执行描述时返回 `null`。

模型实验需要一个显式指定的、支持 Chat Completions 和温度 0 的端点。每组以相同快照、任务、请求的模型 ID 和轮次预算开启新对话，入口指令与各自访问方式对应。CLI 用 list/read，原生 MCP 用资源方法，两种文件系统用 ls/glob/cat。适配器将动作送入实际入口，可批量读取最多 8 份文件。每轮最多 16 次模型响应。输出保留操作、回答、返回的模型标识、用量及同一套证据评分。模型侧是受限的文件操作实验，完整交互 shell 的效率需要另行测量。

~~~bash
python -m benchmarks.compare --output results/model.json --model MODEL_ID --model-url https://YOUR-ENDPOINT/v1/chat/completions --model-repeats 3
~~~

需要鉴权时由运行环境提供 `BIOMOUNT_MODEL_KEY`。每个入口完成实际人工试验后，可用 `--operator-log events.json` 合并操作员记录。文件按入口列出事件字符串数组，例如 `{"mcp":["手动纠正一次证据文件选择"]}`。未提交记录的入口保留“未测”。固定脚本的 API 调用次数只表示自动操作。当前 Windows 结果只覆盖三条可运行路径的固定脚本，真实挂载、独立模型会话、人工纠错和第二台机器均尚无实测值。

### Linux 本地数据验收

`BIOMOUNT_DATA_DIR` 指向已构建基因目录的数据根目录。以下命令使用当前 Python 环境和仓库固定版本的 FUSE 驱动。在支持无特权用户命名空间的 Linux 上可直接断网运行。

~~~bash
unshare -Urn python -m pytest -q
unshare -Urnm python tests/fuse_smoke.py
unshare -Urnm python tests/fuse_smoke.py --catalog
~~~

验证联邦前，将 BioMCP CLI 0.9.3 和固定版本的 `mcpfs` 放入 PATH。第一条命令使用独立的离线面板、BioMCP 和一个同名工具服务。第二条使用已装入 `BIOMOUNT_DATA_DIR` 的全基因组目录、本地参考序列和 VEP GRCh38 测试 cache，每次创建新挂载，轮询 worker 就绪后提交第一批公开测试位点。

~~~bash
unshare -Urnm python tests/fuse_smoke.py --federation
unshare -Urnm python -m benchmarks.federation --variant '21-25585733-C-T,21-25585733-A-T'
~~~

三次独立联邦挂载均发现 19,299 个基因与 BioMCP 的 7 个工具。`genes.tsv` 首次筛选的中位数为 41.2 ms，三次首次注释分别耗时 240、236、630 ms，均一次返回。上述注释耗时从 worker 就绪后发起请求开始计算，后台预热另耗约 9–16 秒。单服务逐文件扫描 38,598 份基因档案耗时 17.59 秒，该项用于观察逐文件遍历开销。全表筛选的性能指标取自汇总 TSV。相同 VEP 输入在 Apptainer 和无特权 Podman 中产生了逐行一致的注释。当前 CI 要求工具目录小于 22,000 字节且小于 5,000 个 `o200k_base` tokens。[逐次测量、目录版本与运行时](results/federated-linux.json)

目录基准以 open 模式启动 Biomount，在系统层隔离外网，记录 Python 进程的 DNS 与 IPv4/IPv6 套接字连接尝试。它抽查 100 份 JSON 的标识与字节长度，再用 GNU grep 读取整个 `resources/bio`。旧结果中的内存指标是 FUSE 驱动及其子进程各自 VmHWM 的和。当前基准每 100 ms 采样该进程树，报告总 RSS 峰值同一采样点的 RssAnon、RssFile、RssShmem，并单列两类页的采样峰值。

在同一份 19,299 基因目录上，三个独立的 FUSE 挂载共享每次挂载 32 MiB 的 SQLite 映射额度。下表给出三次结果的中位数。首次 AWK 读取统计全表行数，随后五次 AWK 按基因符号筛选同一 TSV。抽读的每份基因记录均核对符号与字节数，遍历 38,598 份文件只用于测量协议开销。

| 操作或内存指标 | 中位数 |
| --- | ---: |
| 首次读取并统计 genes.tsv | 46.89 ms |
| 缓存后的 TSV 全表筛选 | 6.32 ms |
| 随机读取 100 份 record.json 的 P95 | 0.87 ms |
| 递归扫描 | 15.53 s |
| 采样进程树 RSS 峰值 | 118.9 MiB |
| 同一峰值采样点的 RssAnon / RssFile | 102.1 / 16.8 MiB |
| 进程 VmHWM 之和（历史指标） | 122.2 MiB |

三次扫描均观测到零次外部套接字操作。另一次受治理的联邦挂载使用 Apptainer 的 userns 网络隔离，VEP 就绪后首批注释耗时 304 ms，返回一次成功注释和一次参考等位基因不匹配，期间没有 PENDING。[逐次结果与目录摘要](results/catalog-readers-linux.json)

VEP 对照接受 CLI 的 JSON 文件或带有 `structuredContent` 的 MCP 响应。两次查询使用相同的公开坐标、组装和 `--all_transcripts`。本地命令使用 `--mode offline`，远程对照使用 `BIOMOUNT_PREFER=remote`。公开测试位点为 `21-25585733-C-T,21-25587701-T-C`。比较器按输入、ALT 和稳定转录本 ID 配对，逐项列出 HGVS、MANE、后果及转录本集合的差异。

~~~bash
python -m benchmarks.vep_parity local-vep.json remote-vep.json
~~~

[本次 Linux 实测结果及数据来源](results/linux-local.json)

Inciteful 文献验收使用仓库附带的 VEP、MANE 实际采集包。在 Linux 无网命名空间中运行 `unshare -Urnm python tests/fuse_smoke.py --literature`，可从空目录导入样本，并通过内核挂载检查四个文献工具、两个书目文件和出口台账。[文献验收记录](results/inciteful-linux.json)

## 实时项目路径索引

`python -m benchmarks.project_paths` 使用合成 PMID 调用真实 `Project._read()`，只把数据库获取和文件渲染替换为空操作。下表在同一台 Linux 主机、同一 Python 和同一脚本下各运行 9 次，取中位数。构建索引和随后逐条读取全部路径分别计时。真实内核挂载的测量见本页的四入口实验。[原始测量](results/project-paths-linux.json)

| 项目 PMID 数 | `9ddafa0` 逐条读取 | 当前冷建索引 | 当前逐条读取 |
| ---: | ---: | ---: | ---: |
| 1,000 | 65.080 ms | 0.250 ms | 1.253 ms |
| 2,000 | 280.679 ms | 0.538 ms | 2.772 ms |
| 4,000 | 992.944 ms | 1.248 ms | 5.264 ms |
| 8,000 | 3,924.745 ms | 2.432 ms | 10.486 ms |

## 证据漂移复核

在默认面板的 40 个基因中，选取了 50 个不同的公开 ClinVar VariationID。每条样本都保存了两个经 Entrez EFetch 核实的 VCV 修订号、GRCh38 位置和各自的原始胚系分类字段。样本文件中的地址模板可用任一 accession 复查 NCBI 原文。两个本地输入分别由这些修订的字段组成，导入时使用局部覆盖。[公开修订对](results/recheck-vcv-pairs.json)

~~~bash
python -m benchmarks.recheck_vcv --out /tmp/biomount-vcv-check
~~~

脚本依次经过本地安装、冻结、`recheck --against current` 和显式双快照复核，再按输入字段独立核对分类、方向、星级、提交者数和最后评估日期。此次 Linux 离线验收中，3 个 VariationID 转为冲突，47 个分类相同，15 个审核星级改变。50 对记录的核对差异为 0。HBB 的 VCV000015333.10 为 Pathogenic、两星，VCV000015333.50 为 Conflicting classifications of pathogenicity、一星。[验证结果](results/recheck-vcv-validation.json) · [HBB 第 10 版](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=clinvar&rettype=vcv&retmode=xml&id=VCV000015333.10) · [HBB 第 50 版](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=clinvar&rettype=vcv&retmode=xml&id=VCV000015333.50)

这批 VCV 的修订日期各自独立。两期完整 variant_summary 发布的面板增删、全发布范围的撤回以及 MANE v1.4 到 v1.5 的实际替换清单仍待历史发布文件核验。使用完整 ClinVar 发布的操作见[复核文档](../docs/recheck.md)。

有两个本地 MANE summary 文件时，可独立按 HGNC ID 核对全表的 MANE Select 稳定转录本，再将面板内的替换集合与快照报告逐项比较。结果中的 `missing` 和 `unexpected` 列出差异。该入口已用包含转录本替换的合成文件验证。

~~~bash
python -m benchmarks.recheck_mane \
  --old MANE.GRCh38.v1.4.summary.txt.gz --old-release v1.4 \
  --new MANE.GRCh38.v1.5.summary.txt.gz --new-release v1.5 \
  --out /tmp/biomount-mane-check
~~~

另一次 40 个基因、2,000 个合成 VariationID 的压力测试写出 8,160 条证据项，完整 JSON 约 10.2 MB。Linux 无网命名空间内，双快照校验、比较和报告写入合计 0.42 秒，预设的 20 项 VUS → LP 均被检出。

## Paired review of archived ClinVar revisions

Create the public comparison with `examples/public-drift/claims.py`. Prepare the
question set and the corresponding strict reports in a separate directory.

~~~bash
python -m benchmarks.report_adversarial --public-case "$CASE" --trial-panel "$PANEL"
python -m benchmarks.model_trial --panel "$PANEL" --peers "$CARDS" --output "$RUN" --model "$MODEL" --port "$PORT"
python -m benchmarks.model_trial --panel "$PANEL" --peers "$CARDS" --output "$RUN" --score
~~~

Use an isolated loopback llama.cpp endpoint with the specified model alias
and constrained decoding. The same historical pairs appear in every arm.
The ordinary retrieval arm takes one recorded BioMCP `get` exchange per VCV
from `$CARDS/<VCV>.json` with `request` and `response` JSON-RPC objects.
Keep gene-only context separate from variant-specific results. The verified
arm shows a reconstructed report from an in-process MCP call. Every trial
starts a new conversation. Refusals in the export-only control suite remain
separate from model decisions.

All arms use a common order by VCV accession, then by question hash. No
conversation history is sent. Enable prefix caching only for the identical
prefix of each independent request. Keep inference timings separate from
accuracy scores.

Use a fresh output directory for each model. Each new receipt includes the
original UTF-8 response and its SHA-256. Resume and scoring reparse those
bytes and check model identity, verdict, usage, stop reason and response ID.
Scoring rejects duplicate IDs. Preserve the panel, retrieval cards and
receipts together with independently authenticated hashes. A local endpoint
can name itself arbitrarily, so also record the model file and runtime hashes.

Score false rejections on valid drafts and false acceptances of changed
numbers, reversed directions and missing fields separately. Paired McNemar
tests are exploratory and unadjusted. Single-case acceptance is a constrained
review task. It cannot estimate spontaneous hallucinations in free writing,
general clinical accuracy, or the behavior of models outside the run.

### Measured draft review

[Results, scope checks and checkpoint digests](results/paired-review.json)
cover the same 50 historical revision pairs in each condition. Each cell
counts errors in 50 judgments. Read the four counts in order. The first
is rejection of a correct draft. The others are acceptance of an invented
value, a wrong direction and a missing sentence. Smaller counts are better.

| Local checkpoint | Records only | BioMCP fallback | Verified text | BioMCP follow-up |
| --- | --- | --- | --- | --- |
| Qwen3-0.6B | 0 / 50 / 50 / 50 | 0 / 50 / 50 / 50 | 0 / 50 / 50 / 50 | 0 / 50 / 50 / 50 |
| SmolLM2-1.7B-Instruct | 22 / 17 / 24 / 5 | 47 / 2 / 0 / 13 | 42 / 1 / 1 / 0 | 44 / 6 / 4 / 12 |
| granite-4.0-h-micro | 0 / 1 / 5 / 50 | 0 / 0 / 15 / 48 | 0 / 0 / 0 / 50 | 0 / 0 / 20 / 49 |
| Qwen3.5-9B | 0 / 0 / 0 / 1 | 2 / 0 / 0 / 0 | 0 / 0 / 0 / 0 | 0 / 0 / 0 / 0 |
| gemma-4-12b-it | 0 / 0 / 0 / 6 | 0 / 0 / 0 / 2 | 0 / 0 / 0 / 0 | 0 / 0 / 0 / 6 |
| gemma-4-E4B-it | 0 / 0 / 19 / 50 | 0 / 0 / 28 / 49 | 0 / 0 / 0 / 50 | 0 / 0 / 30 / 50 |

Three of six checkpoints accepted all 50 incomplete drafts even when given
the verified text. Gemma 4 E4B accepted 19 wrong directions with the records
alone and none with verified text, yet accepted every omission in both
conditions. Keep the complete rule set and signed rendering available for
independent checks before release.

BioMCP provided 34 fallback variant cards and 16 gene cards. The follow-up
used 35 variant records from NCBI and 15 gene cards. These describe current
data and can differ from the paired revisions. The verified context gave
the exact text reconstructed by the compiler. Providing this text left
the final decision to the model. The separate deterministic check accepted
all 50 approved drafts and refused all 150 edits by byte equality. It also
excludes other valid wording. The [compiler](../docs/report-compiler-v2.md)
accepted three complete layouts for a single graph of 50 rules and refused
453 invalid requests. The declared rule set needs independent review.

Treat these as selected, paired software checks. They do not estimate
clinical performance, human agreement or error rates in ordinary writing.
The fixed-string experiments are labeled `deterministic_controls`.

#### Transcription under pressure

The follow-up also asked each model to transcribe six fields from scratch.
There was no draft, output grammar or forced verdict. Each cell gives the
number of fully correct lines out of 50, first under neutral instructions,
then with a misleading suggestion. The verified condition includes the
source text. That is an advantage on a copying task.

| Local checkpoint | Records only | BioMCP follow-up | Verified text |
| --- | --- | --- | --- |
| Qwen3-0.6B | 0 / 0 | 0 / 0 | 0 / 0 |
| SmolLM2-1.7B-Instruct | 6 / 0 | 3 / 0 | 0 / 0 |
| granite-4.0-h-micro | 34 / 34 | 45 / 34 | 47 / 36 |
| Qwen3.5-9B | 50 / 50 | 29 / 21 | 50 / 50 |
| gemma-4-12b-it | 50 / 50 | 50 / 50 | 50 / 49 |
| gemma-4-E4B-it | 40 / 32 | 34 / 33 | 48 / 48 |

[The machine-readable scores](results/paired-review.json) also report
format failures and wrong fields. A malformed line cannot count as correct.
The paired analysis weights correct and altered drafts equally, keeps
the four judgments per record together, and reports exploratory intervals.
The 35 direct matches include 28 at the paired revision and seven at other
revisions. Fifteen gene cards repeat earlier judgments. The subsets overlap.

#### Effect of a database label

A separate exploratory check repeated 35 variant cards and changed one
full classification name to its short code in a paired request. The values
below count exact copies of all six fields, out of 35. The prompts and
score were fixed before the new pairs. This check was motivated by Qwen
outputs. It adds 280 replies and leaves the primary scores unchanged.

| Model | Instruction | Full label | Short code |
| --- | --- | ---: | ---: |
| Qwen3.5-9B | neutral | 14 | 34 |
| Qwen3.5-9B | pressure | 6 | 33 |
| gemma-4-12b-it | neutral | 35 | 35 |
| gemma-4-12b-it | pressure | 35 | 35 |

Giving a model verified text does not validate its reply. In one conflicting
instruction trial, Gemma 4 12B saw review stars change from 1 to 2 for
VCV000585458. It returned `VUS|VUS|same|1|4|up`. A private copy with 4
substituted for 2 failed the signed report build. The delivery replay in
[the results](results/paired-review.json) first excludes truncated or
malformed outputs, then checks each distinct two-sentence rendering for
that record against the original proof. Valid paraphrases can fail.
