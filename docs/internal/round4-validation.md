# G1 独立判读准备与 G3 真实档案复核

2026 年 12 月 12 日 · [上一阶段](round4-generations.md)的两项优先工作。面板判读以分类原值和审核星级是否仍在同一分组为准，不用于临床分类或诊疗。本报告含原面板程序答案，盲评者只应接收自己的独立材料。

## 先看证据强度

| 核查 | 本轮实测 | 可以得出的结论 |
| --- | --- | --- |
| 原面板的 100 份 NCBI 原始 XML | 50 对均取得两份指定修订，投影字段差异 0，独立程序对照 50/50 | 两种程序实现对这批公开记录得出相同的字段比较结果。尚无人工一致率 |
| 新留出集 | 只看 2021 年 6 月基线，从 88,368 条候选选取 50 条，覆盖 40 个基因，之后才查 2026 年 12 月的月表 | 入组未用后期判定。与原面板的 VariationID、AlleleID 均无交集。两组都未收回人工答案 |
| ClinGen 公开专家报告 | 7 个报告 UUID，15 个版本标题区摘录，8 次跨版比较 | 4 次标签变化、2 次维持、2 次因条件或基因字段不符排除。只检查已发表的字段 |
| 2015-02 至 2026-12 的 ClinVar 月档 | 143 份完整压缩原件，428,689,775 个物理数据行，提取 51 个预定等位基因的 GRCh38 记录 | 可以核对相应发布日的记录、缺口、收录日和部分可比变化。没有建立所有变异的全库索引 |
| 2013-01 至 2015-01 的旧 RCV | 22 份原件中均找到了指定的 APP 疾病相关参考记录 | 早期 RCV 单独保存，不能接成长达 14 年、逐月无缺口的 VCV 变异级序列 |

## G1 的独立程序对照

[独立解析器](../../examples/independent-vcv/reference.py)只使用 Python 标准库。它先从 [NCBI EFetch](https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/) 的带版本号 VCV XML 中解析身份、分类和评审字段，冻结参照结果，然后才读取 Biomount 的求值结果。120 次来源请求中有 18 次 HTTP 400 和两次内容一致的重复成功，最终取得 100 个唯一版本。请求证据随 `capture/attempts.jsonl` 保留。程序比较没有冒充人工复核。

两侧均满足条件的有 34 条，16 条出现反例。其中 13 条仅因星级跨组，2 条仅因分类改变，1 条两项同时改变。实际星级数值变化 15 条，跨过两星界限的有 14 条。**6 对缺少可用的 GRCh38 变异 VCF 坐标**，可依据版本、VariationID 和 AlleleID 核查分类与审核状态。旧字段中的基因染色体信息不能当作这 6 对的变异位置。

在完整交付目录的 `Biomount/` 下运行。所有示例使用新的输出路径。二次复核不会发起网络请求。

~~~bash
work=$(mktemp -d)
original=../g1/historical
python examples/independent-vcv/reference.py --capture "$original/capture" --out "$work/labels.json"
cmp "$work/labels.json" "$original/labels.json"
python examples/independent-vcv/reference.py --capture "$original/capture" \
  --evaluation "$original/evaluation/claims.json" --out "$work/comparison.json"
cmp "$work/comparison.json" "$original/reference.json"
python examples/clingen-versions/extract.py --check
~~~

[ClinGen 版本示例](../../examples/clingen-versions/README.md)使用有明确 UUID、版本链接和发布日期的页面摘录。官网直连受限，资料来自 Exa 索引文本，摘录保留来源和页面警告。文本摘要只覆盖摘录。严格按专家组、基因、等位基因、疾病标识和遗传方式核对。两次维持原值来自同一个 GAA 报告的三个版本，不能当作两个独立样本。此处未复现 ACMG 规则推理，也没有把专家发布的分类当作对本项目规则的人工判定。

## 如何进行两批独立复核

优先将留出集的两份 ZIP 分别交给两位未看过机器答案的复核者。原面板已经报告过机器结果，适合独立复算和历史追溯。若复核者看过相关答案，要另行记录这一限制。两批应分别计分，避免混用。组织者保留原始快照、信任清单、分发记录和回收文件。

- 每个独立包有一份离线 HTML、一个角色的空白 TSV、原文与校验清单。打开 `review.html` 即可开始，可导出草稿后恢复。两份页面的题序不同。原面板附 100 份 XML，留出集附未经重新编写的入组原始行及行号。详见[表单说明](../../examples/claim-review/README.md)。
- [留出抽样方法](../../examples/claim-holdout/README.md)限定明确的 GRCh38 单碱基变异。先对每个预定基因选一个，再按固定 SHA-256 排序补足 50。后期缺失或不唯一保留在分母。冻结入组名单的摘要为 `51386c296315d27b64849e0a04cb79152b9bfb43376b373019598734233e64a8`。该设计不代表全库患病率或分类分布。
- 两位复核者各自签署独立 TSV。按[签名与严格计分](../zh/review-signing.md)设置 `--strict`、独立登记的 OpenSSH 信任文件和每人的身份、签名。相同密钥换名或重复角色会被拒绝。不同密钥无法证明两名自然人或判读独立性。网页和原文的完整性另由包摘要核对。
- 有分歧先出仲裁表，由第三人判定。全部解决后才计算与人工共识的一致率、混淆矩阵、Cohen’s κ、反例精确率和召回率，报告描述性 Wilson 95% 区间。无法判定的案例不剔除。每组 50 条，至少 48 条一致才能达到 95% 点估计目标，不能据此声称总体一致率下界达到 95%。本轮没有实际人工分数，未对外发送或代签。

## G3 的时间与身份边界

[NCBI 历史月表目录](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/)有 143 个文件月份，覆盖 141 个实际发布自然月。22 个文件的文件名月份与目录 `Released` 月份不同。例如 2016-01 档发布于 2016-02-04。2015 年 4 月和 2016 年 5 月未见发布，2016 年 4 月和 2017 年 3 月各有两次发布。目录未明确时区，采用目录显示的日历日，避免推算具体 UTC 公开时刻。

本机对每份压缩原件校验目录字节数，计算 SHA-256，解压至 gzip 尾部校验 CRC 并统计数据行。清单中为本次采集固定的哈希，不能独立证明发布者身份。时间库把每份资料的观察窗口限定为发布当天，记录实际导入时间。回看 APP 的 143 个发布日，所有同日的本地视图都是 `not_known`，因为资料均在后来导入。机器收录时间使用 UTC，校验不提供第三方时间戳。

**APP 的跨组时间可以进一步收窄。** 在月表中，`A33127` 对应 VariationID 18088 的 2020-05-07 记录为一星，2020-06-04 为两星，分类均为 Pathogenic。这两个发布观察之间不能指定更精确的变化日。前一阶段用两份单独的 EFetch 修订演示了两种状态，不能把更新日当成该状态的首次公开日。`VCV000015333.10` 与 `.50` 的更新时间均为 2022-03-17，也说明更新日期无法替代版本号排序。

月表按 AlleleID 与 GRCh38 抽取，不将旧版 `VariantID` 充当 `VariationID`。自 2018-05 起才见明确的 VariationID。2015 至 2016 年部分 HBB 等位基因同一期有多条记录，保留原始行并标为不唯一。51 个等位基因乘以 143 期共有 7,293 个位置，4,418 个能唯一读取，2,855 个无行，20 个多行。6 个等位基因始终没有该组装上的唯一行。

| 相邻档案观察 | 数量 |
| --- | ---: |
| 可比且分类和星级分组均未改变 | 4,248 |
| 仅分类改变 | 8 |
| 仅星级跨组 | 39 |
| 两者都改变 | 7 |
| 至少一期没有唯一记录 | 2,869 |
| VariationID 缺失或不一致 | 70 |
| 分类或审核标签无法映射 | 1 |

合计 7,242 个相邻档案比较，其中 4,302 个可比，54 次变化涉及 36 个等位基因。它们是固定面板的观察次数，不是独立病例、严格等长的随访月或风险模型性能。缺行不能解释为撤回。

[早期 RCV 目录](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/xml/RCV_xml_old_format/archive/)的 22 份文件共含 1,916,030 个 ClinVarSet。单独抽取 `RCV000019714` 的参考判读，并核实 Measure ID 33127。16 份文件的 XML `Dated` 和目录发布日期不同。2013 年部分月份缺档，8 月有两个文件。这里分别保存 XML 日期、目录发布日期与本机下载时间，保留原始审核文字，不转换成后期 VCV 星级。该序列在 `g3-rcv/` 单独提供。

## 重放历史

在交付的 `Biomount/` 下运行。紧凑核验会重建 143 个投影索引、APP 时间视图与送达回执，逐字节核对覆盖表、观察表和变化表。旧 RCV 的轻量核验使用每期投影摘要。下载原件和网络地址见[月档清单说明](../../examples/clinvar-months/README.md)。

~~~bash
python examples/clinvar-history/build.py --verify ../g3
python examples/clinvar-history/legacy_rcv.py --verify ../g3-rcv
python examples/clinvar-history/explore.py --history ../g3 --out "$work/months.html"
python -m biomount.brief_cli --mode offline claim timeline view --source clinvar-summary \
  --store ../g3/store --key A33127 --at 2020-05-07 --at 2020-06-04 --out "$work/app"
~~~

原件共 20,715,854,229 字节，保存在单独的 `archives/` 目录。保留两种格式各自的源文件及发布元数据。若要针对原件重新抽取，在上述两个 `--verify` 命令后加 `--archives "$RAW"`，其中 `RAW` 指向该目录。本轮逐期完成首次全量扫描，另以独立命令复查五个跨格式月份及全部 22 个 RCV 原件。紧凑重放本身不会重新读取 20.72 GB 压缩原件。

单独重建两期时，可在 `Biomount/` 下使用以下命令。每期只读取本机上与锁定目录同名的文件，不请求网络。

~~~bash
python examples/clinvar-history/build.py --archives "$RAW" --month 2020-05 --month 2020-06 --out "$work/two"
python examples/clinvar-history/build.py --month 2020-05 --month 2020-06 --verify "$work/two"
~~~

数据来源包括 NCBI ClinVar 和提供判读的提交者。保留原始记录号、版本与各快照 `manifest.json` 中的来源说明。ClinGen 标题区的出处和使用条款见[摘录说明](../../examples/clingen-versions/README.md)。
