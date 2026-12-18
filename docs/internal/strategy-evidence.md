# 战略报告的证据核查

2026-12-13 核查。报告指向的 `4580c26` 与工作分支起点 `78ef8e2` 具有相同的 Git 树 `73028ad4`。按 `biomount/` 与 `rust/` 下 Python、R、Perl、Rust 文件的物理行计，确有 27,426 行。下文以该树为准。ClinVar 两期月表已离线复算，性能数字复核自存档结果，本次未调用模型或发布服务。

**建议先验收一个问题。公开数据更新后，研究者能否在本地找出受影响的具体结论，复核前后原值，并识别哪些记录无法比较？** 这条路径已有可测的输入和对照。市场独占、临床安全性和用户增长仍缺证据。

## 竞争与需求

2026-12-14 补充核查见[竞品对照与研究决策](blue-ocean.md)。其中包括更直接的 LocalVar、Genome Alert!、Mosaic、普通 SQL，以及按同一批原始记录比较四种提醒口径的结果。

| 报告依据 | 核查结果与决策影响 |
| --- | --- |
| 公开检索已被替代 | [BioMCP](https://biomcp.org/reference/mcp-server/) 文档列出 7 个只读工具。[Claude Science](https://www.anthropic.com/news/claude-science-ai-workbench) 发布时提供多库检索，[GPT-Rosalind](https://help.openai.com/en/articles/20001193-gpt-rosalind-for-life-sciences-research) 有准入条件。可据此优先做互操作。工具数不能说明响应速度、离线覆盖或客户选择。 |
| 只有 Biomount 能追踪更新 | [nf-lamin](https://docs.lamin.ai/nf-lamin) 已追踪流程、运行和产物。[Biocodify](https://biocodify.com/blog/clinvar-update-2026-11) 已按新版 ClinVar 重查会员报告。应对照同一变更能否离线追到具体字段、图表与重跑步骤，并测遗漏和误报。 |
| ClinVar 单月重分类 | 上述 Biocodify 文章按 VariationID 去重。61,196 是新增 ID，447 是进入 P/LP 组，1,332 是离开该组，后者包括转为冲突。不能解读为 447 名患者升级或 1,332 例判良性。下节给出独立复算。 |
| 临床采用与增长 | [QIAGEN](https://digitalinsights.qiagen.com/news/blog/clinical/qci-interpret-summer-2026-release/) 披露的超过 550 万是累计检测案例量。仓库提交数、语言比例或缺少发行记录均无法推断活跃用户。30 天千人、语言障碍阻挡九成用户和 10 倍优势均缺少实测依据。 |

## 独立复算 ClinVar 2026 年 10 月至 11 月变化

[离线程序](../../benchmarks/clinvar_monthly_audit.py) 对照 [G3 月档清单](../../examples/clinvar-months/catalog.json) 核验两份 NCBI `variant_summary` 压缩原件的大小、SHA-256 和解压完整性。10 月 1 日和 11 月 5 日分别有 9,223,698 和 9,345,867 个数据行。按 VariationID 跨全部组装和位置去重后为 4,646,126 和 4,707,240 个 ID。若同一 ID 在一期内出现多个不同的 `ClinicalSignificance` 原值，仅计入覆盖量，排除于分类比较。两期均无此情况。上游明确标注的“分类冲突”本身是一个可比较的原值。

| 口径 | 新增 ID | 存量进入 P/LP | 存量离开 P/LP |
| --- | ---: | ---: | ---: |
| [Biocodify 公布值](https://biocodify.com/blog/clinvar-update-2026-11) | 61,196 | 447 | 1,332 |
| 全字段精确匹配三种标签 | 61,196 | **446** | **1,332** |
| 精确匹配，另排除任一期无分类 | 61,196 | 358 | 1,324 |
| 允许分号分隔的附加标签 | 61,196 | 448 | 1,334 |

三种标签为 `Pathogenic`、`Likely pathogenic` 和 `Pathogenic/Likely pathogenic`。主分析把缺分类记作组外，进入数中 88 个此前无分类。离开组的 1,332 个中，1,170 转为分类冲突，153 转为意义未明，8 个无分类，1 个为其他值。新增中 12,452 个属于该组，另有 82 个 ID 不再出现。新增与消失均不参与存量转移。共有 4,646,044 个 ID 能跨期比较，10,777 个原值改变。

**新增与离开数可复现，进入数差 1 个。** 文章没有提供可核验的原件摘要与完整分组规则，无法据此定位差异。这里核对的是两期月表的胚系字段，不能直接套用到周版 VCV XML、体细胞分类、患者或临床处置。

在仓库根目录将 `ARCHIVES` 指向已有两份原件的目录，运行下列命令可逐字节对照[汇总](../../benchmarks/results/clinvar-monthly-audit.json)。脚本仅使用标准库，逐行解压，两个定长索引共约 38 MiB。VariationID 超过一千万或文件与指定版本不符时停止。

```bash
set -o pipefail
python benchmarks/clinvar_monthly_audit.py "$ARCHIVES" | cmp - benchmarks/results/clinvar-monthly-audit.json
```

## 科学结论的边界

- **模型表现。** [Kosmos 论文图 1c](https://arxiv.org/html/2511.02824v2) 的 79.4% 是三篇报告共 102 条陈述中获支持的比例，57.9% 只针对综合解读子集。两者的补数不能用作通用幻觉率。[Windows 记录](../../benchmarks/results/windows.json) 标为 `model: not_run`。应在同一留出集、提示和预算下分别计数错误取值、无依据引用、错误解读、拒答和遗漏。确定性槽位能约束取值，仍需盲审结论方向。即使 100 个独立案例零错误，二项模型的单侧 95% 错误率上界仍约 2.95%。
- **临床历史。** [档案复核](round4-validation.md) 中 143 份月表覆盖 141 个发布月。4.287 亿是物理行数，实际抽取 51 个等位基因。7,242 次相邻比较中 4,302 次可比，54 次改变中 39 次仅星级跨组。50/50 为两套程序一致，人工盲评尚无成绩。[一致性指数 0.6875](../zh/fragility.md) 来自合成数据。预测研究须先分开定义分类变动、评审变动和规则翻转，按发布时间留出未来数据，隔离同一等位的重复观察，报告缺失、校准和相对简单基线的增益。
- **标识和缺失。** [周包](../observatory-sources.md) 的 VCV 差量缺少 VCF 坐标与等位映射。按 VCF 匹配需要独立绑定版本的本地索引、组装和[参考序列上下文](https://vrs.ga4gh.org/en/stable/conventions/normalization.html)。未映射、多解、版本断档和确认无变化应分别计数。[gnomAD 的 AN](https://gnomad.broadinstitute.org/news/2024-04-gnomad-v4-1/) 只反映有基因型调用的等位数。在指定分层和覆盖下未检出，不能推出人群频率为零。
- **分类和统计。** [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/docs/clinsig/) 分列胚系、体细胞临床影响和致癌性，不能共用一条升降级轴。[ACMG 的 VUS 声明](https://www.gimjournal.org/article/S1098-3600(26)00901-9/fulltext) 讨论胚系报告。[PP3/BP4 校准研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC9748256/) 强调预选校准工具，多个相关预测分数不宜直接累加。[行级复核](../../biomount/_evidence/row_evidence.py) 对有检验概率的 RNA 家族复算 BH，未对全部九种表做 BH，也不能据此证明原始设计或模型正确。
- **格式迁移。** [AnnData 0.13](https://anndata.readthedocs.io/en/latest/release-notes/) 默认写 Zarr v3 并自动分片。基线 [spatialdata 依赖](../../pyproject.toml) 限制 AnnData 低于 0.13。[Seurat 导入器](../../biomount_reference_stats/rna_seurat.R) 主动拒绝分层计数。放开这些限制前应验证多层条码唯一、基因顺序、原始计数与供体对应关系，并用等价单层数据做对照。

## 工程验收条件

| 优先核实 | 基线和通过条件 |
| --- | --- |
| 首次使用 | 基线已有[无挂载入口](../quickstart.md)，`bm watch` 检查已安装公告。四源[候选与正式签名发布](../observatory-publishing.md) 分离。分别测试空环境安装、首次获取可信数据和已预置数据的离线复查。带本地扩展的 wheel 受[平台与 ABI](https://packaging.python.org/en/latest/specifications/platform-compatibility-tags/) 限制。 |
| 端到端速度 | [Windows 五轮](../../benchmarks/results/windows.json) 的 2,954.016 和 8.623 ms 是整组操作中位数，[计时](../../benchmarks/compare.py) 单列 MCP 初始化 387.805 ms。[165 µs](../zh/incremental.md) 只测合成规则的进程内更新。应按平台分报冷启动与热调用的中位数、P95 和失败率。[列式查询](../columnar.md) 优化还须绑定可信根、校验实际读取的元数据与块，测试文件替换和损坏，对照完整核验结果。 |
| 调用成本 | [目录测试](../../benchmarks/results/catalog-readers-linux.json) 量的是 18 个工具在 `o200k_base` 下的 4,934 个 token。[8,000 篇文献的提速](../../benchmarks/results/project-paths-linux.json) 只测路径派发，采集与渲染被替代。应以相同任务统计客户端实际发送的目录、命令、输出和重试，不能直接换算每轮节省。 |
| 可审计读取 | [工作区](../zh/evidence-workspace.md) 已能通过 MCP 读取复核资源，普通挂载读取不会自动引用。[FUSE 缓存与预读](https://docs.kernel.org/filesystems/fuse/fuse-io.html) 会改变服务端看到的请求。按句柄记录版本和成功返回的区间，区分打开、部分交付、完整交付、显式引用和人工签审。[MCP 进度通知](https://modelcontextprotocol.io/specification/2025-11-25/basic/lifecycle#timeouts) 可选，仍需总时限与取消路径。 |
| 安全、许可与合规 | [固定版 mcpfs](https://github.com/openai/mcpfs/tree/48b359f59fb58b7d679594d42dadaa205fd2e62c) 自称开发演示。[QEMU 禁用网卡](https://www.qemu.org/docs/master/system/invocation.html) 仍保留宿主服务、共享目录和输出通道。须单独审核数据流和隔离失效，禁止静默降级。镜像摘要不能充当硬件证明。[SpliceAI](https://github.com/Illumina/SpliceAI) 的代码和模型许可不同，需逐项审查商用和再分发。美国场景应按[软件用途](https://www.fda.gov/media/109618/download)及[适用记录要求](https://www.fda.gov/regulatory-information/search-fda-guidance-documents/part-11-electronic-records-electronic-signatures-scope-and-application)评估，离线运行与签名本身不赋予监管资格。 |
