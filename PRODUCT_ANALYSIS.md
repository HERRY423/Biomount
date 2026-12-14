# mcpfs × 计算生物学：产品方向分析

后续定位更新见[从数据库变更追到研究条件与结果表](docs/blue-ocean.md)和[可重放案例](docs/positioning-pilot.md)。以下保留早期以文件系统为中心的方案，便于追溯取舍。

## 1. mcpfs 是什么（结合源码和实测）

mcpfs 会把一个或多个 MCP server 挂成 Linux 文件系统。挂载方式有两种：FUSE，或者给 VM 用的 virtio-fs。挂载后的映射关系如下：

| MCP 概念 | 挂载后的样子 | 对生物信息学的意义 |
| --- | --- | --- |
| tools | `tools/<name>`：可执行脚本，支持 `--help`、命令行参数或 stdin JSON，失败时退出码非零 | 能直接放进 bash、Snakemake/Nextflow、HPC 作业、R/Python 的 `system()` 调用 |
| resources | `resources/<uri>`：只读文件，可以 `cat`、`grep`、`jq` | 参考数据、基因档案、样本元数据都能当成普通文件读 |
| skills（扩展） | `skills/<name>/SKILL.md`，带 SHA-256 校验 | 分析 SOP 可以版本化、校验完整性，再分发给 agent 或人使用 |
| 多 server | 合并到同一目录，重名时自动加 server 前缀 | 公共数据库、内部 LIMS、ELN 可以放在一个命名空间下 |
| 凭据 | token 只保存在挂载进程里 | 脚本和 agent 拿不到密钥，virtio-fs 下 VM 可以完全断网 |

**会直接影响产品设计的硬约束**（都已在本项目中核实）：

1. **每个 MCP 请求的超时固定为 5 秒，不能配置。** gnomAD、VEP、UniProt 的单次请求经常超过 5 秒，所以必须采用“截止时间 + 后台补完 + 缓存 + 重试”的模式（见 biomount 的 `BIOMOUNT_PENDING` 机制）。长时间运行的任务（比对、结构预测、对接）不能做成同步工具，只能拆成“提交一个文件、查询状态、读取结果”三步。
2. **目录只在挂载时发现一次。** 资源列表是固定的，不适合直接暴露无限大的命名空间（例如“所有基因”）。可行的做法是挂一个精选 panel，长尾查询交给 tool。
3. **只支持 Linux。** macOS 和 Windows 用户需要通过 VM 或 WSL 使用，或者退回到 CLI 直接调用。
4. **项目本身是开发预览版**，我们还发现了一个 panic bug（Skills 扩展缺少 `directoryRead` 字段时）。商业产品不应完全依赖它，应同时提供 CLI 和 MCP 两条入口。

## 2. 为什么“文件系统形态”在生物信息学里特别合适

- **生物信息学本来就是 shell 加文件的世界。** 流程工具、HPC 调度器、samtools/bcftools 都按文件和退出码工作。mcpfs 把 API 变成文件和命令，现有流程不用重写就能接入。
- **AI agent 只需要会用 shell。** Codex 这类以 shell 为主的 agent 不需要配置 MCP 客户端，`ls`、`--help`、`cat SKILL.md` 就能自己发现能力。同一套接口给人用、给脚本用、给 agent 用都可以。
- **可复现性。** JSON 查询结果带 provenance，TSV 和 FASTA 可显式导出带 provenance 的 JSON。请求参数、时间和响应摘要便于复核。skill 带校验和，SOP 文件可以核验完整性。

## 3. 可做的产品方向（按可行性和价值排序）

### A. 公共知识库统一挂载（已实现原型：biomount）

把基因、蛋白、变异、结构、通路、化合物、文献等数据源统一成 13 个命令加一组资源文件。它解决的是“每个数据库都有自己的 API、ID 体系和限速”这个日常痛点。
**主要用户**：湿实验研究者、生信工程师、AI agent。
**下一步**：增加物种（小鼠、斑马鱼、拟南芥）、GTEx 和 HPA 表达数据、OpenTargets、ChEMBL 活性数据、CIViC/OncoKB（需要授权）。

### B. 变异解读工作台（临床或研究级）

把 VEP、ClinVar、gnomAD、约束指标、文献检索和 ACMG 证据清单打包成 skill 加工具，并附带批量 VCF 注释脚本。对于坐标形式的输入，biomount 仅提交 REF 与参考序列一致的记录，其余记录保留可供复核的状态。
**扩展方向**：SpliceAI 或 AlphaMissense 预计算分数（做成资源或本地索引）、ClinGen 剂量敏感性、患者表型（HPO）匹配。
**注意**：如果用于临床，必须做验证，并且受监管约束。产品应定位为“证据整理”，而不是“自动定级”。

### C. 实验室内部数据挂载（LIMS / ELN / 样本库）

把内部系统做成 MCP server 后，`resources/lims/sample/<ID>/metadata.json` 和 `tools/register_sample` 这类接口就能直接用。和 biomount 合并挂载以后，agent 能在同一个目录里完成“查样本 → 查基因 → 写报告”。
**价值**：解决权限和审计问题，token 只保存在挂载进程。这个方向的商业价值最高，因为每个实验室都有数据孤岛。

### D. 测序数据和参考资源的只读挂载

这个方向挂载的是**元数据和小片段**，不是 BAM 文件本身：

- 参考基因组区段，例如 `region_sequence`；
- 引物和 gRNA 的设计输入；
- SRA/ENA 的 run 元数据；
- 项目内样本的 QC 汇总（MultiQC JSON）。

通用大文件可走原生存储（S3、HTTP range、htsget）。常规 MCP 资源需要一次返回完整内容。已固定的本地 v2 Parquet 还可通过 [mcpfs 只读文件描述符通道](docs/mcpfs-paged.md)按块验证和读取。

### E. 异步计算任务接口（结构预测、对接、比对、单细胞批处理）

受 5 秒限制，这类工具只能做成三步：`tools/submit_job` 返回 job id，`resources/jobs/<id>/status.json` 查询状态，`tools/fetch_result` 取结果。工具后端可以对接 HPC、云 GPU、AlphaFold、ColabFold、BLAST。
**价值**：agent 和脚本用统一方式提交和追踪计算，不再直接 ssh 登录集群。
**难点**：资源目录在挂载时就固定了，新 job 不会自动出现。所以状态查询应该用 tool 实现，或者每个 job 单独挂一个 `--resource`。

### F. SOP / skill 分发平台

把标准分析流程（单细胞 QC、差异表达、变异解读、CRISPR 设计）写成带校验的 skill，配合对应的工具一起分发。mcpfs 的 skill 摘要校验正好可以用来做版本锁定。这个方向适合核心实验室或 CRO 统一分析标准。

### G. 教学和培训环境

学生只需要会 shell，就能查询真实数据库。配合缓存可以离线授课，skill 就是教程。这个方向成本低、容易推广。

## 4. 不适合用 mcpfs 做的事

- 大文件读写（FASTQ、BAM、h5ad），以及需要随机访问的数据；
- 需要实时交互的计算（例如交互式可视化）；
- 需要写回大量数据的场景。mcpfs 的资源都是只读的，写操作只能通过工具调用完成。
- 需要在 macOS 或 Windows 上原生运行的桌面产品。

## 5. 建议的推进路线

1. **先用 biomount 原型验证需求。** 找 3–5 个课题组试用一个月，统计哪些工具调用最多、哪些上游最慢。
2. **优先做 C（内部数据挂载）和 B（变异解读）。** 这两个方向痛点明确、愿意付费，并且能利用 mcpfs 的凭据隔离优势。
3. **始终保留 CLI 和标准 MCP 两条入口。** 这样不被 mcpfs 的开发阶段状态和 Linux 限制绑定。biomount 已经这样设计。
4. **向 mcpfs 上游提交 PR：** 修复 `directoryRead` panic，并提出允许配置超时的 issue。如果超时能放宽，E 方向会简单很多。
