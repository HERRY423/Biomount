# Biomount 第四轮基础设施验收

后续的[第 3 节 G1–G6 验收记录](round4-generations.md)沿用本页的增量比较和读取回执，另行验证规则、缓存、历史查询、风险估计、徽章和贡献草稿。

2026 年 12 月 12 日 · 接续[上一轮整改](round4-review.md)，对应原技术报告第 4 节。数据管理归入 `bm data`，实验功能由 `bm exp` 显式启用。这轮验证从公开源变化定位待复核规则，再用冻结证据复算。

**历史回放中，100 个观测量有 18 个变化，触发 50 条规则中的 17 条重算。** 其中 16 条不再满足原条件，另 1 条虽然输入改变，条件仍成立。再次输入同一版本时重算 0 条，回退到基线时重算 17 条。三批均与完整 Python 求值逐条一致。该实验检验规则执行与依赖定位，不能推断临床准确率或全库变化率。

## 1. 五项交付与边界

| 第 4 节项目 | 这轮可运行的能力 | 尚待验证或启用 |
| --- | --- | --- |
| 全量观测站 | [四源解析](../observatory-sources.md)、[周度采集](../observatory-weekly.md)、磁盘排序去重、差量分片和连续性检查。只有在校验和必要的上传完成后才更新比较基线。 | 周任务默认停用。尚未在专属 runner 上完成四个真实全量来源的同周采集或连续六周运行。 |
| Keyless 签名与透明日志 | [GitHub OIDC、Cosign 与 Rekor](../observatory-publishing.md)绑定清单身份和分片摘要。独立 Git 分支及 GHCR 通过 ORAS 分发同一份签名。保留 [SSH 私有移交](../verified-handoff.md)。 | 已做本地 Git 和 OCI 往返及错误签名测试。尚未由本项目正式签发、写入 Rekor 或推送到双通道。 |
| 增量引擎核心 | [Rust 引擎与 Python 适配器](../zh/incremental.md)支持多批变化、重复输入、回滚、缺失证据和逐条全量对照。 | 索引在一次进程内复用。Python 每批仍校验快照并提取唯一观测量。正式回执由 `bm claim` 生成。 |
| 列式本地存储 | [Arrow 与 DuckDB](../columnar.md)导出和校验已安装的 ClinVar 及 gnomAD 切片，支持有界坐标查询。原 SQLite 和标准库路径仍可用。 | 查询需要保留原本地源库。尚未测量真实全库下校验、排序、并发查询的成本。 |
| 发布与入口 | [1.0.0 本地候选](../distribution.md)包含 sdist、wheel、绑定源码摘要的 Bioconda 配方和 MCP Registry 描述。四个常用入口为 `bm watch / claim / verify / serve`。 | 项目源码仍为 `0.3.0.dev0`。正式 PyPI 发布、Bioconda 审核和 MCP Registry 登记均未执行。 |

## 2. 从两期数据定位待复核规则

在仓库根目录用 Python 3.12 安装可选依赖。首条安装命令可能需要网络。演练从本地输入开始，无需凭据。

~~~bash
python -m pip install '.[columnar]' pyarrow==21.0.0
work=$(mktemp -d)
python examples/observatory/demo.py --work "$work/demo"
bm --mode offline data observatory verify "$work/demo/candidate" \
  --baseline "$work/demo/baseline" --current "$work/demo/current" \
  --rules examples/hybrid-discovery/claims.json
~~~

示例使用仓库收录的 APP 两次 ClinVar 修订和一份 HGNC 记录。MANE 与撤稿表为合成数据。ClinVar、MANE 各有 1 条变化，HGNC 1 条未变。撤稿表有 1 条仅在旧版出现、1 条仅在新版出现、1 条相同。单侧出现只描述两份输入的集合关系。更正、关注声明和撤稿保留各自的事件类型。

`local_review.candidate_rule_ordinals` 为 `[1]`，表示第 1 条规则引用的 VCV 有变化。匹配只使用 ClinVar VariationID，序号从 1 起算。它不检查这一规则的 gnomAD 频率前提，也无法从未命中推断规则仍然成立。匹配结果只在接收端输出，规则和命中明细均不写入公开包。随后应使用相关项目的两份冻结快照，按[增量预览](../zh/incremental.md)或[完整复核](../zh/claims.md)操作。公开 VCV 无法替代缺失的本地观测或读取回执。

## 3. 如何读懂核验结果

- **范围。** 默认 `sample`。使用 `build --scope full` 时，两期均须达到最低行数，且各来源的共有主键数至少为较大一期的 80%。四个下限依次为 ClinVar 100 万、MANE 1 万、HGNC 3 万、Retraction Watch 1 万。下限用于拦截明显截断。合成记录也能达到下限，仍须核验采集来源和上游版本。
- **字节。** `manifest.json` 记录两份原始文件的字节数、SHA-256 和行数，绑定变化数及每个 `objects/<sha256>.parquet` 分片。每个分片至多 32,768 行、32 MiB。清单摘要为 `release_id`。用独立渠道得到的 `--expect` 校验版本。不同 Arrow 写入版本可能改变字节摘要。
- **来源。** 正式接收时带 `--require-full`、独立信任根和签名文件。仅对未签名候选做格式、分片和统计检查时，输出中没有 `sigstore`。目录内已有签名时必须核验，无法静默略过。
- **重放。** 同时传入 `--baseline` 和 `--current` 才会重读全部原始输入，逐行核对变化并比较两侧文件摘要。成功后 `replayed` 为真。只有清单和分片时无法独立核对所有未变化行。
- **连续性。** 两个公开版本的签名都正确也可能存在漏期。用 `--previous` 加上一期的目录，以及 `--previous-id` 加上可信的上一期摘要，检查日期递增、范围相同、四个来源的上期终点与本期起点完全相同。已签名包应在各自目录保留 `manifest.sigstore.json`，共用独立信任根。日期递增不保证每周都发布，仍需对照采集日历检查缺口。

~~~bash
bm --mode offline data observatory verify "$new" --require-full \
  --expect "$new_id" --trusted-root "$trusted_root" \
  --previous "$old" --previous-id "$old_id"
~~~

上例的 `old`、`new` 是两个已下载的签名包目录。若上期与本期不衔接，应先补齐缺失包，或用保留的两期原始文件重新比较。当前周度候选可以按审批进度分批发布。维护者和接收方都需留意采集基线与最近公开版本之间的差距。

## 4. 本地验收记录

| 检查 | 结果与测量范围 |
| --- | --- |
| 四源合成压力测试 | 每期生成 100 万条简化 VCV、1 万条 MANE、3 万条 HGNC 和 1 万条撤稿事件。两侧读入、源摘要、磁盘索引、归并、Parquet 写入和包校验共 **91.578 秒**，进程峰值常驻内存 **158.4 MiB**。检出 VCV 1,000 条变化、MANE 10 条变化、撤稿表两条单侧记录。3 个非空分片的计数全部符合预设。 |
| Rust 核心 | 100 万条合成单条件规则共享 10 万个观测量。改变 100 个观测量，重算 1,000 条规则，全扫比对一致。五次耗时统计与排除项见[基准说明](../zh/incremental.md)。 |
| 列式查询 | 用候选 wheel 从本地 BRAF 历史切片导出两行，完整重放后按 GRCh38 第 7 号染色体 140781691 位点查询，唯一命中 `VCV000598618.1`，审核星级为 1。另有 gnomAD 多等位基因切片回归。 |
| 包与入口 | 候选源码包和 wheel 通过 Twine 严格检查，仓库外空环境离线安装后通过依赖检查、两个入口的 MCP 初始化和历史回放。按周任务固定的 PyArrow 21.0.0 复核了样例。 |
| Bioconda 配方 | 用 conda-build 26.11.0 在隔离环境构建并测试 noarch 包。只将临时配方的源码地址指向同摘要的本地 sdist。构建器提示输出块计数不一致，核实实际只生成了预期的一个包，导入、离线检查及四个入口均通过。正式投递前仍需用线上源码地址验证。 |
| 测试 | 扩展环境下 Python 回归 **431 通过，7 跳过**，跳过项涉及 SpatialData、AnnData、R 可选包及 BioMCP 和网络命名空间条件。精简环境 409 通过，29 跳过，另缺少列式库、Rust 工具链路径等。Rust 测试 2 项通过。PyArrow 17.0.0 和 DuckDB 1.2.0 下 53 项专项测试通过。工作流经 actionlint 本地检查。 |

观测站基准在 Linux x86-64、Python 3.12、PyArrow 26.0.1 下单次运行，排除合成输入生成、网络和二次原始数据重放。简化 XML 远小于真实记录，不能据此估算整库下载量、生产运行时间或吞吐上限。复测命令如下。

~~~bash
python -m benchmarks.observatory --rows 1000000
cargo test --manifest-path rust/claim-engine/Cargo.toml --locked --offline
cargo build --manifest-path rust/claim-engine/Cargo.toml --release --locked --offline
rust/claim-engine/target/release/biomount-claim-engine --benchmark
python -m pytest -q -rs
~~~

完整验收还需要真实相邻两期的独立比对、周任务与发布任务的历史记录、透明日志收录凭据、两个渠道下载后的相同内容校验，以及外部渠道的实际受理结果。
