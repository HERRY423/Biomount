# 用同一张图复核多条研究条件

[示例规则](../examples/pillars/rules.json)围绕一条历史记录提出四个问题。两版 ClinVar 分类均为 VUS，审核星级由 1 变成 2。

| 条件 | 基线 | 当前 | 复核状态 |
| --- | --- | --- | --- |
| 星级小于 2 且分类为 VUS | 真 | 假 | `now_false` |
| 分类仍为 VUS | 真 | 真 | `still_holds` |
| 星级不小于 2 | 假 | 真 | `baseline_false` |
| 分类为 VUS 或有 PP3 证据 | 真 | 真 | `undetermined`，PP3 仍缺失 |

第四行解释了为何输出分两层。强 Kleene 逻辑允许一条真分支确定析取为真，也允许一条假分支确定合取为假。任何可达前提缺证，整条断言仍不能通过完整性检查。未知取反仍为未知。缺失、未检验、不可比均不补零。

## 复跑、迁移与反例

在仓库根目录使用安装了当前代码的 Python，或用 `python -m biomount.brief_cli` 代替 `bm`。下面为 Bash 示例。

~~~bash
work=$(mktemp -d)
python examples/public-drift/claims.py --work "$work/case"
pair=(--baseline "$work"/case/frozen/[0-9a-f]* --current "$work"/case/drift/snapshots/[0-9a-f]*)
bm claim v3 migrate "$work/case/rules.json" --out "$work/migrated.json"
bm claim "${pair[@]}" --rules examples/pillars/rules.json --out "$work/result"
bm claim "${pair[@]}" --rules examples/pillars/rules.json --verify "$work/result"
bm report build "$work/result" --out "$work/graph.html" "${pair[@]}" --rules examples/pillars/rules.json
~~~

正式复核还应从可信记录取得 `evaluation_id` 并传入 `--expect`。既有对照工作区可用 `--workspace DIR` 代替快照对。每次重算比较全部文件。输入摘要、软件版本或文件集合变化均会阻止通过验证。默认成功返回 0，`--fail-on any` 遇到除 `still_holds` 外任一结果返回 1，验证错误返回 2。

`bm claim` 识别 v2 与 v3，`bm claim v3` 只接受 v3。迁移器为相同谓词生成共享节点，合并合取中的重复前提。旧平台的 v2 评估格式、已有工作流和已登记订阅不自动升级。保留旧规则、原版本实现和原始回执，用于回放历史证据。

## 规则语法

根对象固定为 `{"format":"biomount.claim.v3","nodes":{…},"claims":[{"id":"review","root":"gate"}]}`。节点可以是一个完整的观察谓词，或 `{"all":["a","b"]}`、`{"any":["a","b"]}`、`{"not":"a"}`。标识符以字母或数字开头，长度至多 96。引用必须存在，拒绝环、不可达节点、重复键、空分支及额外字段。单文件最多 4 MiB、4,096 个节点、4,096 条结论、16,384 条边、64 层、展开后 250,000 个根与叶的关联。没有可执行表达式。

每个共享叶在图内只求值一次，两侧都从快照测量。节点顺序由根和子引用的声明顺序确定。`proof_tree` 保留共享图，`witness` 给出各侧足以解释结果的分支。若有多个充分分支，采用声明顺序中的第一个，未做全局最小化。`unresolved` 独立列出所有缺口。每个完整根会引用全部叶，包括未用于简短解释的分支。没有完整证据的根不会进入任何一侧的引用集合。

### 可用字段

- 沿用 [v2](claims.md) 的 ClinVar、分层 AF、RNA 差异和受限模板。未校准的 PP3、无病例对照的 PS4 及原 `gnomad.popmax` 保持未决。
- `gnomad.an` 和 `gnomad.ac` 支持非负整数比较，额外保留 AF 和频率上下文回执。`gnomad.faf95_popmax` 只读 exome 或 genome 的原始 FAF95 列。缺少数值、亚群名称不同、过滤信息缺失或未通过过滤时未决。不能用总 AF 推算 FAF95。
- `constraint.LOEUF`、`constraint.pLI`、`constraint.mis_z` 按原始字段比较。`gene.symbol`、`mane.select`、`vep.consequence` 使用文本等值或不等值，MANE 要求唯一 Select 行并比较带版本的 Ensembl 转录本。`vep.sift`、`vep.polyphen`、`vep.hgvsc`、`vep.hgvsp`、`vep.transcript_version` 额外要求 `transcript` 指定稳定 ENST。仅使用两侧比较恰好能定位的字段，缺少比较项时未决。
- `literature.retraction` 需要十进制字符串 `pmid`、布尔目标、`paper/…/record.json` 或 `literature/…/network.json`。核实的是存档时的撤稿标记，不能据此推断论文支持某结论。
- 九张表共用工作流的 `record, field, row, predicate`。按生物学键核对，检查行唯一性、完整检验族、适用的 BH 调整和上下文。差异表、GSEA、富集、敏感性、交互、交互 GSEA 以及空间表达、分区表达、配准使用各自的键。对不具备可比上下文的表保持未决。表结构或数学验算损坏会中止本次求值。

以下为三个独立叶节点示范，复用时要提供相应实验、引擎和样本层。不得把置换检验的 `delta_log2_cpm` 表述为 DESeq2 的 `log2fc`。

~~~json
{
  "effect": {"field":"rna.differential.log2fc","record":"transcriptome/study/record.json","engine":"DESeq2","cell_type":"Alpha","feature_id":"f01","transform":"abs","op":">=","value":1.5},
  "enough": {"field":"gnomad.an","record":"variant/GRCh38/11-5227002-T-A/annotation.json","stratum":"exome","op":">=","value":10000},
  "adjusted": {"field":"rna.differential","record":"transcriptome/study/record.json","row":{"cell_type":"Alpha","feature_id":"f01"},"predicate":{"column":"q_value","op":"le","value":0.05}}
}
~~~

## 与现有证据衔接

公开快照中的方向性项目断言沿同一个漂移项进入 `project_effects`。例如星级上升会削弱“支持低星”的方向性判断，但仍可能满足“小于 3 星”。记录方向与重算阈值各自保留，不根据方向猜测阈值。工作流可通过 `baseline.reads.json` 复用已完整引用的单字段断言。多字段时应明确选择依赖，不能把整图当成一个字段。

`claims.json` 绑定两侧快照、漂移和软件摘要，另绑定两份回执和 [依赖清单](claim-index.md)。私有图将根与节点改为序号，移除选择器细节和实际数值，依赖键为 `sha256:` 加记录路径 UTF-8 字节的 SHA-256。摘要和布尔结果仍可能泄露研究范围，请只在授权环境中保存。浏览器仅接受公开图。机器确认包括能被证据反驳的条件，`human_endorsed` 始终为假。

## Supported consumers

Use `bm claim compile --v3` for a flat rule or write a nested
`any(...)`, `all(...)` or `not(...)` expression. Graphs retain their logic
when rendered in [strict reports](report-compiler-v2.md), reviewed in the
[offline browser](report-browser.md), registered for impact, checked against
a signed cache or used in a blind review. For each blind case, observations
follow first visit order of unique predicates under its root. Operator
structure is disclosed. Outcomes, pass flags and witnesses stay private.

Advisory and observatory triage inspect every reachable dependency. They
cannot infer truth from overlap. The optional badge supports the original
public field allowlist and anonymous operator references. Counterexample
drafts record changed predicates, including false-to-true changes under
negation. A draft confers no endorsement. The frozen fragility tool remains
limited to flat inputs.
