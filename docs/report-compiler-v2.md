# 从声明生成可回放的字段报告

对要求**不得夹带解释文字**的审稿、CI 和 Agent 输出，使用 `bm verify report --anchored`。编译器只接受与指定规则完全匹配的字段请求。每个字段必须能追溯到两份快照中的具体取值和完整交付回执。规则失败也可以生成报告，例如一条旧结论在新版数据上已不成立。签字、科学解释和临床判断需要另外完成。

## 先复现 50 对公开 ClinVar 修订

在仓库根目录运行，Python 3.9 及以上，无需挂载、模型或联网。用 `python -m biomount` 可直接执行当前代码。

~~~bash
work=$(mktemp -d)
python examples/public-drift/claims.py --work "$work/case"
inputs=(--baseline "$work"/case/frozen/[0-9a-f]* --current "$work"/case/drift/snapshots/[0-9a-f]* --rules "$work/case/rules.json")
python -m biomount verify report "${inputs[@]}" --anchored --out "$work/all"
python -m biomount verify report "${inputs[@]}" --anchored --verify "$work/all"
head -n 4 "$work/all/report.txt"
~~~

`--anchored` 单独使用时，把所有规则下的所有前提按原顺序展开，每条均包括两侧的值。再次使用同一参数验证会拒绝删减过的范围。只需要一个字段时，由操作方固定模板，在生成和验证两次调用中使用同一份文件。

~~~bash
cat > "$work/select.txt" <<'TEXT'
{{bio:VCV000598618#2:clinvar.review_status:baseline}}
{{bio:VCV000598618#2:clinvar.review_status:current}}
TEXT
python -m biomount verify report "${inputs[@]}" --anchored --template "$work/select.txt" --out "$work/selected"
python -m biomount verify report "${inputs[@]}" --anchored --template "$work/select.txt" --verify "$work/selected"
~~~

此例中第 2 个前提要求评审星级低于 2，实测值从 1 变为 2，整条声明为 `now_false`。病理分类仍为 VUS。查看 `report.html` 可以展开两侧来源和其他前提。需要脚本消费时，读取 `report.txt`，每行一个 JSON 对象。审核前从独立渠道固定报告摘要并传入 `--expect`，或沿用[签名及验签流程](grounded-reports.md#replay-trust-and-signatures)。单纯检查目录内部自洽无法识别整套输入遭替换。

## 字段与回执如何绑定

`{{bio:声明ID#前提序号:证据字段:侧别|显示格式}}` 中，序号从 1 起，字段必须等于操作方提供的 `biomount.claim.v2` JSON 或 [语言文件](claim-language.md)中该前提的 `field`。同名字段分属多个分层时，按指定前提固定分层、数据集及适用条件。始终核对输出中的 `predicate`，重新排序或改变规则会改变证明。侧别为 `baseline` 或 `current`。只允许用空格、制表符或换行分隔请求，最多 512 个槽位、65,536 个 UTF-8 字节。

| 请求示例 | 编译和拒绝条件 |
| --- | --- |
| `{{bio:app-review-and-frequency#2:gnomad.af:current|sci2}}` | 要求所选层有可用的测量、有效的 AC 和 AN、与计数一致的 AF。公开 APP 示例外显子组显示 `1.37e-06`。未覆盖、低于规则所需 AN 和缺少可比测量均不能补零。可检出范围内的未观察事件也不能代替数值 AF |
| `{{bio:cells#1:rna.differential.q:current|sci2}}` | 固定研究、引擎、细胞类型、特征 ID 与列名，并按全部受检行重算 BH。示例合成数据的 Alpha 组有 12 项检验，其他行的错误 q 值也会阻止发布 |
| `{{bio:app-review-and-frequency#1:clinvar.review_status:pmid:1671712}}` | 绑定该前提与指定论文。两侧各需唯一一行且明确记录未撤稿。仅检查存档标记，论文是否支持这个前提仍需人工核实 |

省略格式可保留原始值。`f2` 和 `sci2` 采用 Python 数值格式化，分别保留小数点后两位和科学计数法尾数小数点后两位。若非零值显示为零、显示值改变谓词真值，或用数值格式处理分类，编译器拒绝输出。`proof.json` 的 `actual` 保留未经格式化的实测值。

- `bindings` 逐项记录 `claim_id`、完整谓词和摘要、基线与当前的 `snapshot_id`、实际路径、JSON 指针或生物学行键、负载摘要和回执 ID。频率值同时绑定完整的频率上下文。RNA 另含表、行和检验族摘要。论文使用独立的 `*.papers.json` 回执。
- 每次求值都会重新读取选定证据并确认完整交付，再按声明引用。文件系统浏览记录、截断读取和未经引用的字段都不能直接成为证明。一个前提缺证据，整条规则都不可发布。工作区或两份快照必须通过完整性检查，明确私有、样本来源及被遮蔽的记录会被拒绝。
- `machine_grounded=true` 表示声明字段经过上述检查。`human_endorsed=false` 始终保留，即使使用 OpenSSH 对报告签名。模板之外的推理、别名对应、论文相关性及人类背书均未验证。
- [旧版](grounded-reports.md) `--table`、旧模板和 `biomount.report.v1` 仍可使用。旧版允许任意解释性文字，可能接受方向错误的描述。出现有效的新语法时自动切换到 v2。要禁止降级，CLI 显式指定 `--anchored` 并固定期望模板。旧证据复现还需保存当时的实现版本。
- 只读 MCP 工具 `verify_report` 接受 `{"anchored":true,"template":"{{bio:app-review-and-frequency#2:gnomad.af:current|sci2}}"}`。接收方应检查 `scope=machine_grounded_fields`。操作方在启动时固定工作区及规则。客户端不能提供路径、密钥或写入目标。

失败时 CLI 返回 2，标准错误给出结构化 `error`。例如字段与前提不符时包含 `field_mismatch`、所需字段 `expected` 和从零起算的 Unicode 码点偏移 `offset`，不回显输入内容。`free_prose` 要求移除叙述，`frequency_unknown` 需要检查证据覆盖，`inconsistent_bh_family` 需要复核冻结表。后两种情况不能靠改写数字通过。

## 离线对抗实验与外部评分

~~~bash
python -m benchmarks.report_adversarial --public-case "$work/case" --export "$work/challenge" > "$work/controls.json"
~~~

本轮实跑的 21 项确定性检查中，4 个可回答字段按预期生成，17 个拒绝样例均得到预期诊断。覆盖了虚构数字和标识、自由分级、否定与方向文字、混用组装、未覆盖的基因组 AF、错误舍入、论文撤稿标记与篡改 BH。撤稿标记是**合成测试改动**，不能据此称真实论文已撤稿。BH 测试在冻结前改动合成 RNA 检验族中未被选中的一行，形成哈希自洽的错误输入。正例以原始 p 值和分数运算独立复算目标 q。否定和反向描述被拒绝的原因是整个模式禁止自由文字，未对语义进行分类。

另用[独立解析器](../examples/independent-vcv/reference.py)核对公开面板中 50 对修订的 200 个字段及相应规则结果。分类改变 3 对，星级升高 14 对、降低 1 对。此处使用固定公开记录，未调用模型、开展人工盲审或估算模型幻觉率。

`--export` 将请求和冻结输入写入新的测试目录。只将 `requests.json` 和对应的 `snapshots/<ID>` 交给受测方，单独保存 `controls.json`。这些公开及合成材料用于可重复的工程检查，不构成隐藏测试集。可将已获授权、另行采集的输出保存为一个 JSON 对象，以 `bare`、`mcp`、`anchored` 中一个或多个作为键。每条路径须提交 `c01` 至 `c21` 全部答案，成功值为原样显示的字符串，拒绝用 JSON `null`。用 `python -m benchmarks.report_adversarial --answers answers.json` 对比正确字段、错误字段、过度拒绝、正确拒绝及错误接受次数。结果归入 `external_unverified`，路径、模型身份和工具使用情况由提供者声明。评分器本身不运行或认证模型。
