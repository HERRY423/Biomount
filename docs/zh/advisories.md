# 从公共证据变更找到本地研究结论

维护者可以先[比较两版本地 ClinVar 索引](../clinvar-delta.md)，对审阅通过的候选使用 [Sigstore 签名及离线验签](../public-signatures.md)。接收者可以在本地[生成核对草稿](contribution.md)。对于[登记的研究规则](claims.md)，公告只定位需复核的条件，实际求值使用接收者核验过的两份快照。

研究者先接收一份公开面板的变更公告，再在自己的机器上检查证据、结论和产物。公共任务只读取预先选定的公开标识。接收端无需向发布者提交关注列表、变异、引用或工作流。安装公告不会切换科学数据库版本，也不会执行发布者提供的脚本。

## 离线复现一次判读

在仓库根目录运行。示例使用仓库内的 ClinVar 历史修订和模拟研究，自动创建相互隔离的数据目录。需要 Python 3.9 或以上版本。

~~~bash
work=$(mktemp -d)
python examples/public-drift/demo.py --work "$work/case"
cat "$work/case/recipient/review/README.md"
cat "$work/case/recipient/review/findings.tsv"
~~~

公开侧从 [50 组历史 VCV 修订](../../benchmarks/results/recheck-vcv-pairs.json) 生成 `clinvar-replay`。接收端只保留 BRAF 的两行旧记录，独立冻结为含样本标记的模拟快照，记录实际读取的星级并登记依赖。示例对刚在本机生成的候选包使用独立进程返回的摘要。真实交接请按下文配置发布者信任。

| 本地证据 | 对照结果 | 对研究的影响 |
| --- | --- | --- |
| `VCV000587514` 的星级 | 星级不变，其他字段有变化 | 引用这行星级的 `control` 保持不变 |
| `VCV000598618.1` 的星级 | 对照 `.10`，从 1 星升到 2 星 | `review-stars` 和下游图注 `caption` 需复核，关联产物为 `figure.tsv` |
| 预先声明的 `low-review-support` | 该论点依赖较低的星级 | 最新证据对它的支持变弱，标记为 `WEAKENED` |

本例两行共有四处字段变化，只有一处触及已声明的研究依赖。验证脚本检查三个结论、两个步骤、一份产物及未改变的本地版本历史。`step-2` 和 `step-3` 是 `impact register` 为含样本数据的步骤分配的别名。登记时产生的别名会一直保留。

## 研究者接收公告

把候选目录和独立签名收据带到本地。允许的签名身份和公钥由接收者管理，详见[离线验签](../verified-handoff.md)。以下命令在接收者的 Biomount 数据目录中操作。请用实际路径替换示例路径。

~~~bash
export BIOMOUNT_MODE=offline
biomount advisory install incoming/clinvar --stream clinvar \
  --identity editor@example.org --allowed-signers /etc/biomount/allowed_signers \
  --receipt incoming/clinvar.receipt.json --audit-all private/batch-001
biomount advisory list
biomount audit advisories --stream clinvar --name study \
  --show-local-labels --out private/study-001
~~~

`--audit-all` 在导入后依次核对全部 `impact` 登记基线、依赖和阅读凭据。批量报告标出损坏的订阅，其余项目继续审计。若写报告失败，已验证的公共包仍保留，可用 `biomount audit advisories --stream clinvar --all --out private/retry` 重试。索引只记录公共包信息及信任方式。

- 签名安装也可附带 `--expect FEED_ID` 固定本次版本，或同时指定 `--timestamp` 和 `--tsa-ca` 校验签名时间戳。离线移交时也可单独使用事先从可信渠道获得的 `--expect FEED_ID`。从来件本身读出的摘要只能检查内部一致性。
- `--name` 始终使用登记时的原始基线。要检查研究采用新发布后的状态，请传入已更新的快照。`--project` 会使用接收端当前的本地数据库临时冻结，若有历史引用请使用对应的原始快照。
- 新报告写入新建的受限目录，含 `README.md`、`findings.tsv` 和 `audit.json`。默认将本地路径和标签替换为摘要。`--show-local-labels` 需要 `--out`，真实标签仅写入本地文件。即使省略标签，命中的公告 ID 也可能暴露研究兴趣，报告应始终保密。
- `--fail-on matches` 遇到已确认匹配返回 1，`review` 针对需复核项，`incomplete` 针对未覆盖字段、范围外记录和无法解析的依赖，`any` 包含全部情况。未触发条件返回 0。输入、信任或订阅验证失败返回 2。输出中的 `review`、`uncovered`、`unassessed_records` 和 `unresolved_dependencies` 应单独检查。

未登记的研究也能使用同一入口。

~~~bash
biomount audit ./snapshots/BASELINE --stream clinvar --dependencies dependencies.json \
  --read-set reads.json --out private/snapshot-001
biomount audit project.json --stream clinvar --fail-on any
biomount audit paper.md --stream clinvar --show-local-labels --out private/paper-001
biomount audit annotated.vcf.gz --stream clinvar --out private/vcf-001
~~~

草稿和注释 VCF 只生成标识级复核线索。草稿可含 `VCV000598618.1`、`PMID:1671712`、`HGNC:620`、`ENSG00000142192` 和 GA4GH VRS Allele ID。VCF 检查 ID 列与 INFO 中显式的 `VCV`、`VariationID`、`VRS_ID`，仅对声明 `##source=ClinVar` 的文件识别裸数字 ID。不会从样本基因型、无注释坐标、rsID 或自由文本推断研究结论。报告中的行号只在请求本地标签时显示。没有匹配不代表完成了全文或全基因组复核。

## 在文件系统里订阅

普通挂载在首次安装后列出 `resources/bio/drift/`。默认固定启动时的版本。用 `--live` 跟踪本机后续导入，建议订阅 `latest.json`。新增目录项可在重新列出资源或重新挂载后看到。限定项目、快照和工作区的挂载保持原有范围。

~~~bash
biomount --mode offline read bio://drift/index.json
biomount --mode offline read bio://drift/clinvar/latest.json
biomount mount ~/bio --mode offline --live --background
cat ~/bio/resources/bio/drift/clinvar/latest.json
~~~

同一周的 `bio://drift/clinvar/2026-W50.json` 指向当周最后导入的公告。`bio://drift/clinvar/<feed_id>.json` 永久定位一份已安装的包。审计可以传 `--revision 2026-W50` 或完整摘要。MCP 的 `notifications/resources/updated` 只携带发生变化的公共 URI。订阅监听本地索引，无需轮询外部数据库。文件传入、信任验证和导入由本地操作员或其已有的定时任务负责。

## 公共维护者构建和审阅

[每周工作流](../../.github/workflows/hybrid-discovery.yml) 包含两条独立任务。ClinVar 任务从固定的 50 组记录中选用具有明确 GRCh38 等位基因位置的 44 条，涉及 37 个面板基因。其余六条缺少 VCF 位置，保留在历史演练中。公共任务核对 VariationID、AlleleID、参考组装、坐标和等位基因，并复查分类、星级、提交者数及日期。抓取失败、身份错位和独立复核不一致会中止该批构建。另一条 [APP 任务](../../examples/hybrid-discovery/README.md) 复查固定的 ClinVar、Ensembl MANE、gnomAD 和 PubMed 输入。HGNC 在该例使用固定镜像。

~~~bash
work=$(mktemp -d)
python examples/public-drift/monitor.py fetch --out "$work/public-xml"
python examples/public-drift/monitor.py build --inputs "$work/public-xml" \
  --observed "$(date -u +%F)" --work "$work/compare" --out "$work/clinvar"
biomount advisory verify "$work/clinvar"
~~~

仅 `fetch` 需要网络。可用 `--replay` 代替 `--inputs DIR` 离线重放历史面板，流名为 `clinvar-replay`。工作流通过 Linux 网络命名空间隔离比较阶段。公开数据的历史对照点按 VCV 分别选定，发布者须核对观察日期和原始版本。每期都与固定参照比较，变化数不能当成一周内新增的事件数。面板覆盖有限，不能估算全库改判率。

已有两份公开参考快照时可以直接生成候选包。`--source` 可重复选择 `clinvar`、`hgnc`、`mane`、`gnomad` 或 `literature`。省略时选用全部支持的字段。

~~~bash
biomount advisory build --baseline "$baseline" --current "$current" --stream clinvar \
  --public --source clinvar --observed 2026-12-12 --out candidate
biomount advisory verify candidate
biomount attest sign candidate --expect "$reviewed_feed_id" --identity editor@example.org \
  --key /secure/publisher-key --out clinvar.receipt.json
~~~

`--public` 明确声明两份输入均来自可公开的参考面板。构建器拒绝带样本或脱敏标志、私有策略、结论、RNA 研究或空间研究的快照。仅将核准的标识和字段投影到 `feed.json`，不附带原始记录、项目路径、自由文本、URL 和本地判定阈值。自定义发布标签使用摘要。标识或其组合本身也可能敏感，请勿在私有研究目录上运行公共构建。工作流只上传待审候选，发布者应独立审阅数据来源、覆盖范围、分发许可和摘要，签名密钥留在工作流之外。

## 匹配规则与证据边界

`biomount.drift-feed.v1` 是只含 `feed.json` 的内容寻址包。`advisories[]` 沿用 OSV 的 `id`、`modified`、`affected.package`、`versions` 和 `ranges.events` 结构。自定义的 `Biomount` 生态在 `database_specific.format` 声明 `biomount.advisory.v1`，并提供轴、规则、方向、版本、前后值和证据级 `severity`。该字段与 CVSS 无关。`coverage` 保存未变观察值的摘要或无法比较的空值。验证器会重建公告、范围、方向和标识，拒绝重复或矛盾的观察、额外文件、篡改的摘要和无效签名。单包上限为 64 MiB。

| 来源 | 何时关联 | 保护条件 |
| --- | --- | --- |
| ClinVar | 相同 VariationID 对应的 VCV、参考组装和字段 | 先定位本地行，再连接引用指针。只有完整成员证据才允许发布撤回或合并事件 |
| HGNC、MANE | HGNC 或去版本的 Ensembl 基因标识 | 遇到别名相互矛盾转人工。区分转录本替换和同转录本版本更新 |
| gnomAD | VRS Allele、组装、数据集与分层均相同 | AC、AN 和质量上下文变化影响判读。`value_only` 仅关注 AF 数值，阈值由本地项目提供 |
| 文献 | 数字 PMID 的撤稿标志 | 撤稿标为 `RETRACTED`，缺失文献不能推断为撤稿 |

`introduced` 包含旧版本，`limit` 排除新版本。只有同一 VCV 的数字修订号可作区间比较，且本地原值必须一致。导入 ClinVar 表可附带 `VCV` 列，例如 `VCV000598618.1`，与 VariationID 不一致或同一 ID 混入多个版本会被拒绝。其他来源按精确来源指纹核对，不能对标签作字符串排序。新版本和新值都一致时计入 `already_current`。证据不足、版本不明或同版本数值矛盾时请求复核。

同一流以固定观察集合及来源摘要为基准。导入在文件锁内原子更新索引，重复导入同一头部不会再次触发订阅。较早日期、同日不同包及更换基准均会被拒绝。新的基准使用新的流名。单个签名不能证明各期都已收到，应通过独立渠道检查最新摘要及观察日期。

按字段升降给出的 `STRENGTHENED`、`WEAKENED` 仅表示公开尺度的方向。`CONFLICT` 表示分类进入冲突。横向变化使用 `REVIEW`。声明了 `supports` 的项目结论会按自己的方向重新判定。通过 `ReadSet` 验证完整引用后，系统按 `depends` 和 `after` 连接步骤与产物，保留 `material_only`、`value_only` 和分层约束。公告只生成复核清单。正式重算前须在本地导入对应发布并执行 [impact sync](impact.md) 或 [recheck](recheck.md)。
