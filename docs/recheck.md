# 证据漂移复核

已冻结的项目可以用新的本地数据重新取证。每项结果引用基线 A 和对照 B 的记录、SHA-256 及可确认的数据版本。实质条数按证据项统计，同一个 VariationID 的分类变动和审核星级变动各占一项。

## 准备 ClinVar 发布

在维护机上取得公开的 ClinVar variant_summary 文件及其来源地址。使用完整发布时，在导入后冻结基线。安装程序按实际表头读入 GRCh37、GRCh38 的独立记录，保留原始分类、坐标、审核状态、日期、提交者数和多重位置。审核星级使用随包发布的版本化映射。已有计数数据库可以继续使用。

~~~bash
biomount data install clinvar-variants --input "$OLD_TSV" --source-url "$OLD_URL" \
  --release "$OLD_RELEASE" --sha256 "$OLD_SHA256" --complete-release
biomount --mode offline freeze --project panel.json --store frozen

biomount data install clinvar-variants --input "$NEW_TSV" --source-url "$NEW_URL" \
  --release "$NEW_RELEASE" --sha256 "$NEW_SHA256" --complete-release
biomount data verify clinvar-variants
biomount recheck "frozen/$BASELINE" --against current --use "clinvar=$NEW_RELEASE" --out drift
~~~

使用面板提取文件时省略 `--complete-release`。该选项声明输入覆盖该次发布的所有 VariationID，索引和快照均记录该声明及压缩的全发布 ID 清单。只有当前完整发布中确实缺少旧 ID，才会产生 `WITHDRAWN_OR_MERGED`。一个基因的多重注释或局部切片中的空结果都会保留其覆盖范围。旧版 `clinvar-counts.v1` 的三个精确分类可以还原共同 ID 的分类变化，缺失的星级和缺乏依据的撤回记为 `NOT_COMPARABLE`。

`--use` 仅影响本次冻结。`clinvar=TAG` 选择同一标签下已安装的计数和变异级索引，也支持显式指定 `clinvar-variants=TAG`。用维护机安装发布时，保留实际发布地址和输入摘要。对已有快照的复核完全从快照读取。

使用 `clinvar-variants` 计算基因计数时，局部选集的 `components.clinvar_counts` 标记为 `partial`，范围为 `selection`。此时零只表示该选集内观察到零条。两版都是完整发布，或局部选集的非空 VariationID 集合完全相同时，才在对应范围内比较计数。选集丢失成员、范围改变或两侧局部选集都为空时，计数依赖进入 `review`。

## 比较和阅读报告

需要从队列定位前后两版的具体观测，或登记可用于工作流的引用时，请使用[双版本证据工作区](evidence-workspace.md)。下列 `recheck` 命令产生独立的比较报告。

~~~bash
biomount recheck "frozen/$BASELINE" --against "frozen/$CURRENT" --out drift
biomount verify "drift/snapshots/$CURRENT"
biomount read --snapshot "frozen/$BASELINE" gene/HBB/record.json
~~~

`--against current` 在所有模式下都使用离线冻结。一次批量运行固定本地数据集选择，同一项目只冻结一次，同一隐私范围内的重叠实体复用已冻结的记录。已有 Layer 0 快照不参与本次重新取证。脱敏项目缺少重建输入时，可提供第二个已冻结快照进行覆盖复核。

| 输出 | 内容 |
| --- | --- |
| `drift.json` | 全部证据项、状态分布、无法对齐的记录、规则摘要及适用的结论影响 |
| `DRIFT.md` | 各数据源的版本变化，按实体列出的实质变化与无法比较项，以及有声明的结论 |
| `snapshots/<B_ID>/` | 用 `--against current` 生成的独立快照，可再次验证与离线比较 |
| `reports/<摘要>/` | 对应该 drift_id 的不可变报告副本 |
| `receipts/` | 运行时间与 drift_id |

基因优先按 HGNC ID 对齐，其次使用稳定 Ensembl ID。等位基因在同一组装内优先按 VRS 对齐，其次使用已核对参考序列的规范化坐标。蛋白质在同一 accession 下比较序列字符的摘要。共享参考 accession 的 refget 摘要冲突时，命令返回 2。MANE Select 更换稳定转录本和 HGNC 改名属于身份变化，仅转录本版本号改变属于背景变化。

ClinVar 的冲突分类单独处理。P → LP 和 VUS → LP 分别沿致病性轴下降和上升。P/LP 等复合分类保留范围，重叠范围之间的变化不赋予升降方向。已选的 Inciteful 网络或独立的 PubMed 本地发布出现已知撤稿标记从 false 变为 true 时，报告 `CONTRADICTED`。单篇论文在项目的 `papers` 中按 PMID 选择，用 `biomount data install pubmed-records --input PubmedArticleSet.xml --release TAG --source-url URL` 安装独立发布。识别原论文的 `Retracted Publication` 和 `RetractionIn`，同时区分撤稿通知本身的 `RetractionOf`。同一 gnomAD 数据集和组装内，频率按外显子组、基因组或联合统计分别比较。完整区域内确认未收录的等位基因用 `absent` 表示，覆盖不足的切片产生 `NOT_COMPARABLE`。

样本衍生项目的报告继承 `contains_sample_data`。实体用编号，记录用 `sha256:<摘要>` 引用。将该引用传给 `biomount read --snapshot <目录>` 即可在本地定位原文。变异级记录支持通过报告中的 JSON Pointer 找到具体行。旧快照的指针指向所列 `source_sha256` 对应的归档提取文件。含有样本输入的对照快照仍需按原项目的访问权限保存。

### 工作流如何选择证据

未指定指针时，`field` 依赖整个记录中匹配该字段和分层的证据。指定 `pointer` 或引用带指针的读集时，规划器按基线行和字段选择唯一观测。例如 `/clinvar_variants/rows/0/stars` 对应 `clinvar.review_status`，该行重排后按匹配的当前行提取。转录本和文献也使用各自的行引用。行丢失、无法唯一匹配或列不符时要求复核。

`gnomad.af` 依赖默认同时检查同一分层的 `gnomad.af.context`。AC、AN、过滤标记、已记录的 FAF95 及人群、纯合子数、可调用性依据或适用规则改变时，即使 AF 不变或设置了 `material_only` 也要重算。缺少必要计数、过滤信息或适用基因时要求复核。对于已声明阈值的可比公开记录，`threshold_evaluations` 分别列出旧数据按旧规则、新数据按旧规则和新数据按新规则的结果。`thresholds_crossed` 保留按基线规则回看变化的含义。

只展示频率数值的步骤可显式使用 `{"record":"…","field":"gnomad.af","stratum":"exome","value_only":true}`。此选项与 `material_only: true` 互斥。数据集、组装、等位基因或分层无法对齐时仍须复核。

读集、工作流计划和提取结果继承 `contains_sample_data`，敏感记录用摘要定位。摘要和用户定义的步骤名、声明名、指针无法保证匿名。读集、依赖文件、日志和工作流输出目录均应保留在原项目的访问控制范围内。

更新比较规则后，旧工作区仍可用 `workspace verify` 检查完整性。若 `--replay` 报规则不同，请用原两份快照执行 `biomount workspace build --baseline "$BASELINE" --current "$CURRENT" --out review-new`，再生成新计划。对缺少敏感标记的旧样本读集，在新文件中重新执行 `evidence read` 和 `evidence cite`。

## 项目规则与结论

在基线项目 JSON 中加入下列字段即可声明规则。数字频率阈值按大于或等于计算，`below` 按严格小于计算，`absent_or_below` 也接受完整覆盖下的缺失。基因设置覆盖 `default` 同名条目，`null` 关闭对应判据。LOEUF 使用阈值两侧的变化。缺少阈值时，频率和约束数值变化只作背景。

~~~json
{
  "frequency_thresholds": {
    "default": {"BA1": 0.05, "BS1": null, "PM2": "absent_or_below:0.0001"},
    "MYH7": {"BS1": 0.001}
  },
  "constraint_thresholds": {"default": {"LOEUF": 0.35}},
  "drift_rules": {"clinvar.review.stars": {"material_when": "never"}},
  "claims": [{
    "id": "c1", "text": "此证据支持项目中声明的致病性结论",
    "evidence": ["variant/GRCh38/11-5227002-T-A/clinvar.json"],
    "axis": "pathogenicity", "supports": "up"
  }]
}
~~~

示例数值用于演示项目配置。规则支持 `always` 和 `never` 调整已观察变化的实质性。`--material-gene-counts` 将项目中指定基因的可比计数变化列为实质变化。结论按基线声明的证据路径和轴关联，`clinvar.json` 指同目录归档记录内的 ClinVar 部分。只有能给出 up 或 down 方向的已观察变化才产生 `STRENGTHENED` 或 `WEAKENED`。规则及其覆盖内容计入 drift_id。

`summary.coverage` 按证据项统计 `lost`（新增缺失）、`gained`（新增覆盖）与 `missing_both`（两版都缺失）。两版都缺失仍属 `NOT_COMPARABLE`，会阻止依赖该字段的步骤自动复用，但不计入本次实质项。工作区的 `diff/not_comparable.tsv` 保留全部不可比项，`diff/coverage_lost.tsv` 单列确认丢失的覆盖。

## 批量运行与退出码

~~~bash
biomount recheck --store frozen --against current --out weekly --only-material
biomount recheck "frozen/$BASELINE" --against current --out drift --fail-on changed,contradicted,identity,withdrawn,coverage_lost
~~~

批量结果按基线 ID 分目录保存。`--only-material` 让 `summary.json` 只列含实质项的基线，每个基线的 `drift.json` 仍包含完整比较。每周更新完本地发布后可在调度器中执行第一条命令，确保使用相同的 `BIOMOUNT_DATA_DIR`。

| 退出码 | 含义 |
| --- | --- |
| 0 | 无命中的实质项 |
| 1 | 有实质项命中筛选条件，完整报告已落盘 |
| 2 | 输入、快照或参考序列校验失败 |
| 75 | 取证仍在等待，可重试 |
| 77 | 出口策略阻止了本次操作 |

`--fail-on` 只筛选退出状态。可指定完整状态名，`identity` 和 `withdrawn` 分别代表 `IDENTITY_CHANGED` 和 `WITHDRAWN_OR_MERGED`。加入 `coverage_lost` 可在新丢失覆盖时单独报警。

例如，在已配置本地发布的 Linux 机器上，每周一凌晨四点半复查一次，可使用下列 crontab 条目。路径由部署者填写。

~~~cron
30 4 * * 1 /opt/biomount/bin/biomount --mode offline recheck --store /srv/biomount/frozen --against current --out /srv/biomount/weekly --only-material
~~~
