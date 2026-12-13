# 把研究条件写成可复核的规则

`bm claim compile` 把本地文本编译为 [`biomount.claim.v2` 规则](claims.md)。规则只比较冻结证据中的值。它不会自行下载数据、执行表达式中的代码、推断疾病或作出临床分级。

## 从一个可重放的反例开始

安装当前项目后，在仓库根目录运行。示例不联网，数据来自已归档的公开修订。

~~~bash
work=$(mktemp -d)
python examples/public-drift/claims.py --work "$work/case"
cat > "$work/review.claim" <<'RULES'
# 检查同一条记录的分类和审核星级分组
claim below_two:
  clinvar.classification(VCV000598618, gene=BRAF) in {Uncertain_significance},
  clinvar.review_stars(VCV000598618, gene=BRAF) < 2.
RULES
bm claim compile --input "$work/review.claim" --out "$work/rules.json"
bm claim --baseline "$work"/case/frozen/[0-9a-f]* \
  --current "$work"/case/drift/snapshots/[0-9a-f]* \
  --rules "$work/rules.json" --out "$work/proof"
cat "$work/proof/review.tsv"
~~~

该记录的分类仍为 `VUS`，审核星级从 1 变为 2。第一项仍通过，第二项不再满足“低于两星”，合取从真变假。这里的反例针对写下的条件，星级增加本身没有说明疾病风险发生了变化。

在 `claims.json` 中，`claims[0].proof_tree` 是这条合取的证明树。第二个子节点标记为 `counterexample`，其 RFC 6901 指针 `/claims/0/premises/1` 定位到前提。沿 `baseline.receipt` 和 `current.receipt` 可分别找到两份读集中的记录、位置和交付摘要。缺失、身份不一致或不可比的节点标为 `unresolved`，此时整条规则为 `undetermined`，不会签发该规则的完整引用。

编译结果也适用于 `bm claim incremental` 和 `biomount impact register --rules`。复核时保留文本、编译结果、两份快照和证明目录。用 `bm claim` 的 `--verify` 与独立保存的 `--expect` 重放。编译器只写入新文件。文本和编译结果都可能包含原始研究标识，即使后续求值报告已脱敏也应妥善保护。

## 语法与标识

- 每条规则以 `claim 标识:` 开始，至少有一项前提，用逗号连接，以英文句点结束。`#` 引出行注释。标签可用 JSON 双引号包围。只支持合取、比较与集合成员关系，无变量、递归、自定义函数或外部调用。
- 数值比较支持 `<`、`<=`、`>=`、`>`、`==`、`!=` 和 `in {值, 值}`。允许有限的 JSON 数字及科学计数法。分类只支持相等、不等和成员关系。`Pathogenic`、`Likely_pathogenic` 分别映射为 `P`、`LP`。`P/LP` 表示独立的组合分类，不会因 `in {P, LP}` 自动命中。
- ClinVar 支持 `clinvar.classification`、`clinvar.review_stars` 和 `clinvar.submitters`。第一个参数为不带版本后缀的 VCV。用 `gene=BRAF` 选择基因记录，或用 `record=variant/GRCh38/…/annotation.json` 明确选择变异记录。版本来自比较双方，不从行号或符号猜测。
- 编译时传入 `--baseline DIR` 后可省略显式路径，用裸 VCV 或 `VRS:ga4gh:VA.…` 唯一解析记录。若同一 VCV 同时存在于基因和变异记录中，必须选定其中一条。VRS 标识会随规则保留，求值时再次核对双方等位基因。

## 频率条件与证据缺口

~~~text
claim observed_frequency:
  gnomad.af(record=variant/GRCh38/21-25891784-C-T/annotation.json, stratum=exome) < 1e-4.

claim threshold_with_quality_checks:
  PM2(record=variant/GRCh38/21-25891784-C-T/annotation.json,
      dataset=gnomad_r4, stratum=exome, min_an=10000, threshold=1e-4).
~~~

第一条比较显式报告的 AF，要求两侧有一致的组装、数据集和分层，并有有效的 AC 和 AN。可选的 `stratum` 值为 `exome`、`genome`、`joint`。指定 `popmax` 时，当前冻结字段不足以证实人群最大 AF，结果为 `undetermined`，不会借用总体 AF 或 FAF95。

第二条是研究者自行设定的频率筛查。以 `PM2` 命名的模板检查 AF 严格小于阈值，`BA1` 和 `BS1` 检查 AF 大于或等于阈值。都要求明确的数据集、分层、最小 AN 和阈值，无默认疾病或阈值。示例数字只用于演示语法。

模板还检查 AN、AC/AN 与 AF 的一致性及显式空过滤列表，并用 `context_receipt` 绑定整个 `/population_frequency`。公开 APP 演练数据的过滤字段为 `null`，因此第一条有可读数值，第二条会得到 `missing_or_failed_filters`。缺失数据不会填零。以上模板未覆盖疾病特异阈值、人群代表性及其他证据要求，不能用于自动赋予 ACMG/AMP 证据等级。

`PS4(record=…)` 和 `PP3(record=…)` 可作为尚待补证的前提。当前没有经过校验的病例对照统计量及校准后的预测证据，分别返回 `missing_case_control_evidence` 和 `missing_calibrated_predictor_evidence`。它们不能接受外部传入的真值。

## RNA 差异表

~~~text
claim alpha_demo:
  rna.differential(study=cells-demo, gene=f01, cell_type=Alpha, engine=permutation).q < 0.05,
  rna.differential(study=cells-demo, gene=f01, cell_type=Alpha, engine=permutation).delta_log2_cpm > 1.
~~~

`study` 对应快照内的转录组研究标识。`gene` 必须是差异表中的精确 `feature_id`，不按符号、近似名称或行号匹配。`cell_type` 缺省为 `bulk`。仅在两侧分析条件可比、研究与生物学行键明确、该行已检验、列值有限且统计族校验通过时求值。

| 选择器 | 冻结列 | 引擎 |
| --- | --- | --- |
| `.q` | `q_value` | `permutation`、`DESeq2` 或 `edgeR` |
| `.log2fc` | `log2_fold_change` | 具有软件包和适配脚本记录的 `DESeq2` 或 `edgeR` |
| `.delta_log2_cpm` | `delta_log2_cpm` | `permutation` |

每项读取均绑定 `differential.tsv`、所选行列及统计族的摘要，使用读集内的 `selector` 反查。RNA 求值只读归档结果，不启动 R，也不在缺少模型估计时拿转化后的均值差替代。样本项目使用行键摘要并隐藏原始数值与标签。更新 Rust 二进制后可用 [增量复核](incremental.md) 对照完整 Python 求值。
