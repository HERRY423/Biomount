# 从论文、笔记本和挂载记录起草证据声明

`bm claim draft` 在本地核对一份指定版本的冻结快照。它可以先找出论文提到的标识，再由研究者指定要核对的字段和比较条件。输出的 `biomount.claim-draft.v1` 只能用于复核，不会写入读集、签名或提交到外部。

## 用仓库里的公开快照试一次

在仓库根目录运行以下命令。这里使用项目自带的示例归档及固定摘要。对其他来源的归档，应先验证可信发布方和摘要，再按本地安全流程解包。未安装命令行程序时，可用 `python -m biomount.brief_cli` 代替 `bm`。

~~~bash
set -eu
umask 077
work=$(mktemp -d)
base=examples/hybrid-discovery
id=$(cat "$base/baseline.id")
tar -xzf "$base/baseline.tar.gz" -C "$work"
snap="$work/$id"
echo 'APP and VCV000018088. See PMID: 1671712.' > "$work/paper.md"
bm claim draft "$work/paper.md" --snapshot "$snap" --expect "$id" --out "$work/mentions.json"
cat "$work/mentions.json"
~~~

这份快照中，VCV000018088 同时出现在 APP 基因记录和变异注释中。工具列出两处原始路径和各自的 JSON Pointer。它不会替作者挑选来源，也不会把标识旁的数字、否定词或显著性描述转成阈值。对照原文，决定核对哪一个字段。

~~~bash
field=gene/APP/record.json
pointer=/clinvar_variants/rows/0/stars
opts=(--snapshot "$snap" --expect "$id" --path "$field" --pointer "$pointer"
      --claim review --predicate '{"op":">=","value":2}')
bm claim draft "$work/paper.md" "${opts[@]}" --out "$work/review.json"
cat "$work/review.json"
~~~

这里的行号只对指定快照有效。选取结果含记录、版本与字段值的摘要。公开数据中，若能严格对应已有的规则字段，`v2_term` 还会给出一个兼容 `biomount.claim.v2` 的候选条件。本例在该行核对得到 `variation_id=18088`，条件为审核星级至少 2 星。阈值来自命令行。草稿不判断条件是否成立。输出文件须是快照外的新文件，标准输出为文件的 SHA-256。

## 允许哪些来源与选取

- 本地 Markdown 和 v4 笔记本均只读取源码。笔记本的输出、附件和元数据不参与匹配，代码不执行，链接不访问。源码中的示例和注释也可能命中，请人工筛选。
- 按大小写和完整标识查找基因符号、HGNC、Ensembl、ClinVar VCV、VRS 及 `PMID: 1671712` 这类标识。版本化 VCV 要求原始行中有完全一致的 `vcv`。无匹配时返回空候选列表。无版本的 VCV 只能定位该快照中的记录。
- JSON 选取要求非空 RFC 6901 指针。表格选取使用受支持的 [RNA 或空间表](../../biomount/_evidence/row_evidence.py)、完整生物学主键和测量列。沿用读集的类型、上下文、表摘要与统计家族检查。只读取父记录无法证明读取过 TSV。
- 传入文档并显式指定条件时，文档必须提到对应记录，数组字段还要匹配所选行的标识。仅核对人工指定的字段时可省略文档。比较条件使用 JSON 对象，支持 `==`、`!=`、`<`、`<=`、`>`、`>=` 和 `in`，受字段类型限制。空值、缺失值和无效阈值会被拒绝。
- 在笔记本或 Markdown 中显式记录表格主键时，使用单独一行，例如 `transcriptome/cells-demo/differential.tsv cell_type=Alpha feature_id=f01 column=q_value`。按空白分隔，列名可省略。此类直接标注只识别不含空白的键值。含空格的键值可通过命令行 JSON 选择。

已有相应 RNA 快照时，可按下例选择。这里的文件和阈值仅供演示。

~~~bash
bm claim draft --snapshot "$RNA_SNAPSHOT" --expect "$RNA_ID" \
  --path transcriptome/cells-demo/differential.tsv \
  --row '{"cell_type":"Alpha","feature_id":"f01"}' --column q_value \
  --claim selected --predicate '{"op":"<","value":0.05}' --out "$work/rna.json"
~~~

## 绑定一次实际的挂载观察

需要支持 [读取观察](../mcpfs-observed.md) 的 Linux 挂载。以下示例接续 APP 示例。请单独挂载对应的冻结快照，使用一次性私有目录，关闭资源句柄后立即导出观察文件。对于其他人提供的导出，请通过独立可信渠道取得 `--expect-observed`。不能用收到的文件自行计算摘要来证明它的来源。

~~~bash
mnt="$work/mounted"
bm exp mount "$mnt" --snapshot "$snap" --observe --background
trap 'fusermount3 -u "$mnt"' EXIT
cat "$mnt/resources/bio/snapshot/$id/$field"
cat "$mnt/.session/readset.json" > "$work/observed.json"
pin=$(sha256sum "$work/observed.json" | cut -d' ' -f1)
fusermount3 -u "$mnt"
trap - EXIT
bm claim draft "${opts[@]}" --observed "$work/observed.json" --expect-observed "$pin" \
  --out "$work/observed-draft.json"
~~~

Pin either the raw VFS export or an observed session window. The compiler
checks URI, size and digest against the selected frozen snapshot. A partial
range stays a hint. It never satisfies a full-handle read. Adjacent or
overlapping ranges, inconsistent state, truncation, duplicate resource handles
and missing or unrelated snapshot records are rejected. Paged opens and
ranges are tracked by projection ID. A projection alone cannot bind a
snapshot field. Repeated tool calls on a single descriptor retain their order.

当前观察格式没有签名或挂载实例 ID。独立固定摘要能发现导出之后的替换或拼接，无法发现固定摘要之前有人把同一快照的不同挂载记录精心拼接。它也无法证明某个进程、某位作者或某条算法使用了文件中的每个字段。

## 记录 Python 产物与 Nextflow 任务

~~~python
from pathlib import Path
import biomount as bm

with bm.session(out="session.json") as run:
    report = run.artifact(Path("result.tsv"))
    report.write_text("metric\tvalue\ncount\t2\n", encoding="utf-8")
print(run.receipt)
~~~

`run.artifact(path)` 在写入前登记一个新路径并原样返回，可传给 `fig.savefig(run.artifact("plot.png"))` 或 `df.to_parquet(run.artifact("result.parquet"))`。退出上下文时计算文件字节数和 SHA-256，不记录路径或正文。未登记的输出不在范围内。省略 `out` 时只保留内存中的 `run.receipt`。异常退出不发布回执。

Optional `observed` snapshots must preserve their original prefix during the
session. Stop concurrent readers when taking the start and end observations.
The optional `trace` input accepts tab-separated Nextflow traces and comma-separated
exports with task IDs, hashes, names, statuses and exit codes. One separator
must be unambiguous in the header. The reader keeps that choice for every
record and hashes the original bytes. Distinct attempts, failures, aborts and unfinished
tasks are retained. Reuse of a task name after a failure is a hint only.
Artifact ownership remains unassigned. Task names are omitted. Input limits
are 256 MiB, 1 MiB per line and one million tasks.

## 从草稿到复核

| 阶段 | 可核对的内容 |
| --- | --- |
| `observed` | VFS 看到的字节或会话内显式登记的本地产物 |
| `draft` | 待核的标识、字段和人工提出的条件 |
| `machine_grounded` | 需另行重放冻结证据、规则和回执，草稿不授予这一状态 |
| `human_endorsed` | 需独立审阅者确认及相应签审记录，程序不能代签 |

正式引用请按[证据工作区](evidence-workspace.md#核对原值与登记引用)执行 `evidence read`、`evidence cite` 和 `evidence verify-reads`。涉及样本或私有项目时，草稿隐藏路径、行主键、条件和声明名等敏感信息，不生成可直接复用的公开规则。即使没有正文，摘要和访问组合也可能暴露研究兴趣。保留所有产物在受控目录中，不应公开上传。

## Compile one reviewed selection

Review the complete public draft and pin its SHA-256 independently. The
compiler reconstructs the selected field and predicate from the frozen
snapshot. Mentions alone, private selections and edited terms cannot be used.
The resulting graph still requires evaluation with both snapshots.

~~~bash
bm claim compile --input "$work/review.json" --baseline "$snap" --expect-draft "$PIN" --out "$work/review-graph.json"
bm claim --rules "$work/review-graph.json" --baseline "$snap" --current "$snap" --out "$work/check"
~~~

The self-comparison exercises the path only. Use a separately verified current
snapshot for a historical claim. Only the evaluator issues cited ReadSets.
