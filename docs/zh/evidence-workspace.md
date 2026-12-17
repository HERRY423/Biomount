# 在证据工作区复核一次更新

一份工作区包含两份冻结快照和由它们生成的只读视图。先确定研究范围，再看哪些观察发生了变化、哪些依赖缺少数据，最后决定要引用哪些原始字段。普通目录、FUSE 和 MCP 使用同一批文件。读取这些文件无需访问数据提供方。

## 打开工作区

~~~bash
id=$(biomount workspace build --baseline "$BASELINE" --current "$CURRENT" --out study-view)
biomount workspace verify study-view --expect "$id" --replay
root="$PWD/study-view"
cat "$root/review/README.md"
~~~

收到其他人发布的目录时，使用独立可信渠道取得的工作区 ID 作为 `--expect`。`verify` 校验目录清单、两份快照和视图字节。`--replay` 使用本机规则重新生成所有视图，核对路径集合、内容与类型。同一输入和实现再次构建得到同一 ID。

要通过 MCPFS 使用该目录，在 Linux 挂载后设置以下变量。

~~~bash
biomount mount ~/bio --workspace study-view --background
root="$HOME/bio/resources/bio/workspace/$id"
~~~

原生 MCP 使用 `biomount serve --workspace study-view`。初始化信息给出 `bio://workspace/<id>/review/README.md`。列举资源时，按 `nextCursor` 翻页，游标绑定工作区 ID。挂载保持只读，不开放查询工具。

~~~text
resources/bio/workspace/<id>/
├── workspace.json
├── review/
│   ├── README.md
│   ├── queue.tsv
│   ├── coverage.tsv
│   ├── affected-claims.tsv
│   └── by-entity/
│       ├── index.tsv
│       └── <entity_id>.md
├── diff/
│   ├── drift.json
│   ├── report.md
│   └── *.tsv
└── snapshots/
    ├── baseline/
    └── current/
~~~

## 找到需要处理的证据

~~~bash
head -n 11 "$root/review/queue.tsv" | cut -f1-8
awk -F '\t' 'NR==1 || $2=="lost"' "$root/review/coverage.tsv" | cut -f1-8
awk -F '\t' 'NR==1 || $2=="review"' "$root/review/affected-claims.tsv" | cut -f1-8
awk -F '\t' 'NR==1 || $4=="HGNC:4827"' "$root/review/by-entity/index.tsv"
~~~

- **变化队列**只列观测到的实质变化。每行对应一个 `item`，同一 `task` 可对应多行。出现冲突或撤稿时先回到记录核查。背景变化可在实体页和 `diff/changed.tsv` 查看。
- **覆盖清单**收录所有 `NOT_COMPARABLE` 项。`lost` 表示原有覆盖丢失，`missing_both` 表示两版均缺失，`gained` 表示新增覆盖，`incomparable` 表示其余无法对齐的情况。两侧均缺失不计为新事件，仍会阻止依赖该字段的步骤自动复用。局部 ClinVar 选集中的计数只适用于该范围。
- **受影响声明**以基线 `project.json` 中的 `claims` 为准。`reassess` 表示按声明的方向重新评估，`effect` 沿用比较报告中的 `STRENGTHENED` 或 `WEAKENED`。冲突、缺失、未解析的依赖和无法确定方向的变化进入 `review`。同一结论可能受到多项证据影响，不能用其中一项替代综合判断。没有声明时表格只有列头。具体规则见[复核文档](recheck.md)。
- **实体索引**按 `stable_id` 查找基因、等位基因、蛋白、文献或物理切片。按 `detail` 相对工作区根目录打开对照页。原始记录内容和校验值来自快照，未归档的上游修订号不会被推断。
- **文件格式**为 UTF-8，表格的首行为列名。单元格中的换行和制表符转义，复杂值使用紧凑 JSON。需要解析带引号的单元格时，使用支持制表符分隔和双引号的 CSV 读取器。

`item` 是本次 `diff/drift.json` 的 `items` 数组下标，从 0 开始。它不会因队列排序改变。跨工作区时要重新选取，不能沿用原来的下标。下面的命令在公开 VCV 示例上查找 HBB 的审核星级变化。

~~~bash
item=$(awk -F '\t' '$3=="HBB" && $4=="15333" && $5=="clinvar.review_status" {print $1; exit}' "$root/review/queue.tsv")
jq --argjson i "$item" '.items[$i]' "$root/diff/drift.json"
~~~

## 核对原值与登记引用

队列中 `baseline_` 和 `current_` 两组列分别给出快照 ID、来源版本、记录路径、记录摘要、指针和定位范围。两侧数组的行号可能不同。先核对快照 ID 与文件摘要，再分别解析指针。首页按实际数据生成了可复制的 `sha256sum` 和 `jq` 示例。

| scope | 指针含义 |
| --- | --- |
| `field` | 直接记录的原始字段，支持按 `item` 读取和引用 |
| `row` | 已知行，比较值需要进一步解释 |
| `record` | 只能定位整条记录，例如依据多个字段计算的结果 |
| `source` | 指向 `snapshots/<side>/sources/<source_sha256>.bin` 中的归档提取内容 |
| `missing`、`ambiguous` | 缺少可唯一定位的来源，需复核 |

`cat`、`head`、`grep` 用于浏览，不会自动创建读集。需要留痕时，用 `evidence read` 把选定字段交给使用者，再用 `evidence cite` 将已完整送达的字段与声明绑定。`--workspace` 模式核验并重放工作区，按 `item` 解析两侧各自的来源。它会拒绝没有直接字段的选取。可通过 `--snapshot` 和原始记录路径单独阅读整条记录。

~~~bash
receipts=$(mktemp -d)
for side in baseline current; do
  opts=(--workspace "$root" --expect "$id" --side "$side" --read-set "$receipts/$side.json")
  biomount evidence read "${opts[@]}" --item "$item"
  biomount evidence cite "${opts[@]}" --item "$item" --claim hbb-review
  biomount evidence verify-reads "${opts[@]}"
done
~~~

上例使用 Bash。读集分别绑定两个快照，输出到工作区外。验证送达和引用后，仍应由研究者判断证据能否支持具体结论。用基线读集规划下游步骤时，可将以下声明写到外部文件。

~~~bash
cat > "$receipts/dependencies.json" <<'JSON'
{
  "format": "biomount.dependencies.v1",
  "steps": [
    {"id":"stars","depends":[{"claim":"hbb-review","field":"clinvar.review_status"}]}
  ]
}
JSON
biomount workflow plan --workspace "$root" --read-set "$receipts/baseline.json" \
  --dependencies "$receipts/dependencies.json" --out "$receipts/plan.json"
jq '.steps.stars' "$receipts/plan.json"
~~~

## 受控项目与升级

只要任一快照含样本衍生数据，`review/` 就使用受控实体编号和摘要引用，隐藏原值、坐标路径、声明原文和项目名称。编号只在本工作区内使用。明确请求原始字段仍会向本地标准输出交付原值。原快照保留在目录中，摘要也可能被关联。完整工作区、终端输出、读集和分析产物仍需按原项目权限管理。

新建目录使用 `biomount.workspace.v2`。已有 v1 目录保留原视图和 ID。要获得新的 `review/`，使用原来的两份快照创建新目录，保留旧目录用于审计。若比较实现已变化，旧目录的完整性仍可单独验证，按新规则重放时会报告差异。

~~~bash
biomount workspace build --baseline old/snapshots/baseline --current old/snapshots/current --out review-v2
biomount workspace verify review-v2 --replay
~~~

## 复核 RNA 研究

可用 `evidence read` 和 `evidence cite` 的 `--row`、`--column` 引用冻结 TSV 中一个确切观测。支持差异、富集、稳健性、交互及空间统计。读集按完整行键和字段区分已送达的范围。参阅[行键、阈值和复核目录](research-updates.md#按行引用并预先声明规则)。

`rna.gsea` 记录排序方法、随机种子、排名与检验摘要。`rna.differential`、`rna.enrichment`、`rna.gsea` 支持 `cell_type` 依赖，两个通路字段还可指定 `pathway`。在[持续追踪示例](impact.md)中，更新事件将两版工作区、已登记结论和计算产物连接起来。

打开 `snapshots/current/transcriptome/<study>/summary.md`。核对独立供体数、配对方式、实际受检基因数和未检验原因。`libraries.tsv` 的 `library_id` 对应 `counts.tsv` 的列名。`cells.tsv` 保留质控未通过的条码。`features.tsv` 将定量特征连接到基因集使用的 ID，`background.tsv` 为每个分组列出可用背景和入选方向。

在 `review/by-entity/` 检查 `rna.gene_sets` 和 `rna.background`，分别回答通路成员和可检验范围是否改变。`rna.differential` 与 `rna.enrichment` 分开比较。公开研究的实体页按细胞类型、通路名和方向配对两版结果。涉及样本的项目只在原始快照中展示这些值。可对 `/gene_sets/members_sha256` 等字段登记引用并在工作流中使用匹配的证据字段。详见 [RNA 示例与依赖计划](../../examples/rna/README.md)。
