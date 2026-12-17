# 从通路发布追到图 2A

一张图需要更新，图中的统计结论仍可能成立。本例把图上印出的 q 值、论文主阈值和探索性阈值声明成三个独立依赖。手工审核时可以分开回答三个问题。

1. **当时算了什么**　已登记基线、读集、原图和源文件摘要能否互相核对。
2. **新发布查到了哪一步**　沿用固定版、尚待核对、已产生候选结果、无法完成映射，还是已经采纳。
3. **这条结论是否仍符合预先登记的条件**　原始 p、校正家族、q 值、方向与有效供体分别发生了什么变化。

## 在本地运行完整示例

在已安装 Biomount 的仓库根目录运行。示例使用合成标识、合成计数和独立的临时目录，标准库即可完成，无需联网、挂载或 R。指定的 `--work` 目录须尚未创建。

~~~bash
set -eu
work=$(mktemp -d)
run="$work/release"
python examples/rna/release_demo.py --work "$run" > "$work/events.json"
export BIOMOUNT_MODE=offline BIOMOUNT_DATA_DIR="$run/data"
event=$(find "$BIOMOUNT_DATA_DIR/impact/release/events" -maxdepth 1 -name '00000004-*' -type d)
cat "$event/review/by-claim/figure-2a.md"
cat "$event/review/by-output/figure-2a.svg.md"
cat "$event/derivations/cells-demo/membership.diff.tsv"
cat "$event/derivations/cells-demo/statistics.diff.tsv"
python -m biomount impact trace --name release --claim figure-2a
python -m biomount impact trace --name release --output figure-2a.svg
bundle=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["bundle_id"])' "$run/handoff.json")
BIOMOUNT_DATA_DIR="$work/empty" python -m biomount impact verify --bundle "$run/handoff" --expect "$bundle"
BIOMOUNT_DATA_DIR="$work/empty" python -m biomount impact trace --bundle "$run/handoff" --expect "$bundle" --claim figure-2a
BIOMOUNT_DATA_DIR="$work/empty" python -m biomount impact trace --bundle "$run/handoff" --expect "$bundle" --output figure-2a.svg
~~~

先打开 `handoff/README.md`。第 4 次激活是登记后的第一件事，前 3 次依次装入标识映射、Reactome 和 RNA 研究。原图在 `handoff/artifacts/figure-2a.svg`，新图在 `handoff/runs/<回执摘要>/outputs/figure/figure-2a.svg`。原始示例输入留在 `inputs/`，降低覆盖的改动单独放在 `coverage-gap/`。

`impact trace --bundle` 会先核验整个移交包。每次匹配的 `detail` 相对于该事件的 `directory`，指向结论或产物的 Markdown 复核页。`--expect` 使用包摘要。对本地 `--name` 进行查询时，`--expect` 对应订阅头摘要。两种摘要用途不同。

| 登记后操作 | 工作区所用结果 | 对登记基线的处置 |
| --- | --- | --- |
| Reactome 由 a 切至 b | `candidate` | 4 步重算、4 步复用。图需更新，1 条主结论待重判 |
| 执行 `refresh-rna`，采纳 b | `accepted` | 当前研究已采纳，登记的旧图和旧结论仍待处理 |
| 只把 RNA 研究退回 a | `candidate` | 活动 Reactome 仍为 b，跟踪版继续评估 b |
| Reactome 退回 a | `accepted` | 8 步均可复用，记录恢复事件 |
| 仅让 Beta 缺失一侧覆盖 | `accepted` | Beta 的差异、通路与全局通路 3 步待复核，另外 5 步可复用 |
| 恢复 RNA 研究 a | `accepted` | 8 步均可复用，所有事件仍可回查 |

第一次切换时，Alpha 的 `R-HSA-90000001` 改变成员。`R-HSA-90000002` 的成员和原始 p（约 0.004274）保持不变，同组其他参检通路的 p 改变，导致它的 BH q 从约 0.006410 变为 0.012821。图上的数字要改，主规则 `q ≤ 0.01` 由满足变为不满足，预先登记的 `q ≤ 0.05` 仍满足。这里演示两个预先声明的判断，不支持看过数据后改换主阈值。

## 选择来源和固定发布

真实项目需要先在有权限的环境确认发布标识、范围、物种、许可和文件摘要。`data install` 在本地建索引，`--source-url` 只登记出处。`--complete-release` 记录维护人员的完整性声明，程序无法证明供应方是否漏发内容。搜索前几项、未完成分页、截断导出或未确认的镜像均不应加此标记。建议同时提供从独立渠道取得的 `--sha256`。

| 名称 | 本地文件约定 | 映射规则 |
| --- | --- | --- |
| `reactome` | 无表头的六列 UniProt2Reactome TSV，依次为 accession、通路 ID、链接、名称、证据码和物种 | 取 Homo sapiens 和 `R-HSA-…`。`reactome_levels` 明确描述所供应文件是 `direct` 或 `all`。程序不额外扩展祖先 |
| `go-annotations` | 含 `!gaf-version: 2.x` 的 17 列 GAF，支持 2.0、2.1、2.2 | 只用人类 UniProtKB 记录。排除 `NOT`，按证据白名单筛选。不自动推导祖先。`members.tsv` 按来源、术语、accession、证据码、限定词和映射结果去重，原文件另存 |
| `ensembl-map` | 事先规范化的 TSV，表头依次为 `accession`、`gene_id`、`assembly` | 对应所选组装 GRCh37 或 GRCh38。要求无版本后缀的人类 Ensembl 稳定基因 ID，保留所有候选以发现一对多。不会自动去除 UniProt 亚型后缀 |

将下列片段并入 [RNA 研究描述](../../examples/rna/README.md#导入自己的研究)，移除手工 `files.gmt` 与 `gene_sets`。可只用一种注释源，删除另一种的发布和证据码。没有 Reactome 时同时移除 `reactome_levels`。计数特征若为其他标识，用现有 `files.id_map` 和 `mapping` 对齐检测背景。

~~~json
{
  "pathway_recipe": {
    "mode": "track",
    "releases": {"reactome": "r1", "go-annotations": "g1", "ensembl-map": "e1"},
    "evidence": {"reactome": ["TAS"], "go-annotations": ["EXP", "IDA", "IMP"]},
    "reactome_levels": "all",
    "unmapped": "review"
  },
  "selection": {"max_q": 0.05, "min_delta": 0},
  "gsea": {"min_size": 10, "max_size": 500, "permutations": 999, "seed": 17}
}
~~~

可选 `terms` 数组限定预先确定的通路和 GO 术语范围，缺少已选术语时阻止派生。默认 `unmapped: review` 将未映射或一对多的合格注释提交人工处理。明确设置 `exclude` 才会排除这些注释继续计算，并在映射清单保留原因。证据码、祖先范围和被测背景会改变科学假设，应在分析前约定。

以下为真实项目的命令模板。使用新项目目录，将上述研究保存为 `study.json`，准备引用该研究的 `project.json` 和 `dependencies.json`。设置各输入文件及公开出处变量。示例使用不需读集或外部文件的依赖。若有已交付的引用或图件，按[登记真实项目](impact.md#登记真实项目)增加对应参数。完成第一段登记后，再用第二段安装后续发布。

~~~bash
python -m biomount data install ensembl-map --input "$MAP" --release e1 --source-url "$MAP_URL" --complete-release
python -m biomount data install go-annotations --input "$GAF" --release g1 --source-url "$GO_URL" --complete-release
python -m biomount data install reactome --input "$FIRST" --release r1 --source-url "$FIRST_URL" --complete-release
python -m biomount data import-rna --input study.json --release a --source-url "$STUDY_URL"
python -m biomount impact register --name study-a --project project.json --dependencies dependencies.json
~~~

### 版本策略

- `pinned` 始终使用配方中固定的版本。工作区列出活动版本，保留原研究结果。
- `track` 在处理本地版本激活事件时核对所有已声明来源。读取已挂载目录、执行普通冻结或获取工具结果都不会启动模型拟合。若登记时来源已落后，`impact trace` 的 `tracking` 会显示 `pending`，即使尚无后续事件。`pending` 数字字段单独统计尚未处理的事件数。可以用 `--since` 从匹配的历史激活点另行登记，或在确认来源后显式采纳。
- 合格的新版本产生 `candidate`，上游变化只从已核验的供体模型结果重建通路。`blocked` 时沿用已采纳的表并明确标记。被阻断的通路证据不能支持自动复用。先在 `review/unresolved.tsv` 和 `mapping-issues.tsv` 核查，修订后以新标签重新安装，保留原事件。
- 手工 GMT 仍可使用。其上游状态为 `untracked`，已登记来源发生变化而手工 GMT 未更新时，相关步骤需复核。没有通路依赖的表达研究仍可复用。
- `accepted` 表示活动 RNA 研究已有对应结果。研究者核验图表和正文后，使用新订阅名登记新的研究基线，旧基线和旧订阅保留。

登记并核对候选结果后，再执行下列最后一行。`refresh-rna` 处理所选 RNA 发布内全部需要更新的跟踪研究，生成新的不可变发布。任何研究无法派生或活动选择并发变化时阻止发布。不会自动覆盖原版。

~~~bash
python -m biomount data install reactome --input "$SECOND" --release r2 --source-url "$SECOND_URL" --complete-release
python -m biomount impact trace --name study-a
python -m biomount data refresh-rna --from a --release b --source-url "$STUDY_URL"
~~~

## 按行引用并预先声明规则

完整演示的所有参数见 [release_demo.py](../../examples/rna/release_demo.py)。下面的 Bash 片段可在示例运行后另建读集，`snap` 使用移交包里自包含的登记快照。`read` 返回所选值的规范 JSON。`cite` 核对实际送达的字节，另一行、另一列或另一份快照不能补足它。`cat` 和普通工具查询不自动登记读集。

~~~bash
snap="$run/handoff/baseline"
args=(--snapshot "$snap" --read-set "$work/new-reads.json"
      transcriptome/cells-demo/gsea.tsv
      --row '{"cell_type":"Alpha","pathway":"R-HSA-90000002"}' --column q_value)
python -m biomount evidence read "${args[@]}"
python -m biomount evidence cite "${args[@]}" --claim figure-2a
~~~

| 比较字段 | 快照表格 | 完整行键 |
| --- | --- | --- |
| `rna.differential` | `differential.tsv` | `cell_type, feature_id` |
| `rna.enrichment` | `enrichment.tsv` | `cell_type, pathway, direction` |
| `rna.gsea` | `gsea.tsv` | `cell_type, pathway` |
| `rna.sensitivity` | `stability.tsv` | `cell_type, feature_id` |
| `rna.interactions` | `interactions.tsv` | `comparison, feature_id` |
| `rna.interaction_gsea` | `interaction-gsea.tsv` | `comparison, pathway` |
| `spatial.expression` | `genes.tsv` | `feature_id` |
| `spatial.regional_expression` | `expression.tsv` | `region_id, feature_id`，未标注组织的 `region_id` 用空字符串 |
| `spatial.registration` | `coordinates.tsv` | `barcode` |

工作流中可引用读集里的 `claim`，也可直接声明 `record` 和 `row`。下面是示例依赖的精简版。`column` 追踪单值，`predicate` 追踪条件是否成立，两者只能选一个。数值支持 `lt/le/gt/ge/eq/ne`，非空文本支持 `eq/ne`。同一步可预先登记多项依赖，例如同时要求方向和 q。只交付过一列时，不能把引用移到另一列。

~~~json
{
  "format": "biomount.dependencies.v1",
  "steps": [
    {
      "id": "primary",
      "claims": ["figure-2a"],
      "claim_text": {"figure-2a": "图 2A 中 Alpha 的 R-HSA-90000002 满足预定的 q ≤ 0.01。"},
      "depends": [
        {"claim": "figure-2a", "field": "rna.gsea",
         "predicate": {"column": "q_value", "op": "le", "value": 0.01}}
      ]
    },
    {
      "id": "figure",
      "outputs": ["figure-2a.svg"],
      "illustrates": ["figure-2a"],
      "depends": [
        {"record": "transcriptome/cells-demo/record.json", "field": "rna.gsea",
         "row": {"cell_type": "Alpha", "pathway": "R-HSA-90000002"}, "column": "q_value"}
      ]
    }
  ]
}
~~~

`illustrates` 在结论页和产物页建立双向链接。它表达展示关系，图上数字改变时不会单独使结论失效。真正的计算依赖请写入 `depends` 或 `after`。用 `impact register --snapshot … --read-set … --dependencies … --artifacts-root …` 将上述引用、声明和外部图表绑定到同一基线。参考[登记步骤](impact.md#登记真实项目)。

判断行变化时核对研究身份、设计、输入、行键、字段和统计背景。复核程序检查行键与整张表的完整性，并按声明的检验家族复核 BH 数值。行顺序不影响判定。整表哈希、行内容哈希、表头哈希、检验家族和上下文摘要保存在计划中。原始 p 依赖与 q 依赖各自比较。即使阈值判断未变，模型输入或所选假设改变仍可能要求重算。不可比、未检验、主键缺失或重复时不能自动复用。

可用[公开计数上的注释更新对照](../../examples/rna/validation.md#用公开表达计数核对注释更新)复查这些处置。该实验让保留、替换和撤下的通路各对应一条引用，逐项比对两版的 ORA 与 GSEA，最后核对采纳结果与从头运行 DESeq2 和 edgeR 的完整输出。

## 沿目录复核差异

每个事件都可以作为普通目录、只读 MCP 资源或 FUSE 挂载浏览。`review/index.tsv` 给出实际的文件名，过长、冲突或不适合路径的标识使用摘要。下表是非受控合成项目的路径。

| 从哪里开始 | 能核查的内容 |
| --- | --- |
| `review/by-claim/figure-2a.md`、`review/by-output/figure-2a.svg.md` | 结论文字、动作、行键、阈值前后状态、原因、产物完整性及关联页 |
| `review/tracking.tsv`、`review/unresolved.tsv` | 已采纳、所选和活动版本，缺口、排除与待处理原因 |
| `sources/<study>/<dataset>/manifest.json` | 本次实际使用的发布、来源、条款、文件及索引摘要。受阻版本另有 `attempted.json` |
| `workspace/snapshots/current/transcriptome/<study>/` | `recipe.json`、`members.tsv`、`pathways.gmt`、背景、排名和统计表。映射受阻时查 `mapping-issues.tsv` |
| `derivations/<study>/membership.diff.tsv` | 相对登记基线与上一次选中结果，哪些成员加入、退出或变更支持注释 |
| `derivations/<study>/statistics.diff.tsv` | `raw_p`、`adjusted_q_only`、`coverage`、增删和其他行变化。只描述表值差异，可比性仍以计划和待解决项为准 |
| `workspace/snapshots/baseline/`、`workspace/snapshots/current/` | 两份完整研究快照。比较上一事件时，用事件索引回到其 `current` |

带样本信息时，复核页使用别名或哈希，省略可能透露身份的派生差异和明文链接。在有权限的受限快照内核对原始内容。**读集、快照、登记文件、图件、运行回执和移交包仍可能包含样本信息**，需使用受控目录和适用的授权范围。

## 回收产物并离线移交

[Nextflow 和 Snakemake 示例](../../examples/spatial-workflow/README.md)由工作流引擎执行。`workflow capture` 核验本次计划要求的每份 `<step>.json`，检查其输入和所有上游结果摘要，并将明确提供的产物复制到新目录。下列命令使用图 2A 演示已经生成的结果，可直接在第一个示例之后执行。

~~~bash
returned="$run/first-update"
python -m biomount workflow capture --workspace "$event/workspace" --plan "$event/plan.json" \
  --steps-dir "$returned/steps" --engine python --engine-version "$(python -c 'import platform; print(platform.python_version())')" \
  --program examples/rna/release_demo.py --log "$returned/render.json" \
  --artifacts-root "$returned" --artifact figure=figure-2a.svg --out "$work/receipt"
python -m biomount workflow verify-run --workspace "$event/workspace" --run "$work/receipt" \
  --program examples/rna/release_demo.py --log "$returned/render.json"
python -m biomount impact export --name release --out "$work/portable" \
  --include-artifacts --run "$work/receipt"
python -m biomount impact verify --bundle "$work/portable" --expect "$bundle"
~~~

- 独立的双快照工作区需提供 `--dependencies` 和所用的 `--read-set`。事件内的工作区直接核对已封存计划。`--run` 可重复指定，仅接受与包内某一事件绑定的回执。导出默认不复制外部文件。加 `--include-artifacts` 时，登记原件必须仍与基线一致。新图与旧图分别保存。
- `evidence_checked` 表示已核对证据步骤，`outputs_checked` 表示还核对并收录了该步声明的全部产物。`--exit-code` 记录调用者报告的退出状态。失败时须提供 `--log`，可保留已完成的步骤，未返回步骤标注 `not_returned`。程序和日志仅存摘要，可另传 `--container-sha256`。回执无法独立证明程序确实按声明执行，研究者仍需判读结果。
- 同一订阅、单个独立工作区或单个移交包内，支持硬链接的 POSIX 文件系统会共享至少 4096 字节且摘要一致的只读文件。不能建立硬链接时回退到独立副本。保留不同事件的完整路径。共享文件不提供独立备份，须另行保存受保护副本。
- 将 `bundle_id` 从可信的独立渠道交给接收方。接收方使用相同 Biomount 实现，运行 `biomount impact verify --bundle DIR --expect DIGEST`。核验不读取原登记库、不重新下载数据、不重跑 R 或工作流。包内有选中的证据、研究投影和历史比较，原始计数对象、数据库全量发布和运行环境仍须另行按许可归档。旧版含外部绝对路径的订阅应保留原件，按匹配的 `--snapshot` 和 `--since` 新建登记后再移交。

## 移交前核对结论

示例会分别为 `figure-2a` 和 `exploratory` 引用同一个 q 值，再检查两个阈值声明是否都有完整送达的引用。单独运行 `verify-reads` 只核对已有记录，加入 `--require-claims-from` 后也会检查步骤的 `claims` 和依赖的 `claim`。空声明文件、缺失引用、未完整送达或标为不受支持的必需模型引用均会返回非零状态。仅检查一项时可用 `--require-claim figure-2a`，可重复指定。

~~~bash
python -m biomount evidence verify-reads --snapshot "$run/handoff/baseline" \
  --read-set "$run/reads.json" --require-claims-from "$run/inputs/dependencies.json"
~~~

该检查约束已登记结论的引用覆盖范围，无法发现未登记的文稿断言，也不能代替统计解释或人工复核。跨机构移交时，另见[发布者签名和可信时间戳](../verified-handoff.md)。
