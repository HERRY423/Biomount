# 从数据库更新追到研究结论与计算产物

用 `impact register --rules rules.json` 可以在每次切换后[复核指定的研究规则](claims.md)。结果和读取回执随事件保存。完整移交包包含原始规则和基线，分享前请核实接收范围。

先选定研究基线，声明每一步使用的证据、产生的文件和支持的结论。之后每次切换本地登记库的活动版本，都能查到本次影响、仍然过期的任务、受影响的结论和产物。跟踪范围是本地登记的项目与依赖，普通文件浏览不会自动变成结论引用。

若要在导入数据库发布之前筛查影响，可以先[用公共证据公告审计已登记的研究](advisories.md)。公告命中可沿用登记时的引用、步骤和产物，不会推进本地数据库的激活历史。

## 离线演练

需要追踪数据库如何改变一张图时，先跑[从通路发布追到图 2A](research-updates.md)。它会生成按结论和产物整理的复核页、行级统计差异与可离线重放的包。下例使用已有的手工 GMT，重点演示两次导入和一次回滚。

在已安装 Biomount 的项目根目录执行。示例完全使用合成研究和独立的数据目录。

~~~bash
example=examples/rna
work=$(mktemp -d)
python "$example/impact_demo.py" --work "$work/run"
export BIOMOUNT_DATA_DIR="$work/run/data" BIOMOUNT_MODE=offline
biomount impact history
biomount impact trace --name rna --claim alpha-pathways
biomount impact trace --name rna --output transcriptome/cells-demo/gsea.tsv
head_id=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["head"])' "$work/run/receipts.json")
biomount impact verify --name rna --expect "$head_id"
event=$(find "$BIOMOUNT_DATA_DIR/impact/rna/events" -name '00000003-*' -type d)
biomount read --workspace "$event" README.md
biomount read --workspace "$event" artifacts.tsv
biomount read --workspace "$event" workspace/snapshots/current/transcriptome/cells-demo/gsea.tsv
biomount workspace verify "$event/workspace" --replay
~~~

| 活动版本 | 这次导入实际复用 | 相对登记基线的处置 |
| --- | --- | --- |
| v1 | 首次登记，两个细胞类型 | 基线绑定七个步骤和两个输出表 |
| v2 | 只有 Alpha 计数变化。复用 Beta 的差异模型和 GSEA | 五步需重算，Beta 差异和通路两步可复用 |
| v3 | 只有 GMT 变化。复用两个差异模型 | 六步需重算。Alpha 差异仍过期，其状态相对上次未变 |
| 切回 v1 | 选择已有不可变发布 | 七步均可复用，曾过期的步骤显示 `restored` |

使用 `biomount mount ~/bio --workspace "$event" --background` 可以只读挂载一次更新。入口在 `resources/bio/impact/<impact_id>/README.md`。直接以 `"$event/workspace"` 为工作区，可沿用 `biomount evidence`、`workflow extract` 和双快照对照命令。

## 登记真实项目

1. 用 `biomount impact register --name study-a --project project.json --dependencies dependencies.json` 从当前本地发布冻结基线。也可以用 `--snapshot DIR` 指向已经核验的基线快照。两种方式选一。若需要从历史发布追溯，附上 `--since EVENT_ID`，并保留该时点及以后各次激活的原始数据库目录。已有快照的发布锁必须与起点一致。
2. 使用现有 `biomount.dependencies.v1` 声明。`depends` 可以选定记录、稳定实体或已交付且引用过的证据。`after` 表示直接前置步骤。`claims` 是该步骤支持的结论 ID，`outputs` 是产物相对路径，单个文件只能有一个生产者。省略 `--dependencies` 可追踪项目自带的 `claims` 和 RNA、空间研究视图的变化。
3. 产物默认来自登记基线的快照文件。对外部分析报告、图表、结果表等，指定 `--artifacts-root DIR`，此时所有 `outputs` 均相对于该目录。登记时校验路径、拒绝符号链接和越界路径并记录 SHA-256。使用便携的字母数字、下划线、点和短横线文件名。外部文件由原工作流管理，跟踪器只读。外部文件的状态反映处理事件的时刻，事后补算无法重建过去未保存的外部文件内容。
4. 依赖中的 `claim` 指向 `evidence cite` 登记的实际读取记录。使用 `--snapshot DIR --read-set reads.json`，确保读集对应同一快照。`claims` 列表是研究者声明的计算依赖，不能证明某人实际看过结果。项目 `claims` 还可保存结论正文和支持方向。缺少可靠方向的富集变化只提示复核。
5. 使用原有 `data install`、`data pull`、`data import-rna`、`data import-spatial`、`data use` 等命令更新数据。命令在发布成功后对登记项目执行本地复核。导入失败不会切换活动发布。低层 API 也记录版本事件，用 `biomount impact sync` 统一处理。相同发布重复选中不新增事件，回滚会新增事件。

例如下列声明可登记一个 Alpha 的特定通路和引用该计算的外部图表。

~~~json
{
  "format": "biomount.dependencies.v1",
  "steps": [
    {"id": "module", "depends": [
      {"entity": {"study_id": "cells-demo"}, "field": "rna.gsea",
       "cell_type": "Alpha", "pathway": "module-one"}
    ]},
    {"id": "figure", "after": ["module"], "claims": ["figure-2"],
     "outputs": ["figures/module.svg"]}
  ]
}
~~~

`cell_type` 可用于 `rna.differential`、`rna.sensitivity`、`rna.enrichment` 和 `rna.gsea`。对 bulk 用 `bulk`。只选分组时核对整组输入与结果。指定 `pathway` 时核对成员、背景或排名、模型输入和该通路的完整结果，包括 BH 校正后的 q。ORA 同时核对两个方向。需要监控集合库发布标签本身时，另加 `rna.gene_sets` 依赖。缺测、设计不可比、集合未检验或无法定位证据时，计划要求人工复核。交互分析使用[按比较和结果行指定依赖](research-updates.md#按行引用并预先声明规则)。

## 读懂一次更新

| 文件 | 回答的问题 |
| --- | --- |
| `impact.json` | 对应哪个事件、哪个登记基线、哪个上次快照和哪份工作区，父报告与文件摘要是什么 |
| `event-drift.json` | 从上一次处理到这次，哪些字段发生变化，包括回滚 |
| `workspace/review/README.md` | 相对当前产物的原始基线，哪些证据仍有差异。可跟进具体实体、两版数值和来源 |
| `claims.tsv` | 哪些结论需重新判读，哪些步骤和文件支撑它们。`items` 指向工作区 `diff/drift.json` 的零起始编号，`event_items` 指向本次相邻版本变化 |
| `artifacts.tsv` | 哪些登记产物受影响，文件是否完整，关联哪些结论 |
| `tables.tsv` | RNA 与空间研究视图的基线、上次、本次哈希。与登记产物完整性分开显示 |
| `steps.tsv`、`plan.json` | 直接原因、起始步骤 `roots`、父步骤 `after` 和可重算分组。仅声明计算依赖时生成计划 |
| `review/index.tsv`、`review/by-claim/` 和 `review/by-output/` | 按结论或文件查关联步骤、选中行、已登记条件和对应产物 |
| `review/tracking.tsv`、`review/unresolved.tsv` | 哪些通路来源已固定或已核对，哪些仍待跟踪、映射或审查 |
| `derivations/<study>/`、`sources/<study>/` | 通路成员和统计量差异、实际采用和尝试过的来源版本。受控汇总省略这些明文路径 |

`reuse` 表示当前声明允许复用，`rerun` 表示计算依赖已变化，`review` 表示人工复核优先。后两种动作沿依赖向下游传播。结论的 `reassess` 表示重新判读。`transition` 用 `changed`、`unchanged`、`restored` 区分新变化、状态延续和恢复。跟踪器不运行外部命令，不会自动把新版本当成已通过验证的基线。重新分析、复核并接受结果后，使用新名称登记新基线，原有记录保留。

## 完整性与范围

- 全局 `updates/` 保存活动发布事件。事件先落盘，随后原子切换 `manifest.json` 中的活动发布和事件头。每个事件包含前一个事件摘要和当时完整的数据库选择。`impact/<name>/events/` 中的报告按顺序原子发布。过程被中断或某个项目失败时，已激活数据仍可用。`impact trace --name NAME` 给出待处理数。用 `impact sync --name NAME` 诊断并从断点继续。
- `impact verify --name NAME --expect HEAD` 核对链、两份快照、引用和衍生文件并按当前实现重放规则。将可信 head 另存到受控位置。跨机构移交时可[对导出的包签名](../verified-handoff.md)，接收方在 `impact verify` 或 `impact trace` 中指定独立维护的发布者名单、身份和签名收据。升级实现后需要按原 wheel 复核旧报告，或从历史事件另建跟踪目录。
- 事件针对版本登记库的活动发布。远程网站更新、未导入的 GMT、外部任务和普通文件系统写入不会自行触发事件。VEP 环境、独立 ClinVar 索引与后备基因表需保持一致。每次更新保留完整双快照路径，同一订阅、单个独立工作区或单个移交包内部可共享相同的大文件。重建分析需要原输入与运行环境。[移交包](research-updates.md#回收产物并离线移交)可用匹配版本的 Biomount 离线重放历史比较和步骤判定。
- 登记目录及工作区可能含原始样本信息。受控项目的对照页和追踪汇总使用别名或摘要，登记文件、快照、版本标签和工作目录仍须按敏感数据管理。不要将整个跟踪目录公开分享。
