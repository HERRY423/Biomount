# 空间组学版本复核与工作流

本例以传统 10x Visium 的一个 capture area 为单位，跟踪参考包、切片坐标系、组织掩膜和可选的区域标注。四点离线对照用于测试调度逻辑。公开人脑皮层切片用于独立核对位置表解析与科学等价性。

如需逐点查询、表达矩阵、交互图或空间自相关，见[空间转录组工具与离线样例](../spatial-expression/README.md)。

## 运行离线对照

在仓库根目录安装 Biomount。Nextflow 与 Snakemake 可分别安装在执行节点，两者都通过 PATH 上的 `biomount` 读取证据。本例实测 Nextflow 25.10.4、Java 21 和 Snakemake 9.13.7。下面的 shell 命令使用 jq。

```bash
python -m pip install . ./biomount_reference_stats
example=examples/spatial-workflow
python "$example/prepare.py" --work /tmp/spatial-mask --case mask > /tmp/spatial-mask.json
view=$(jq -r .workspace /tmp/spatial-mask.json)
reads=$(jq -r .reads /tmp/spatial-mask.json)
deps=$(jq -r .dependencies /tmp/spatial-mask.json)

biomount workspace verify "$view" --replay
biomount workflow plan --workspace "$view" --dependencies "$deps" --read-set "$reads"

NXF_OFFLINE=true nextflow run "$example/main.nf" \
  --workspace "$view" --dependencies "$deps" --reads "$reads" --outdir /tmp/results-nf
snakemake --cores 2 --snakefile "$example/Snakefile" --config \
  workspace="$view" dependencies="$deps" reads="$reads" outdir=/tmp/results-smk
```

| 对照 | 输入变化 | 预期执行 |
| --- | --- | --- |
| `mask` | 同一切片增加一个组织内点，2 → 3 | 重算 `mask-qc` 和依赖它的 `section-summary`。几何与参考系结果可复用 |
| `swap` | B 点移出组织，C 点移入，点数仍为 2 | 掩膜摘要改变，重算 `mask-qc` 与 `section-summary`，几何与参考系可复用 |
| `frame` | 像素数值相同，坐标系标识改变 | 执行 `frame-check`，几何、点数及其下游进入人工复核 |
| `repack` | 相同位置表按相反行序导入新发布 | 可比字段全部复用，产生新版本的计划 |

四个对照都没有提供区域标注，因此 `region-review` 始终为 `review`。每份计划输出到 `<outdir>/<plan_id>/plan.json`。只有 `rerun` 步骤输出 `steps/<step>.json`。产物记录当前快照、实际读出的值、漂移条目及已完成父步骤的结果摘要。添加 Nextflow 的 `-resume` 或再次运行相同的 Snakemake 命令可以复用已生成的结果。

两种引擎共用同一份断网验收脚本。它覆盖上表四种情况、父步骤依赖、恢复执行和逐步回执核验。

```bash
python tests/spatial_workflow_smoke.py --engine nextflow --work /tmp/nf-acceptance
python tests/spatial_workflow_smoke.py --engine snakemake --work /tmp/smk-acceptance
```

## 核对运行回执

上面的脚本在每个案例的 `run/` 下生成 `run.json` 和 `steps.tsv`。这里的作业只提取证据，因此返回步骤显示 `evidence_checked`。对自己的 Snakemake 运行，可在上文命令成功结束后执行下例。一次使用一个计划目录，`--out` 必须是新目录。

~~~bash
plan_id=$(biomount workflow plan --workspace "$view" --dependencies "$deps" --read-set "$reads" | jq -r .plan_id)
result="/tmp/results-smk/$plan_id"
biomount workflow capture --workspace "$view" --dependencies "$deps" --read-set "$reads" \
  --plan "$result/plan.json" --steps-dir "$result/steps" \
  --engine snakemake --engine-version "$(snakemake --version)" --program "$example/Snakefile" \
  --out "$result/receipt"
biomount workflow verify-run --workspace "$view" --run "$result/receipt" --program "$example/Snakefile"
cat "$result/receipt/steps.tsv"
~~~

接入 Nextflow 时改用对应的结果目录、引擎与版本，并将 `--program` 指向 `main.nf`。若步骤还生成了图表，在依赖中声明 `outputs`，并显式提供 `--artifacts-root` 和 `--artifact 步骤名=相对文件名`。参见[带新图的回执与移交包](../../docs/zh/research-updates.md#回收产物并离线移交)。每个回执绑定实际计划和父步骤结果，程序摘要与调用者报告的退出状态仍需对照独立运行日志。

## 导入自己的空间参考

保存一个 UTF-8 JSON 描述文件。相对文件路径以描述文件所在目录为基准。`id` 是项目目录名。`section_identity` 由跨发布稳定的集合与**物理切片**编号组成。组织条码可在多个载玻片上重复。两次采集必须来自同一物理切片才能逐点比较。

```json
{
  "format": "biomount.visium.v1",
  "id": "section-151673",
  "section_identity": {"namespace": "LieberInstitute/HumanPilot", "accession": "151673"},
  "assembly": "GRCh38",
  "reference": {"assembly": "GRCh38", "name": "GRCh38", "release": "3.0.0"},
  "frame": "humanpilot-151673-fullres",
  "pipeline_version": "4509.7.5",
  "files": {"positions": "tissue_positions_list.txt", "scalefactors": "scalefactors_json.json"}
}
```

`positions` 接受六列的传统 Visium 位置表，带或不带标准表头，支持 gzip。列序为 barcode、组织标志、阵列行、阵列列、全分辨率像素行、全分辨率像素列。内部统一成左上角原点，x 向右、y 向下。每个条码和阵列位置须唯一。全切片统计同时保留点数、条码集合摘要、几何摘要、掩膜摘要和像素边界，所以数目相同的掩膜互换也能检测。

可选 `files.reference_fasta`、`reference_gtf`、`fullres_image` 绑定实际文件的 SHA-256。只有版本标签时，参考与坐标系的身份依据是导入方声明。未知参考发布用 JSON `null` 表示，此时需要 FASTA 与 GTF 两个指纹才可确认参考身份。区域标注由可选的 `files.regions` 和 `region_vocabulary` 共同声明。前者是两列 `barcode<TAB>region_id` 的 TSV，后者包含 `name` 和 `release`。区域计数按已标注组织点计算，可通过 `annotated_spots` 检查标注覆盖。

```bash
biomount data import-spatial --release "$TAG" --source-url "$PUBLIC_SOURCE_URL" --input section.json
biomount data verify spatial-references
biomount --mode offline freeze --project study.json --store snapshots --use "spatial-references=$TAG"
biomount recheck "$BASELINE" --against current --use "spatial-references=$NEXT_TAG" --out recheck-report
```

在项目 JSON 中加入 `"spatial":["section-151673"]`，并设置对应参考组装。受控样本加入 `"sample_derived":["spatial"]`。同一发布可重复传入 `--input` 加入多个切片。完整快照保存规范化的局部来源记录、各输入文件的摘要及来源网址。原始大图和参考文件由来源数据存储保管。样本脱敏冻结会省略空间记录。完整双版本工作区包含两份源快照，适合存放在与源数据具有相同访问控制的目录中。

## 双版本工作区与证据读取

```bash
biomount workspace build --baseline "$BASELINE" --current "$CURRENT" --out review
id=$(biomount workspace verify review --replay)
biomount read --workspace review diff/report.md
biomount mount ~/bio --workspace review --background
root="$HOME/bio/resources/bio/workspace/$id"
cat "$root/review/README.md"
awk -F '\t' 'NR==1 || $5=="spatial.tissue_mask"' "$root/review/queue.tsv" | cut -f1-10
cat "$root/diff/changed.tsv"
diff "$root/snapshots/baseline/spatial/section-151673/record.json" \
     "$root/snapshots/current/spatial/section-151673/record.json"
```

`workspace.json` 绑定两个快照、比较规则对应的漂移 ID 和各视图的摘要。`review/by-entity/index.tsv` 可按物理切片身份查到两版上下文。`review/coverage.tsv` 区分两侧均缺失、新丢失、新增覆盖和其他不可比项。坐标系冲突导致的不可比与缺少原数据分别展示。原来的 `diff/` 索引继续可用。已发布目录保持不可变，下一对快照使用新目录。`workspace verify --expect ID` 可核对预期标识，`--replay` 用本机规则复算。原生 MCP 使用 `biomount serve --workspace review` 和 `bio://workspace/<id>/review/README.md`。详见[研究者复核指南](../../docs/zh/evidence-workspace.md)。

```bash
record=spatial/section-151673/record.json
biomount evidence read --snapshot "$BASELINE" --read-set reads.json --pointer /tissue_spots "$record"
biomount evidence cite --snapshot "$BASELINE" --read-set reads.json --claim tissue-count --pointer /tissue_spots "$record"
biomount evidence verify-reads --snapshot "$BASELINE" --read-set reads.json
```

读取记录绑定快照、组装、实体、数据发布、记录摘要、JSON Pointer、实际字节区间和交付边界。省略 Pointer 时区间作用于原文件。指定 Pointer 时区间作用于该值的 UTF-8 JSON 表示。CLI 记录 stdout 成功刷新，程序化消费者可调用 `ReadSet.deliver` 并在确实接收后返回字节数。读取失败或中断只增加获取次数。同一交付边界的分段可以合并，覆盖整个选区后才可登记引用。读取记录是本地驱动的回执，普通 POSIX 读取和 FUSE 缓存命中由消费方自行记录。

进行模型评测时，可从 `benchmarks.model_trial` 结果中取出 `read_set` 对象直接传给 `workflow plan --read-set`。规划器按该驱动的 Unicode 区间重新核对已发送文本、快照字节和得到模型 API 响应的回合。只有受支持且完整送达的引用可成为依赖。CLI 输出刷新和模型 API 确认各自保留独立的交付边界。

## 接入分析步骤

`dependencies.json` 用 `record`、`entity` 或 `claim` 选择证据，用 `field` 匹配 `diff/drift.json` 中的 `evidence`。可选 `stratum` 用于限制 gnomAD 分层，`material_only: true` 按项目规则筛选数值变化，仍核对频率质控与判定规则。详见[证据选择和频率依赖](../../docs/zh/recheck.md#工作流如何选择证据)。`after` 声明上游步骤，可直接接入现有分析 DAG。规则缺失、身份歧义、区域词表或坐标系不相容时，`review` 会沿下游传播。每次规划都会重放比较并验证基线引用。

示例提取当前证据值并保存来源。Snakemake 为受影响的步骤创建独立作业。Nextflow 将互不依赖的组并行提交，在组内按拓扑顺序执行。接入实验室的比对、分割或差异分析时，使用计划中的 `rerun` 步骤选择已有规则或 process，并将对应工作区与计划作为输入。

## 复核公开人脑皮层切片

HumanPilot 的 DLPFC 切片 151673 发布了位置表、缩放参数和 Space Ranger 汇总。网页报告的参考为 GRCh38-3.0.0，pipeline 字段原值为 4509.7.5。重放脚本固定仓库修订号并核对三份输入的 SHA-256。[HumanPilot 切片来源](https://github.com/LieberInstitute/HumanPilot/tree/044446d6bd8fc154aa74f7be62ec67effb1ec376/10X/151673)

```bash
src=/tmp/humanpilot-151673
mkdir -p "$src"
url=https://raw.githubusercontent.com/LieberInstitute/HumanPilot/044446d6bd8fc154aa74f7be62ec67effb1ec376/10X/151673
for f in tissue_positions_list.txt scalefactors_json.json metrics_summary_csv.csv; do
  curl -fsSL "$url/$f" -o "$src/$f"
done
python examples/spatial-workflow/humanpilot.py --source "$src" --work /tmp/humanpilot-review
```

实测得到 4,992 个阵列点，其中 3,639 个在组织内，与发布表的 `Estimated Number of Spots` 一致。全分辨率 x 范围为 2,745–11,555，y 范围为 2,427–11,715。脚本用同一切片构造第二份编码对照，调整行序并添加标准表头。两次冻结的归档不同，证据摘要相同，九项均为 `VERSION_ONLY`。这个对照验证同一份观察的重包装，生物学效应需要独立实验数据评估。
