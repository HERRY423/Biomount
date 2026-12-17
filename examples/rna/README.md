# 在 MCPFS 里复核转录组、单细胞和通路结果

适用于已完成定量的人类 GRCh37 或 GRCh38 基因计数。输入原始整数计数和样本设计，单细胞数据还需提供条码注释。所有查询都读取本地版本。基础功能仅用 Python 标准库。HDF5 导入需安装 `biomount[h5]`。

## 先跑一次双版本复核

在已安装 Biomount 的仓库根目录运行。若在解压的交付包中使用，把 `example` 设为 `example` 目录。脚本在独立目录中导入两次、冻结、构建工作区、回放并生成重跑计划。名称、注释、条码、基因集和计数均为合成数据。

~~~bash
example=examples/rna
work=$(mktemp -d)
python "$example/prepare.py" --work "$work"
export BIOMOUNT_MODE=offline BIOMOUNT_DATA_DIR="$work/data"
project="$example/project.json"
view="$work/workspace"
biomount workspace verify "$view" --replay
cat "$view/review/README.md"
cat "$view/review/by-entity/transcriptome-synthetic-cells-01.md"
cat "$view/snapshots/current/transcriptome/cells-demo/summary.md"
cat "$work/plan.json"
~~~

两版单细胞研究的 `module-one` 都含四个成员。把 `g04` 换成 `g09` 后，Alpha 上调命中从 4/4 变为 3/4，BH q 从约 0.00606 变成 0.20。`module-two` 的下调命中在两版均为 4/4，原始 p 值保持不变，联合校正后的 q 从约 0.00606 变成约 0.0121。这解释了为何应重新校正该组内的全部受检通路。`review/queue.tsv` 标出 `rna.gene_sets` 和 `rna.enrichment`。按 [dependencies.json](dependencies.json)，`cell-pathways` 和 `pathway-plot` 需要重跑，其余四步复用。示例默认完整计算新发布。工作流计划描述下游任务的复用范围，执行前仍需核对旧产物与分析环境。

## 读表和查询

~~~bash
biomount call --project "$project" rna_qc --study cells-demo --view compact
biomount call --project "$project" rna_expression --study bulk-demo --gene f01 --format tsv
biomount call --project "$project" scrna_cells --study cells-demo --barcode bad01 --format tsv
biomount call --project "$project" scrna_composition --study cells-demo --donor_id d10 --format tsv
biomount call --project "$project" rna_expression --study cells-demo --cell_type Alpha --gene SYN01 --format tsv
biomount call --project "$project" rna_differential --study cells-demo --gene f01 --format tsv
biomount call --project "$project" pathway_enrichment --study cells-demo --cell_type Alpha --pathway module-one --direction up --format tsv
~~~

运行 `biomount mount ~/bio --project "$project" --background` 后，`~/bio/tools/` 提供同名可执行命令，使用 `--study` 选择项目内研究。`~/bio/resources/bio/project/rna-demo/transcriptome/` 下有两个目录。快照和工作区挂载提供只读文件。表格查询按 `--limit` 和 `--offset` 分页，默认 100 行，最大 1,000 行。完整 JSON 给出 `total_matches` 和 `next_offset`。`--format tsv` 只返回当前页，下面的目录提供全表。`--gene` 精确匹配特征 ID，其次匹配唯一符号。

| 每个研究目录中的文件 | 复核内容 |
| --- | --- |
| `summary.md`、`record.json` | 供体数和检验限制、输入及图表 SHA-256、方法、发布和来源 |
| `samples.tsv`、`cells.tsv`、`qc.svg` | 每样本输入与保留量、逐条码状态、检测深度与线粒体占比 |
| `features.tsv`、`libraries.tsv`、`counts.tsv` | 特征与基因映射、各供体分组及原始汇总计数。用 `library_id` 连接宽矩阵 |
| `differential.tsv`、`differential.svg` | 受检及未检验特征、效应与不确定性。图按标签顺序画前六个受检分组，虚线标出零效应与 q = 0.05，点大小表示附近观测密度 |
| `gene_sets.tsv`、`background.tsv` | 去重成员、各分组候选背景、实际可检验标记和入选方向 |
| `enrichment.tsv`、`enrichment.svg` | 完整通路统计及命中 ID，图按 q 值展示最多 16 条有命中的结果 |
| `ranks.tsv`、`gsea.tsv`、`gsea.svg` | 各组基因顺序和分数、每条通路的 ES、NES、p、组内 BH q 和核心基因。图按组展示最多 8 列和 24 条通路 |
| `recipe.json`、`members.tsv`、`pathways.gmt` | 采用派生配方时的发布锁定、支持成员关系的证据和所用 GMT |
| `methods.tsv`、`leave-one-out.tsv`、`stability.tsv` | 启用稳健性检查时各次拟合及按特征汇总的方向、参检和过线次数 |
| `interactions.tsv`、`interaction-ranks.tsv`、`interaction-gsea.tsv` | 细胞类型交互的效应、排序和通路检验。后两表需开启交互 GSEA |

未设置的分析保留表头。`local_miss` 表示缺少该类数据或没有匹配的条目。缺失组没有计数，实测未检出的基因保留 0。快照保存汇总计数与逐细胞质控，不内嵌原始逐细胞表达矩阵、GTF 或完整源文件。重新定量或改阈值需保留外部输入。

## 导入自己的研究

复制 [bulk.json](bulk.json) 或 [cells.json](cells.json)。`id` 使用小写 ASCII 字母、数字和连字符。`study_identity.namespace` 与 `accession` 共同定位同一研究，跨版本保持稳定。`reference` 声明组装、注释名和发布，`pipeline_version` 标识生成输入的流程。`files` 使用描述文件所在树内的相对路径。文本可用 gzip 压缩，TSV 为 UTF-8 纯文本。各表的表头和列顺序按示例填写。ID 区分大小写，避免首尾空格和分号。

| 输入 | 约定 |
| --- | --- |
| `samples` | [样本表](samples.tsv)的 `sample_id donor_id condition` 三列，可追加 `batch`。同供体同条件的多份样本按技术重复合并 |
| `counts` | [特征 × 样本](bulk-counts.tsv)或[特征 × 条码](cells-counts.tsv)，前两列 `feature_id symbol`。其余列和元数据精确匹配。只接受非负整数，不能从整数外观判断是否曾被归一化 |
| 替代计数输入 | 将 `counts` 换成 `matrix`、`features`、`barcodes` 三个 10x MEX 文件，或单个 `matrix_h5`。只汇总 Gene Expression。导入会检查坐标、重复项和维度，保留稀疏读取 |
| `cells` 与 `cell_vocabulary` | 矩阵文件的单细胞输入需提供[条码表](cells.tsv)每行 `barcode sample_id cell_type`。输入的细胞类型或簇标签需声明词表名与版本。多样本须先保证条码全局唯一 |
| `gtf` | 可选。记录原文件和统一换行后的注释摘要，检查基本列与 `gene_id` 属性。组装、注释与计数的一致性仍须从上游记录核对 |
| `id_map` 与 `mapping` | 可选。[一对一映射](map.tsv)连接 `feature_id gene_id`，提供名称和发布。允许部分映射，未映射特征保留差异结果并从通路分析中排除。省略时直接按特征 ID 匹配 |
| `gmt` 与 `gene_sets` | 可选。每行依次为唯一通路名、描述和成员基因 ID，制表符分隔，见 [baseline.gmt](baseline.gmt)。提供名称与发布。同一个通路的重复成员只计一次 |
| `pathway_recipe` | 可替代手工 GMT 和 `gene_sets`，从本地安装的 Reactome 或 GO 注释与 Ensembl 映射生成基因集。见[配方与更新复核](../../docs/zh/research-updates.md) |
| `background` | 可选。[单列 gene_id 表](background.tsv)限定候选背景，必须是已测量且成功映射的基因。省略时从所有已映射基因开始 |

以下命令可直接用示例执行。改用真实数据时，请在新建的受控目录中替换描述文件、项目、发布号和来源。`--source-url` 仅登记公开出处，不访问该网址，不要包含凭据或样本标识。一次导入可多次指定 `--input` 组成同一发布。同名发布不可覆盖。

~~~bash
biomount data import-rna --release study-v1 --input "$example/bulk.json" --input "$example/cells.json" \
  --source-url https://example.org/synthetic-rna
biomount data verify rna-studies
biomount freeze --project "$project" --store "$work/store" --use rna-studies=study-v1
~~~

项目的 `transcriptomes` 为研究 ID 数组。省略 `sample_derived` 时，含 RNA 的项目默认为样本衍生项目。对真实受控样本使用 `"privacy": "offline"` 和 `"sample_derived": ["transcriptomes"]`，并将其他敏感数据类别一并列入。[示例项目](project.json)显式使用空数组，仅适用于合成或已核准公开的数据。受控项目的复核索引隐藏标识和值，原快照仍有样本数据。`freeze --redact-sample` 省略整个 RNA 目录。

## 原生模型和单细胞对象

`Rscript` 必须能在导入进程的 PATH 中找到。按需安装 Bioconductor 的 `DESeq2` 或 `edgeR`，读取 Seurat 对象需要 `SeuratObject` 5 和 `Matrix`。H5AD 可用 `python -m pip install 'biomount[anndata]'` 安装读取依赖。所有脚本随 wheel 分发，使用固定的 R 入口，不求值用户表达式。依赖只用于导入。缺失依赖或拟合失败会中止发布并保留原活动版本。

在 `bulk.json` 或 `cells.json` 中修改以下字段，保留项目身份、参考和文件配置。`numerator` 对应模型中的目标条件，`denominator` 是参考条件。配对研究设 `paired` 为 true。

~~~json
{
  "contrast": {
    "engine": "DESeq2", "numerator": "B", "denominator": "A",
    "paired": false, "min_donors": 3, "min_total": 10
  },
  "gsea": {"min_size": 10, "max_size": 500, "permutations": 999, "seed": 0}
}
~~~

| 引擎 | 归一化与模型 | 差异表和排序 |
| --- | --- | --- |
| `DESeq2` | `poscounts` 大小因子，负二项广义线性模型，Wald 检验。设 `independentFiltering=FALSE`，保留软件的离群值处理 | `log2_fold_change`、`se`、有符号 Wald 统计量。用 Wald 统计量排序 |
| `edgeR` | 过滤后用 TMM、`estimateDisp`、`glmQLFit` 和 `glmQLFTest` | `log2_fold_change` 和非负准似然 F，`se` 留空。按效应方向乘以 √F 排序 |
| `permutation` | 默认方法，详见下文 | `delta_log2_cpm` 即排序分数。模型专用列留空 |

原生模型采用 `~ arm` 或 `~ donor + arm`。有批次列时，显式设置 `adjust_batch: true` 才会调整多个批次。分组内有多个批次时加入 `batch` 主效应。合并后的技术重复跨批次、矩阵秩不足、无残差自由度或过滤后空文库会阻止检验。`record.json` 记录软件版本、脚本摘要、实际公式、拟合方式、每个文库的归一化因子和组级摘要。连续协变量、随机效应和计数模型中的交互项需另外建模。下文的交互检验使用供体级置换。

单细胞对象可直接代替 `samples`、`cells` 和计数矩阵三类输入。保留 `cell_vocabulary`，需要通路分析时提供手工 GMT 或派生配方。下面给出一个 H5AD 配置片段。

~~~json
{
  "files": {"h5ad": "study.h5ad", "gmt": "pathways.gmt"},
  "object": {
    "layer": "counts", "symbol": "gene_symbol",
    "sample_id": "sample", "donor_id": "patient", "condition": "arm",
    "cell_type": "annotation", "batch": "library_batch"
  }
}
~~~

- H5AD 默认读取 `layers["counts"]`。只有明确指定 `"layer": "X"` 才使用 X。按 `obs_names` 和 `var_names` 对齐，可指定 `var` 的符号列。按块读取稠密、CSR 或 CSC 层，稀疏输入保留稀疏形式。内存仍需容纳元数据、稀疏指针、供体汇总和结果表。Seurat 在 R 中加载对象。
- Seurat 使用 `"seurat_rds": "study.rds"` 替换 `h5ad`，移除 `layer` 和 `symbol`，可指定 `"assay": "RNA"`。要求该 assay 有唯一的 `counts` 原始层，行名用作特征 ID 与符号，细胞顺序与元数据一致。分层对象先在上游合并。仅使用来源可信、自包含的本地对象。
- 元数据字段默认与目标列同名，`batch` 仅在映射中声明后读取。单个样本须有一致的供体、条件和批次。导入拒绝缺失标签、负数、小数和非有限计数。整数外观无法证明数据来自原始计数。`input_sha256`、`input_adapter` 分别记录原对象摘要及读取选项。

## 统计解释

1. **质控和覆盖**。单细胞输入应先完成适合该实验的双细胞、环境 RNA 评估和注释。导入仅检查已有计数和标签。默认 `min_counts`、`min_genes`、`min_cells` 都为 1，未启用线粒体阈值。先查看本研究的分布，再决定是否调整。`max_mt_fraction` 为 0 到 1 的比例，分子使用 `MT-` 前缀的符号。缺少相关特征时占比未定义，不能启用该过滤。细胞比例的分母是该供体同一条件下所有通过质控的细胞。`min_cells` 只影响分组能否参检。
2. **独立重复**。每个供体、条件和细胞类型的原始计数求和，按该组全部基因计数计算 CPM。`contrast` 可省略，省略时只做描述性汇总。比较须指定 `numerator`、`denominator` 和布尔值 `paired`。配对设计只保留两侧都有覆盖的供体。`min_donors` 默认 3，最低 2。未配对却重复使用供体、未调整多批次、供体数不足分别记录 `repeated_donor`、`multiple_batches`、`insufficient_donors`，不产生 p 值。
3. **探索性差异表达**。以 `min_total` 筛选参检供体合计的原始计数，默认至少 1。效应为分子组减分母组的 log₂(1 + CPM) 均值差。`se` 为独立组均值差或配对差均值的标准误。以绝对均值差做双侧检验，要求标签在相应设计下可交换。最多 4,096 种分配时穷举，配对时仅在供体内互换。更大设计用固定种子 0 抽样 4,095 次，p = (极端次数 + 1) / 4,096。各细胞类型内分别做 BH 校正。小样本 p 值分辨率有限，文库组成变化也可能影响 CPM。需要按批次调整时，可按上文选用原生计数模型。
4. **方向性过度代表分析**。候选背景再与本组实际受检且成功映射的基因取交集。`selection.max_q` 默认 0.05，`selection.min_delta` 默认 0，按非零效应正负分开。对每个集合使用超几何上尾，在每个分组内联合校正上下调两方向。背景有交集但零命中时 p = 1。`no_overlap`、`no_background` 保留空 p 和 q。基因集富集不能证明通路被激活或抑制。`pathways` 仍是独立的 UniProt 到 Reactome 成员查询。

### 细胞类型内的预排序 GSEA

配置 `gsea` 和版本化基因集后运行，接受手工 GMT 或派生配方。排序纳入背景内全部成功检验、一对一映射的基因，独立于 ORA 的 `selection` 阈值。按统计量降序、基因 ID 升序处理并列。默认集合交集大小为 10 到 500，合成小例子使用 2 到 10。加权游走按绝对分数分配命中权重，权重和为零时均分。正向核心为到达最大值前的命中，负向核心为最小值后的命中。正负极值对称时记 ES 和 NES 为 0、p 为 1。

每种大小在同一组内共享零分布。组合数不超过 `permutations` 时穷举，否则按固定种子等概率抽取同大小集合，样本 p 值的分子和分母加一。NES 使用同号零分布的平均绝对值，p 使用同号尾概率。缺少同号样本、全部同分、没有交集或覆盖整个背景时保留原因。`q_value` 为该组所有已检验集合的 BH 校正值。这里不估计经典 GSEA 的跨集合经验 FDR。基因集置换不能保留样本内基因相关结构，少量供体时需格外谨慎。某组显著且另一组不显著，仍需交互检验才能支持两组差异。

~~~bash
python "$example/impact_demo.py" --work "$work/tracking"
BIOMOUNT_DATA_DIR="$work/tracking/data" biomount call pathway_enrichment --study cells-demo --cell_type Alpha --method gsea --format tsv
BIOMOUNT_DATA_DIR="$work/tracking/data" biomount impact trace --name rna --claim alpha-pathways
~~~

示例中第一个变化只影响 Alpha 的计数，第二个变化只替换 GMT 成员，最后回到原发布。`data import-rna --reuse 旧发布号` 仍会核对源文件、质控及汇总计数。输入指纹一致时可复用供体拟合、整组结果和未改变的 ORA 或 GSEA 原始检验。家族变化后重新计算受影响的 BH 校正。`impact.json` 给出细胞类型选择器、下游结论和产物依赖示例。

## 稳健性和细胞类型交互

在已有单细胞研究描述中合并以下字段，将 A、B 和细胞类型替换为实际标签。独立的 bulk 研究可单独启用 `sensitivity`。若只需逐供体检查，可省略 `methods`。请求原生模型需要本节上方说明的 R 包。

~~~json
{
  "contrast": {"numerator": "B", "denominator": "A", "paired": true, "engine": "DESeq2", "min_donors": 3, "min_total": 10},
  "sensitivity": {"methods": ["DESeq2", "edgeR"], "leave_one_donor_out": true, "max_q": 0.05},
  "interactions": {"pairs": [{"id": "a-b", "left": "Alpha", "right": "Beta"}], "gsea": true},
  "gsea": {"min_size": 10, "max_size": 500, "permutations": 999, "seed": 9}
}
~~~

**稳健性。** 主方法始终包含在内。每种方法先使用全部可用供体，再依次去掉整位供体。配对设计同时移走两侧，独立组设计只移走该供体所在一侧。每次重新检查覆盖、最低计数、设计和可检验性，在当次拟合的细胞类型内做 BH。改 `max_q` 只改变判定，配合 `--reuse` 可以保留相同输入的拟合。不同方法的效应量尺度在 `effect_scale` 中给出，不跨方法取均值或合并 p。

读 `stability.tsv` 时先看 `tested/fits`。`shared_significant` 要求所有完整数据拟合都满足阈值。`direction_retained` 和 `significance_retained` 分别要求每次拟合都与主分析同号、每次都满足阈值。缺测时这两个字段留空，查看 `leave-one-out.tsv` 中的具体原因。留一结果高度相关，不能当作独立重复。

**交互。** 在同一供体同一条件内计算左、右两类的 log₂(1 + CPM) 差，再取分子条件与分母条件的差。正值表示左类相对右类的条件效应更大。两类都要在入选供体上达到 `min_total`。配对时要求供体的四个组合都有覆盖，交换在供体内进行。未配对时使用独立供体置换。批次与条件完全重合、需多批次调整或重复不足时报告原因。原生模型的 `adjust_batch` 不能为交互检验消除混杂。

交互基因检验在全部可检验的“比较 × 特征”内联合校正。`interactions.gsea` 还需要研究的 `gsea` 参数和基因集，按交互效应排序，在全部可检验的“比较 × 通路”内另做一次联合校正。新增比较可能改变其他比较的 q。两个分析均供探索，需考虑置换假设、供体数和检验分辨率。

下例只需标准库，使用非配对的合成计数、置换检验和小基因集。先运行 30 种受控变更与全量重算对照，再选回初始发布查看结果。在单独 shell 中运行，避免改变其他示例的数据目录。

~~~bash
work=$(mktemp -d)
python examples/rna/reuse_audit.py --work "$work/check"
export BIOMOUNT_MODE=offline BIOMOUNT_DATA_DIR="$work/check/data"
python -m biomount data use rna-studies base
python -m biomount call rna_differential --study cells-demo --analysis stability --genes '["f01","SYN02"]' --format tsv
python -m biomount call rna_differential --study cells-demo --analysis leave-one-out --omitted_donor d01 --gene f01 --format tsv
python -m biomount call rna_differential --study cells-demo --analysis interactions --comparison a-b --gene f01 --format tsv
python -m biomount call pathway_enrichment --study cells-demo --method interaction-gsea --comparison a-b --format tsv
~~~

`--analysis` 还接受 `primary` 和 `methods`。`rna_expression`、`rna_differential` 可用 `--genes` 一次指定 1 到 256 个不重复的特征 ID 或唯一符号，与 `--gene` 互斥。结果按原表顺序分页。新导入的发布使用带特征索引的列式压缩分块，仍可读取旧发布和导出完整 TSV。

## 公开数据交叉核验

[多供体、留一、负对照和错误复用核验](validation.md)给出固定输入、执行方法、预期值和结论边界。

[public_check.py](public_check.py) 仅用于验证。另备 Python 环境安装 Biomount、`rdata==1.1.0`、NumPy 和 SciPy 1.11 以上。下载 [Bioconductor airway](https://github.com/bioc/airway/blob/devel/data/airway.RData) 和 [SeuratObject pbmc_small](https://github.com/satijalab/seurat-object/blob/main/data/pbmc_small.rda) 原始 R 对象后在本地执行。脚本固定两份 R 对象的 SHA-256，若上游更新会停止。校验输出含转换后的原始计数，请遵循原数据的许可和引用要求。

~~~bash
python "$example/public_check.py" --airway airway.RData --pbmc pbmc_small.rda --work "$work/public-check"
~~~

安装上述 R 和 AnnData 依赖后，用 `native_check.py` 替换 `public_check.py` 并指定新目录。脚本在核验公开对象摘要后，用[独立 R 代码](reference.R)核对每个受检基因的效应、统计量、p 和 q，再核对 Seurat、H5AD 和 MEX 的全部研究视图。PBMC 只有一个供体，只用于读取和汇总验证。

- [Himes 等，2014，GSE52778](https://pubmed.ncbi.nlm.nih.gov/24926665/) 的 airway 1.35.0 为 4 个细胞系、8 个样本。[定量说明](https://github.com/bioc/airway/blob/devel/vignettes/airway.Rmd)使用 GRCh37 和 Ensembl 75。脚本独立复算效应、标准误、全部 16 种配对置换和 BH 校正。
- [SeuratObject 的 PBMC 子集](https://github.com/satijalab/seurat-object/blob/main/man/pbmc_small.Rd)含 230 个特征、80 个细胞。用已有三个簇检查稀疏矩阵汇总。参考组装按原始 10x PBMC 3k 版本假定为 GRCh37，计算只用原始计数与簇标签。单供体不做条件间差异检验。
- 另用 SciPy 的超几何生存函数和 BH 校正核对三个合成文件中的 30 个通路检验。这里验证数值和证据追溯，没有从合成数据推断生物学结论。
