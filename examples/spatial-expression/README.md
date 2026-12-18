# 用 Visium 切片复核基因表达

支持经典人类 10x Visium 的单个捕获区和 GRCh37、GRCh38 两种组装。从一张切片查到一个点、相邻点和区域表达，再把统计量作为下游工作流的证据。所有计算在本地完成。Visium HD 的方格、单细胞分割和多切片配准不适用这里的六邻接规则。

## 离线运行一对示例

在仓库根目录运行 `python -m pip install . ./biomount_reference_stats` 安装核心包与配套统计引擎，再使用 Bash。脚本在独立数据目录中构建两次冻结和一份工作区，当前活动发布为 `current`。数据和条码均为合成数据，基因符号仅用于演示。

~~~bash
example=examples/spatial-expression
work=$(mktemp -d)
python "$example/prepare.py" --work "$work"
export BIOMOUNT_MODE=offline BIOMOUNT_DATA_DIR="$work/data"
project="$example/project.json"
section=demo-section
view="$work/workspace"
cat "$view/review/README.md"
cat "$view/snapshots/current/spatial/$section/genes.tsv"
biomount workspace verify "$view" --replay
~~~

用浏览器打开 `$view/snapshots/current/spatial/demo-section/map.html`。切换表达、区域或质控图层，点选条码查看原值。图按全分辨率像素定位，不含组织学底图。切换区域时保留同一图层的色阶。各文件的色阶独立，跨版比较请核对数值。

| 文件 | 内容 |
| --- | --- |
| `summary.md`、`record.json` | 切片范围、版本、输入和表格摘要、可引用的基因统计值 |
| `map.html` | 单文件离线切片图，内含条码、位置、区域与面板计数 |
| `spots.tsv` | 每行一个点，含组织标识、阵列及像素坐标、区域、RNA 质控和面板计数 |
| `regions.tsv` | 各区域的点数、测量覆盖、UMI 和检出基因数中位数 |
| `genes.tsv` | 组织内基因统计、Moran’s I、有效邻接图规模及统计状态 |
| `expression.tsv` | 区域与基因的交叉汇总，空区域名表示未标注 |

基线中 A、B 两点各有 8 个 MBP UMI，当前改为 A、C 两点各 8 个。两版组织内总量都是 16。有效图为 A—B—C—D，Moran’s I 从 1/3 变为 −1。E 零深度，F 未测量，G 在组织外，H 是孤立点。`$work/plan.json` 显示几何结果可复用，基因统计与区域统计需重算。计划描述证据依赖，实际运行仍应核对分析环境与旧产物。

## 五种查询

~~~bash
query_visium() { biomount call --project "$project" "$@" --section "$section"; }
query_visium spatial_qc --view compact
query_visium spatial_spots --gene MBP --bbox 100,50,300,150 --format tsv
query_visium spatial_neighbors --barcode C --gene MBP --format tsv
query_visium spatial_expression --gene MBP --group region --format tsv
query_visium spatial_autocorrelation --gene g1
~~~

- `spatial_qc` 完整 JSON 列出物理切片标识、参考、组织掩膜、区域词表和表达面板。`expression.tissue_qc` 按组织内点汇总。
- `spatial_spots` 可组合 `--barcode`、`--bbox xmin,ymin,xmax,ymax` 和 `--region`。范围包含边界，x 对应全分辨率像素列，y 对应像素行，原点在左上角。
- `spatial_neighbors` 按阵列一阶相邻关系选点，报告像素距离。两个点位工具默认只返回组织内点，可用 `--tissue all` 或 `--tissue out` 切换。
- `spatial_expression` 默认汇总全组织，可指定 `--region west` 或用 `--group region` 分组。省略基因即返回导入的面板。精确特征 ID 优先，重复符号需要改用 ID。缺少矩阵、指定基因或区域时返回 `local_miss`。
- `spatial_autocorrelation` 需要 `--gene`，可用 `--region` 限定子图。请同时读取 `status`、`n`、`edges` 和 `isolates`。

列表查询支持 `--limit`（默认 100，最大 1000）和从 0 起算的 `--offset`。完整 JSON 带 `total_matches` 和 `next_offset`。TSV 输出当前页，需要溯源时加 `--with_provenance`。快照内提供完整 TSV。

运行 `biomount mount ~/bio --project "$project" --background` 后，在 `~/bio/tools/` 下执行同名命令，文件位于 `~/bio/resources/bio/project/visium-demo/spatial/demo-section/`。原生 MCP 的 `tools/list` 按 `nextCursor` 翻页。冻结快照和工作区挂载仅提供只读文件。

## 导入实际切片

按 [section.json](section.json) 替换切片身份、参考发布、坐标系和管线版本。文件相对描述文件定位。`positions` 与 `scalefactors` 必填。区域标注和 `region_vocabulary` 一起提供或一起省略。区域文件使用带表头的 `barcode<TAB>region_id` 两列，每个条码最多一个标签，仅允许组织内点。

导入表达时增加 `expression_genes`，列出 1–64 个特征 ID 或唯一符号。面板上限控制归档和查询体积。质控及分母始终遍历输入矩阵内所有 `Gene Expression` 特征，其他模态不参与。两种格式任选其一。

| 输入 | 在 `files` 中填写 | 依赖 |
| --- | --- | --- |
| 10x Matrix Market | `matrix`、`features`、`barcodes`，均可 gzip | Python 标准库 |
| 10x HDF5 | `matrix_h5` 指向含 `/matrix` 的自包含文件 | 导入端执行 `python -m pip install '.[h5]'` |

矩阵方向是特征 × 条码。使用非负整数原始计数，拒绝重复坐标。两列特征文件视为 RNA，三列文件按第三列选择模态。矩阵条码须唯一并精确匹配位置表，保留 `-1` 等后缀。可导入只覆盖部分点的矩阵。HDF5 有基因组标签时会核对组装。MEX 依赖描述文件的参考声明。请保留原始矩阵，快照只保存输入摘要、全特征质控及面板投影。

在专用数据目录执行以下命令。将 `descriptor`、`project`、`release`、`source_url` 设为描述文件、项目文件、发布标记与公共来源网址。项目 `spatial` 列表须包含切片 ID。重复传入 `--input` 可合并多个捕获区。

~~~bash
biomount --mode offline data import-spatial --input "$descriptor" --release "$release" --source-url "$source_url"
biomount --mode offline data verify spatial-references
biomount --mode offline freeze --project "$project" --store snapshots --use "spatial-references=$release"
~~~

旧发布仅有汇总时，`spatial_qc` 仍可读取。生成点表和交互图需要用新发布标记重新导入。旧快照可校验完整性。若比较规则摘要发生变化，请从两份快照构建新工作区以按当前规则重放。

## SpatialData 和配准坐标

在独立环境安装 `python -m pip install '.[spatialdata]'`。此依赖仅用于导入本地 Zarr 和构造合成对照。以下命令会在新的临时目录生成同一切片的传统 MEX 和 SpatialData 表示。表的行序刻意倒置，`X` 为标准化值，`layers["counts"]` 才是所需计数。

~~~bash
work=$(mktemp -d)
python examples/spatial-expression/spatialdata_demo.py --work "$work/input"
export BIOMOUNT_MODE=offline BIOMOUNT_DATA_DIR="$work/data"
python -m biomount data import-spatial --input "$work/input/spatialdata.json" --release sd1 \
  --source-url https://example.org/synthetic-visium
python -m biomount call spatial_spots --section demo-section --coordinates registered --barcode A --gene MBP --format tsv
python -m biomount call spatial_neighbors --section demo-section --coordinates registered --barcode C --format tsv
~~~

条码 A 的原生像素为 (100, 50)，映射到 `atlas` 后为 (30.25, −12.875) 微米。`--bbox` 和邻点距离使用所选坐标系及其单位。`--coordinates` 默认用原生像素。邻接关系及 Moran’s I 始终基于原生 Visium 阵列，改变仿射矩阵不会改变六边形拓扑。

以生成的 `spatialdata.json` 和 `classic.json` 为模板。两者都可记录 `versions.tissue_mask`、`versions.regions` 和 `versions.image`，指定区域或图像版本时需提供对应的输入。版本标识、内容摘要及区域词表分别保存。配准以齐次列向量 `(x, y, 1)` 表示，x 是图像列，y 是图像行。下列片段可加入传统 Visium 描述。SpatialData 描述应移除 `affine`，由选中圆形点位的命名变换读取。

~~~json
{
  "versions": {"regions": "regions-1", "tissue_mask": "mask-1"},
  "registration": {
    "target": "atlas", "version": "align-1", "units": "micrometer",
    "affine": [[0.3, 0, 0.25], [0, -0.5, 12.125], [0, 0, 1]]
  }
}
~~~

- **输入范围**　`biomount.spatialdata.v1` 支持可信、自包含的本地 Zarr 目录，单个经典 Visium 区域、一个 AnnData 表和一组半径一致的平面圆点。`spatialdata.table` 和 `shapes` 必须与表内链接一致。通过实例 ID 一对一对齐，条码取自观测索引。指定全分辨率原生坐标系的变换必须是恒等变换。若有 `obsm["spatial"]`，坐标必须与圆心一致。不会对图像执行配准，也不处理任意多边形、非线性形变或多切片拼接。
- **测量范围**　`obs` 应有整数 `array_row`、`array_col` 和 `in_tissue`。`counts_layer` 与 `symbol_key` 必填。可通过 `feature_type_key` 区分 RNA、`region_key` 指定组织区域、`measured_key` 标明哪些点实测。省略测量列等同全部实测。未测量点不能有非零计数，实测为零的点保留零深度状态。
- **证据和重算**　`registration.units` 允许 `pixel`、`micrometer` 或 `millimeter`。`coordinates.tsv` 将原生坐标和配准坐标并列。可按 `barcode` [引用单行](../../docs/zh/research-updates.md#按行引用并预先声明规则)。只调整配准时可复用原生表达和拓扑分析，只变更区域成员时重算区域汇总。目标坐标系或单位不兼容时，相关依赖进入人工复核。按语义比较时，改变容器格式和行顺序可以保留一致的统计结果。

## 统计口径与引用

- 未测量保留空值。零深度点计入测量覆盖与中位数。检测率分母仅含 RNA 总 UMI 大于零的点。`mt_fraction` 按 `MT-` 前缀识别线粒体特征，找不到标记或分母为零时留空。
- 单点 CP10K 为该基因 UMI 除以该点 RNA UMI，再乘 10,000。`pooled_cp10k` 先分别加总分子和分母。若矩阵只包含部分基因，指标仅适用于该输入范围。
- 全局 Moran’s I 将 `log1p(CP10K)` 中心化。二元对称权重连接阵列偏移 `(0, ±2)`、`(±1, ±1)`，不跨缺口补边。先筛选组织、区域和正深度点，再移除孤立点。无边、有效点少于 3 个或数值恒定时输出 `null` 及原因。结果为描述统计，未检验显著性。多个点不能替代独立生物学重复。
- `spatial.expression` 绑定面板计数、逐点质控、掩膜和基因统计。`spatial.regional_expression` 检查区域成员、词表和汇总结果。参考系、几何、面板或测量条码集合不兼容时，受影响步骤进入 `review`。只改变行序或压缩方式可复用。

从合成示例基线引用 MBP 的统计量时，使用示例特征 ID `g1`。另一个项目请先核对 `record.json` 中的实际特征 ID。

~~~bash
baseline="$view/snapshots/baseline"
record="spatial/$section/record.json"
biomount evidence read --snapshot "$baseline" --read-set "$work/reads.json" --pointer /gene_stats/g1/moran_i "$record"
biomount evidence cite --snapshot "$baseline" --read-set "$work/reads.json" --pointer /gene_stats/g1/moran_i --claim mbp "$record"
biomount evidence verify-reads --snapshot "$baseline" --read-set "$work/reads.json"
~~~

受控切片在项目中声明 `"sample_derived":["spatial"]`。完整快照、地图、TSV、读集和查询输出均须按原访问权限管理。普通浏览不会自动登记引用。脱敏冻结省略空间记录及全部切片视图。
