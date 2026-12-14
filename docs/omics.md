# 离线导入单细胞计数与构建空间点图

`bm admin omics` 提供两个独立入口。RNA 入口把选定模态、计数层和必要的注释列导出为已有导入器能读取的 H5AD。空间入口从点表、坐标及配准记录生成邻接边。两者只写新的本地目录，不会安装数据发布版或改变默认分析方法。

请只处理可信、静止、未经并发写入的本地数据。描述文件使用 UTF-8 JSON，文件路径相对于描述文件的目录，不允许向上跳转、符号链接或远程地址。输入输出目录需分离，输出父目录需已存在。结果含细胞 ID、供体元数据或坐标，请保留在授权环境内。

## 单细胞计数

使用 `biomount[omics]` 安装支持 Zarr v3 的 AnnData、Zarr、h5py 与 SciPy。MuData 路径通过 h5py 直接读取指定的 AnnData 子组，生产环境无需安装 mudata。测试使用 AnnData 0.12.19、Zarr 3.4.2 和 MuData 0.4.2 实际写出的数据。

将以下描述保存为 `cells.json`，按实际来源调整人类参考版本、细胞词表和列名。

```json
{
  "format": "biomount.rna.v1",
  "id": "cells",
  "assay": "single-cell",
  "study_identity": {"namespace": "local", "accession": "cells-001"},
  "reference": {"assembly": "GRCh38", "name": "GENCODE", "release": "46"},
  "pipeline_version": "1",
  "cell_vocabulary": {"name": "study-labels", "release": "1"},
  "files": {"zarr": "cells.zarr"},
  "object": {"layer": "counts", "sample_id": "sample", "symbol": "gene_symbol"}
}
```

```sh
bm admin omics rna cells.json --out selected-rna
bm admin omics verify cells.json --out selected-rna --expect "$RNA_MANIFEST_SHA256"
```

- `files` 只选一个本地 AnnData v3 目录或一个 MuData 文件。对 MuData 改用 `"files": {"h5mu": "cells.h5mu"}`，在 `object` 加入 `"modality": "rna"`。只读 `mod/rna` 内的注释与计数，按该模态本身的细胞顺序输出。不会从全局 obs 猜测映射，也不合并其他模态。
- `object.layer` 必填，取 `X` 或 layers 下的单一键。支持 dense、CSR、CSC。仅接受非负整数计数，拒绝非有限值、重复稀疏坐标和无效索引。整数检查无法确认计数的实验来源，请核查原始数据的处理历史。
- 默认要求 obs 中有 `sample_id`、`donor_id`、`condition`、`cell_type`。可在 object 中逐列指定原名。可选 `batch` 对应 obs，`symbol` 对应 var。未指定 symbol 时沿用特征 ID。需有唯一行列 ID，样本内部的供体、条件及批次需一致。
- 结果为 `counts.h5ad`、`study.json` 和 `manifest.json`。选定层写入 X，保持原稀疏方向，按块复制并校验，跳过其余注释和分析产物。默认无对比。要发布为已有 RNA 研究，可使用原有 [RNA 工作流](../examples/rna/README.md)，例如 `bm admin data import-rna --input selected-rna/study.json --release "$RELEASE" --source-url "$STUDY_URL"`。另设对比时另存描述，以保留原始投影的校验能力。
- 为控制分配，每轴最多 25 万项，稠密矩阵或每个稀疏分量最多一亿个元素，选中数组的估算块大小上限为 32 MiB。当前仅处理单个独立表，Zarr 子树最多 20 万个条目、深度 32，节点元数据上限 1 MiB。不支持分片编码、外部 HDF5 存储、任意解码插件或未识别的注释编码。可变长字符串及原生解码器仍可能占用额外内存。

## 非网格空间点图

需要 SciPy。先在可信来源中导出点表和二维坐标。该接口适用于已有点坐标或已审核的中心点，不负责厂商原始文件解析、分割、多边形邻接或图像配准估计。原有经典 Visium 六邻域逻辑保持不变。

`points.json` 只列三个要核验的输入。

```json
{
  "format": "biomount.points.v1",
  "files": {"table": "table.tsv", "coordinates": "xy.tsv", "transform": "registration.json"},
  "neighbors": {"radius_um": 20}
}
```

`table.tsv` 和 `xy.tsv` 均为制表符分隔。点 ID 全表唯一，两个文件的点集合必须一致，行顺序可以不同。

```tsv
point_id	sample_id	frame_id
A	s1	slide1
B	s1	slide1
C	s2	slide1
```

```tsv
point_id	x	y
A	0	0
B	40	0
C	0	0
```

`registration.json` 为每个源坐标系声明一个可逆的齐次仿射矩阵。输入单位可用 `pixel`、`micrometer`、`millimeter`，目标单位必须为 `micrometer`。矩阵需包含完整的单位换算，系统不会推断像素大小。坐标已为微米时也需明示单位矩阵及不同名称的目标坐标系。

```json
{
  "slide1": {
    "source_units": "pixel", "target": "slide1-um", "units": "micrometer", "version": "cal-1",
    "affine": [[0.5, 0, 0], [0, 0.5, 0], [0, 0, 1]]
  }
}
```

```sh
bm admin omics graph points.json --out graph
bm admin omics verify points.json --out graph --expect "$GRAPH_MANIFEST_SHA256"
```

输出 `points.tsv` 保留孤立点及配准后坐标。`edges.tsv` 给出有向边和微米欧氏距离。按样本和**源坐标系**分别建图，即使映射到同一目标也不跨组连边。同组内重合点会被拒绝。半径包含边界并双向输出，本例只有 A→B 和 B→A，各长 20 µm。也可将 neighbors 改为 `{"k": 6}`，取最多 k 个非自身近邻，距离并列按点 ID 排序，不强制对称化。k 取 1 至 256。输入最多十万个点、每表 32 MiB，输出最多一百万条有向边。

### 平面 Delaunay 三角剖分

将 neighbors 设置为 `{"delaunay": {"max_neighbors": 16}}`，对每个样本与源坐标系的组合独立三角剖分。每组至少需要三个非共线点。图中每条边按两个方向各记一行。单点度数上限必须显式指定为 2 至 256 的整数，超限时取消整次输出，保留完整邻接关系的要求。

实现用 SciPy/Qhull 构建候选网格，逐个检查三角形及每条内边两侧的四点。以局部边长为尺度，若二倍面积不超过尺度平方的 10⁻¹²，或外接圆判别式未严格越过尺度四次方的 10⁻¹² 安全余量，拒绝该网格。遗漏点、共圆造成的对角线歧义和近退化输入都会失败。这里使用浮点容差，不能替代精确算术证明。规则矩形阵列常有共圆点，若研究问题允许，建议预先指定半径或 kNN。三角剖分可跨越未采样区域，不包含组织掩膜约束。

在仓库根目录运行[合成夹具](../examples/omics/points.json)，核验前把本次打印的清单摘要保存在独立记录中。

```sh
bm admin omics graph examples/omics/points.json --out graph-demo
bm admin omics verify examples/omics/points.json --out graph-demo --expect "$DEMO_MANIFEST_SHA256"
```

预期 10 个点分为 3 组，得到 22 条有向边。第一组四边形选择 B–D 对角线，A–C 不相邻。其他两组的坐标与第一组部分重合，仍不会产生跨样本或跨源坐标系的边。[测试](../tests/test_omics.py) 还检查了输入重排后的结果稳定性、校验失败和四点共圆时的拒绝行为。

## 校验范围

每次成功创建时保存命令输出中的 `manifest_sha256` 至独立可信记录。复核时将相应的环境变量设为该值。verify 先比对清单摘要，再核对描述文件、所选输入和指定输出文件的 SHA-256。文件变更或缺失会返回 2。此步骤验证文件一致性，不能替代来源认证、算法重跑或生物学验证。

空间投影只哈希描述、点表、坐标和变换，不扫描旁边的图像金字塔。RNA 投影哈希完整的 H5MU 文件或所选 AnnData 目录下所有文件，Zarr 摘要按目录递归顺序汇入相对路径和各文件摘要。未选模态的修改也会改变 H5MU 输入摘要。两种投影都在输出前再次核对输入。清单不覆盖旁路文件，排除的图像或其他来源需独立存证。
