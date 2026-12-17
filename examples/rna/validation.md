# 如何复核重算范围和统计结果

先用合成数据查错误复用，再用固定的外部输入核对真实稀疏结构、供体覆盖和独立参考计算。以下脚本只读取指定的本地文件，调用原生模型时用 PATH 上的 `Rscript`。从仓库根目录运行，使用普通 Python 模式，保留断言。工作目录会写入可回溯至原样本的数据，请按原许可和访问范围管理。

## 选择性重算与从头计算

~~~bash
work=$(mktemp -d)
python examples/rna/reuse_audit.py --work "$work/audit"
cat "$work/audit/results.json"
~~~

[脚本](reuse_audit.py)逐项更改计数、细胞归属和覆盖、样本设计、参考、特征映射、背景、GMT、阈值、随机种子、交互配对和行序。每次独立生成一份完整结果，再从同一初始发布选择性导入，从索引回读所有表并核对研究记录。每种更改保留摘要、不同的文件名及复用明细。验收条件为 `mismatched_imports` 为空。统计缺失以 `untestable_groups` 和 `total_groups` 分列，避免用缺测掩盖不一致。

这组对照共 30 种更改、660 张表，使用合成数据及置换方法。它能检查结果是否等于相同算法的完整运行。另见[来源变更和六次切换](../../docs/zh/research-updates.md)及[原生模型对照](README.md#公开数据交叉核验)。

## 用公开表达计数核对注释更新

[联合测试](airway_update.py)只需下表中的 `airway.RData`。使用本地安装的 Biomount、NumPy、SciPy ≥ 1.11、`rdata==1.1.0`、pandas，以及带 DESeq2 和 edgeR 的 R 环境。两个独立登记库会保存计数、留一结果和事件快照。运行时间主要取决于两套各 10 次的原生拟合。

~~~bash
work=$(mktemp -d)
export BIOMOUNT_MODE=offline
python examples/rna/airway_update.py --airway /path/to/airway.RData --work "$work/update"
cat "$work/update/results.json"
~~~

计数和供体关系来自公开研究。**通路、蛋白映射与版本变化全部为合成对照**，不得作为生物学注释使用。脚本仅按特征 ID 和固定种子分组。两版各 64 组，每组 128 个特征，第二版替换 4 组的成员、撤下 4 组并引入 4 个新组。

1. 在 `selective/` 以版本 a 拟合完整模型及逐对留一模型。登记 3 条引用原始 p 的判断后，从子进程 PATH 移除 Rscript，激活 b，检查候选结果再显式采纳。直接查看 `selective/data/impact/airway/events/` 内的 `claims.tsv` 和 `derivations/airway/`。
2. 在 `fresh/` 从计数和版本 b 重新拟合所有模型。核对两份 `source.json` 的 SHA-256，范围包括研究记录、统计表和图。另查采纳前后的事件，确认同一批变化只在相邻事件中出现一次。
3. 独立从差异表重建排序和背景。用 NumPy 逐位置累计 GSEA 得分，按相同随机种子生成匹配大小的对照集合，核对方向、前缘基因、ES、NES、p 和 q。用 SciPy 的超几何上尾概率核对双向 ORA。每版分别校正 64 项 GSEA 和 128 项 ORA。

[Linux 核验记录](../../benchmarks/results/airway-update-linux.json)中，采纳版的 22 个视图与完整重跑一致。56 个成员未变的基因集里有 42 个 GSEA 的 q 值随其他集合变化，原始 p 全部不变。被撤下的通路需要人工复核。此结果用来检验多重校正和复用逻辑，不能估计真实数据库的变化比例。

## 公开输入与运行环境

按原项目的下载、引用和再分发要求，在新的目录中准备所需文件。源链接锁定特定修订，脚本还会验证原文件 SHA-256。只用来源可信的序列化对象。上游变化导致摘要不同应先确认版本和结构。

| 本地文件名 | 固定来源 | 核验用途 |
| --- | --- | --- |
| `airway.RData` | [Bioconductor airway](https://github.com/bioc/airway/blob/2e6aed6be4f0d55c36680f57c7f9158e2c4fe202/data/airway.RData) | 4 对样本，完整与留一原生拟合 |
| `example_sce.rda` | [muscat 示例](https://github.com/HelenaLC/muscat/blob/e8a1bfae44fb9a3397452217c040eda0b7c25c8e/data/example_sce.rda) | 2 供体 CSC，低于默认供体下限 |
| `gse96583_real_pbmc.npz` | [clingen-omics 子集](https://github.com/saqer-am/clingen-omics/blob/f704210b4dda522aabedf4a4cb1f633f03c0b0b8/data/gse96583_real_pbmc.npz) · [取样程序](https://github.com/saqer-am/clingen-omics/blob/f704210b4dda522aabedf4a4cb1f633f03c0b0b8/scripts/fetch_real_gse96583.py) | 8 供体 CSR，混杂检查与配对数值对照 |
| `sample_data.zip` | [CAME 示例](https://github.com/XingyanLiu/CAME/blob/7bc3842599da519813845f2d0763dd467eed4780/came/sample_data.zip) | 只读 `raw-Baron_human.h5ad`，4 供体，多种细胞类型和缺测 |
| `goa_human.gaf` | [历史 GO 人类注释](https://github.com/ELELAB/DDR-candidates/blob/5e2425d025fd3574872a577beeb1f8b22dbc47dc/go/goa_human.gaf) | 未确认完整性的历史文件 |
| `Islets2.Rda` | [Powers–Brissova 示例的 DATA 目录](https://github.com/Powers-Brissova-Research-Group/single-cell-app-islets/tree/94d4e7a0d31625d93b305535b6ab8f98b8f1e5f4/DATA) | 按序拼接 `Islets2.Rda.gz.001`、`.002`、`.003` 后用 gzip 解压。原始计数槽为空 |

Python 核验环境需安装 Biomount 的 `anndata` 依赖、`rdata==1.1.0`、NumPy、pandas 和 SciPy ≥ 1.11。R 对照用 R 4.5.0、DESeq2 1.46.0、edgeR 4.4.2、SeuratObject 5.0.2 和 Matrix 1.7-3。请为 `src` 指定存放输入文件的路径。每个命令可独立执行。若只核对 PBMC，可去掉 `--airway` 与 `--check-reuse`。若未安装 SeuratObject，可去掉后两条的 `--seurat` 及关联文件参数。

~~~bash
src=/path/to/local/inputs
work=$(mktemp -d)
export BIOMOUNT_MODE=offline
python examples/rna/public_sensitivity.py --small "$src/example_sce.rda" \
  --panel "$src/gse96583_real_pbmc.npz" --airway "$src/airway.RData" --check-reuse --work "$work/methods"
python examples/rna/baron_check.py --archive "$src/sample_data.zip" --seurat --paired --work "$work/baron"
python examples/rna/public_guards.py --gaf "$src/goa_human.gaf" --seurat "$src/Islets2.Rda" --work "$work/guards"
~~~

## 预期值与解释范围

**原生拟合。** [public_sensitivity.py](public_sensitivity.py) 使用 [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) 的 63,677 个特征。两种完整数据拟合共同检验 22,369 个，q ≤ 0.05 的并集为 5,111，交集为 3,813。在交集中，3,811 个在全部 10 次拟合都可检验且方向一致，1,900 个每次都满足阈值。所有特征中有 20,379 个在 10 次拟合都可检验。只将判定阈值改为 0.01，复用完整主拟合和其余 9 次拟合后，1,165 个每次都满足新阈值。

[各次拟合的表摘要](airway-fits.json)按完整数据、逐个去掉一对样本的顺序排列。相同的 DESeq2 和 edgeR 版本会触发逐项摘要断言。若 R、依赖库、平台或计算精度不同，可先比对输出版本与逐行数值。阈值改变用于核对计算依赖，不能据此事后选择分析阈值。

**外部计数与交互。** 两份 PBMC 子集均来自 [GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583)，共享研究来源。2 供体子集应得到 `insufficient_donors`。8 供体子集的 `batch_id` 由分发者按条件生成，两者完全对应。保留此字段时不做差异或交互检验。技术对照另外创建标签，反转一半供体的两侧，不使用该构造批次。逐项核对 88,000 个汇总计数、组内效应和跨比较的校正结果。此对照无法估计原条件的生物学效应。

[baron_check.py](baron_check.py) 使用另一研究 [GSE84133](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84133) 的人胰腺子集，包含 2,142 个细胞、20,125 个特征和 14 种细胞类型。以同一份原始计数构造 H5AD 和 Seurat，对比 16 个视图。用独立的稀疏矩阵乘法核对 966,000 个有测量的值和 161,000 个缺失单元格。`lib1` 与 `lib3` 只作配对技术对照，5 种细胞类型达到供体要求，共 39,745 个组内检验和 9,212 个交互检验。两份单细胞研究都用 NumPy 和 SciPy 独立计算效应、标准误、穷举配对符号置换和 BH，绝对误差限为 10⁻¹⁰。输入子集的参考组装未经独立确认，描述中的 GRCh37 是技术占位，不用于注释映射。

**拒绝无效输入。** [public_guards.py](public_guards.py) 核对历史 GAF 2.1 的 476,228 条可解析记录，索引去重后有 313,934 条，覆盖 17,784 个术语。未声明发布完整性，派生被阻止。另一个对象只有 26,107 × 44,953 的处理后矩阵和空的原始计数槽。导入应明确报告 `raw counts layer is missing or empty`，不能用处理后的值代替。

## 原生方法持续核对

[专用工作流](../../.github/workflows/native-parity.yml)在构建阶段校验固定的 airway、pbmc_small 和 fgsea 源码摘要。实际测试使用只读源码挂载、普通用户和禁用网络的容器。原生测试缺失、跳过或任一对照失败都会使该任务失败。CI 产物只包含汇总指标和版本，不上传矩阵、样本表或 R 对象。

~~~bash
docker build -t biomount-native tests/native-ci
report=$(mktemp -d)
docker run --rm --network none --user "$(id -u):$(id -g)" \
  -v "$PWD:/src:ro" -v "$report:/report" biomount-native
cat "$report/native-parity.json"
~~~

也可以在已准备的本地环境中运行 `python examples/rna/native_check.py --fgsea --airway airway.RData --pbmc pbmc_small.rda --work 新目录`。参见[核验记录](../../benchmarks/results/native-parity-linux.json)。

- 对 4 对 airway 样本的 22,369 个受检基因，[独立 R 代码](reference.R)重新读取计数和设计表并直接调用 DESeq2、edgeR。按唯一的特征 ID 对齐后，分别核对 log2 倍数变化、统计量、p 和 BH 调整后的 q。要求每列最大绝对误差小于 10⁻⁸，Pearson 相关系数至少 0.999999。该对照检查接口和结果传递的一致性，未比较两种模型之间的优劣。
- 在同一批受检特征上分别用 Wald 统计量和带符号的 QL F 平方根排序。在 edgeR 4.4.2 的这份数据里，1 行 F 约为 −1.7×10⁻⁷ 且 p 为 1。保留原差异表，仅在构建排序时将这类行记为零，并在组内记录 `negative_f_zero_rank`。若 F 为负而 p 小于 1 则停止核对。
- 每个排序使用相同的 64 个合成集合，[fgsea 参考程序](fgsea_reference.R)独立排序并调用 `calcGseaStat`。要求加权 ES 最大绝对误差小于 10⁻¹⁰、前缘成员完全相同，且覆盖两个方向。对照未比较 fgsea 的 NES、p 和 q，Biomount 的匹配大小抽样与 fgsea 的零分布不同。
- PBMC 只用于核对接入和汇总。AnnData 与 Seurat 导入各自生成的 16 个视图均须与 MEX 逐表一致。
