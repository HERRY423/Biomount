# 离线核对领域证据

`bm admin domain` 把授权取得的本地摘录建成独立 SQLite 索引。每个可查询值保留提供方、稳定键、字段、上下文、发布版本、来源 URL、输入文件摘要和行号。它可以回答某个判读轴的标签是否变化，不能据此推断患者风险、治疗选择或完整数据库中记录的存在性。

## 用两个合成版本验证

[前版](../examples/domain-evidence/before.tsv)和[后版](../examples/domain-evidence/after.tsv)各提供 17 条字段观察。所有记录、分数、版本、归属和参考摘要都是示例，不能用于科学推断。只需 Python 标准库及本仓库的 `bm` 入口。

~~~bash
set -eu
dir=$(mktemp -d)
for rev in before after
do
  bm admin domain build "examples/domain-evidence/$rev.tsv" "$dir/$rev.db" > "$dir/$rev.json"
done
pin() { python -c 'import json,sys;print(json.load(open(sys.argv[1]))["index_sha256"])' "$1"; }
a=$(pin "$dir/before.json")
b=$(pin "$dir/after.json")
bm admin domain lookup "$dir/before.db" --expect "$a" \
  --provider clinvar --key VCV000000001 --field somatic_impact
for field in somatic_impact oncogenicity germline
do
  bm admin domain compare "$dir/before.db" "$dir/after.db" --expect "$a" --expect-after "$b" \
    --provider clinvar --key VCV000000001 --field "$field"
done
~~~

| 轴 | 前版 | 后版 | 返回状态 |
| --- | --- | --- | --- |
| 体细胞临床影响 | Tier II | Tier I | `changed` |
| 致癌性 | Likely oncogenic | Oncogenic | `changed` |
| 胚系分类 | Uncertain significance | Uncertain significance | `unchanged` |

例中胚系分类不变，`context_changes` 仍会列出修订号和评审状态的变化。发生跨轴、跨来源、不同疾病或适应情境、版本冲突、参考或校准不一致时，比较返回 `incomparable` 及原因。任一侧查不到记录时返回 `undetermined`。不能把摘录未覆盖解读为撤回或阴性。调用方负责按发布顺序传入版本。

## 导入现有文件

支持 UTF-8 文本，文件名以 `.gz` 结尾时按 gzip 解压。只读本机文件，URL 记录来源，命令不会下载或向外发送查询。须自行核对各发布的数据使用条款、来源真实性和原始摘要。

| `--input-format` | 输入要求 |
| --- | --- |
| `clinvar` | 单一组装的 ClinVar `variant_summary` TSV 摘录。保留 `VariationID`、`AlleleID`、`Assembly`，另需 `ClinicalSignificance` 和 `ReviewStatus`、`SomaticClinicalImpact` 和 `ReviewStatusClinicalImpact`、`Oncogenicity` 和 `ReviewStatusOncogenicity`。可带 `VCV` 版本号。未提供修订号记为 `unreported` |
| `opentargets` | Open Targets 总体关联 JSONL，每行有 `targetId`、`diseaseId`、`score`、`evidenceCount`。用 `--dataset associationByOverallDirect` 或 `--dataset associationByOverallIndirect` 明确关联范围 |
| `tsv`，默认 | 下节的规范化字段表。其他数据源需先按原始列的语义整理成此格式 |

两种直接导入都需要 `--release` 和 `--source-url`，模拟数据另加 `--synthetic`。例如已备好一个 Open Targets JSONL 摘录后可运行以下命令。

~~~bash
bm admin domain build "$LOCAL_JSONL" release.db --input-format opentargets \
  --dataset associationByOverallDirect --release "$RELEASE" --source-url "$ORIGIN_URL"
~~~

ClinVar 摘录按 VCV 聚合级别读取，肿瘤和适应情境标为 `aggregate`。无值的轴不生成记录。超出支持范围的分类、多值标签和重复键会阻止发布索引。需先挑选满足约束的摘录，不得丢掉冲突项后声称完整覆盖。疾病级信息须另按已核实的原始断言整理，聚合标签不能自动复制到具体癌种。

## 字段表约束

首行必须依次为 `provider key field value context release source_url synthetic`，列间用制表符，不使用 CSV 外层引号。`value` 是 JSON 值，文本需要双引号。`context` 是字段值为字符串的 JSON 对象，`synthetic` 是 JSON 布尔值。其余列为原始文本。每个提供方在一个索引中只能有一个发布版本和一种来源性质。三元组 `(provider, key, field)` 唯一。请参照两个示例文件填写各来源的确切字段。

| 提供方 | 键与证据边界 |
| --- | --- |
| `clinvar` | VCV，可附 `@RCV…` 区分疾病记录。三条轴分开，体细胞影响仅接受 Tier I 至 IV。绑定人类组装、AlleleID、疾病、情境、评审状态和修订号 |
| `spliceai`、`alphamissense`、`revel` | 如 `chr1:100:A:T:ENST00000000001`，输入方先核对 1 基坐标、参考等位基因与转录本。保留组装、带版本的转录本、模型和校准版本。分别读取四个 DS 字段、`am_pathogenicity` 或 `score`。只检查分数范围，未运行模型、合并分数或赋予 PP3 |
| `clingen`、`hpo` | HGNC 和 MONDO 组合键保留专家组与遗传模式，分别记录有效性类别和 CSpec 版本。HGNC 剂量分数独立绑定组装。OMIM 到 HPO 是固定本体版本的显式集合。未执行专家规则，也未随包分发受限数据 |
| `ensembl` | 来源基因 ID 加 `@目标物种编号`，目标值为去重的同源基因列表。两端分别检查命名空间、组装和参考序列 SHA-256 格式，保留一对多。覆盖人、小鼠 GRCm39、大鼠 mRatBN7.2 或 GRCr8、恒河猴 Mmul_10。未自动换算坐标或迁移表型，摘要真实性须对照原始参考文件 |
| `opentargets`、`civic`、`chembl`、`cpic`、`pharmgkb` | 分别记录靶点与疾病总体关联、证据级别、靶点类型、基因与药物级别和证据级别。每种来源保留独立键与上下文，未将分值换算或合并。示例只验证字段导入和比较，未建立全库镜像或 FDA 对照 |

## 校验范围

- 索引发布到新路径，已有文件不覆盖。输入摘要覆盖导入文件的实际字节，压缩文件按压缩字节计算。规范化表的摘要只能核对该表，不能验证转换前的完整发布。
- 示例直接从构建输出取得摘要。正式重放时应把 `index_sha256`、`source_sha256` 和版本回执独立保存在可信存储。查询会核对索引摘要，无法抵抗索引和可信摘要同时被替换。这个索引独立于冻结快照和 `claim.v3`，不会自动进入其证据链。
- 批量核对时可用 `domain_evidence.lookup_many(path, [(provider, key, field), ...], expect=pin)`，同一批只计算一次索引摘要。仅在取得配对的已验证查询结果后使用 `domain_evidence.compare(before, after)`。
- 用 `python -m pytest -q tests/test_domain_evidence.py` 重放协议、合成样例和两个来源格式的失败测试。尚未用真实多版本体细胞或靶点发布验证覆盖率。
