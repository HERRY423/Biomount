# 用冻结证据复核研究规则

一条规则由一个或多个必须同时成立的条件组成。求值器分别读取基线和当前快照中对应的字段，保留实际读到的值、条件是否满足、字段指针和读取回执。它回答某个具体条件在这两份证据中是否成立。结论的科学意义、阈值是否适用和临床处置仍需研究者判断。

[报告生成与复验](../grounded-reports.md)支持按规则直接生成固定表，或用明确的槽位填入字段。普通 AF 也核对 AC、AN 与 AF 的算术一致性，并保留频率上下文回执。缺失与不可检出不能写成零。

## 先检查一个反例

在仓库根目录使用 Python 3.9 或以上版本。此命令只使用已归档的公开记录。

~~~bash
work=$(mktemp -d)
python examples/public-drift/claims.py --work "$work/case"
cd "$work/case"
head evaluation/review.tsv
~~~

[演练](../../examples/public-drift/claims.py) 根据每份**旧**记录写出两条前提，要求新记录保留原分类、留在原来的审核星级区间（低于 2 星或至少 2 星）。它独立读取存档中的源字段，检查每个 ID、每个失败前提和退出码，然后从快照重新计算全部输出。50 对中有 34 条仍成立、16 条出现反例。复核表共 17 个失败前提，其中有一条记录同时违反两个条件。

例如，`VCV000598618` 从 1 星升至 2 星，第二个前提“审核星级低于 2”由真变假。评价的是事先声明的条件，星级升高本身没有说明有关疾病的结论变差。相反，`VCV000591261` 从 0 星升到 1 星，仍在原区间。

## 写出条件

可用 [`bm claim compile`](../claim-language.md) 将文本条件编译为同一格式。反例和证明树见 `claims.json`，双人盲评步骤见 [G1–G6 验收](../internal/round4-generations.md)。

下面是同一演练可用的一条独立规则。它按 VariationID 找到对应行，行号可以随版本变化。

~~~json
{
  "format": "biomount.claim.v2",
  "claims": [{
    "id": "below-two-stars",
    "all": [{
      "record": "gene/BRAF/record.json",
      "variation_id": 598618,
      "field": "clinvar.review_status",
      "op": "<",
      "value": 2
    }]
  }]
}
~~~

`record` 是基线快照中的基因、变异或转录组研究 JSON 路径，部分规则也可使用唯一的 `sha256:<记录摘要>`。只读取已验证的证据文件。每个规则 ID 在文件内唯一，最多 96 个字符，首字符为英文字母或数字，其余还可含点、连字符和下划线。规则文件独立于旧项目的方向声明，两者可同时使用。

| 可用字段 | 定位参数 | 比较目标 |
| --- | --- | --- |
| `clinvar.review_status` | 正整数 `variation_id` | 0 至 4 的整数星级，未知星级保留为缺失 |
| `clinvar.classification` | 正整数 `variation_id` | `B`、`LB`、`B/LB`、`VUS`、`LP`、`P`、`P/LP`、`conflicting` 中的精确代码 |
| `clinvar.submitters` | 正整数 `variation_id` | 非负整数 |
| `gnomad.af` | `stratum` 取 `exome`、`genome` 或 `joint` | 0 至 1 的数值，要求同组装、同数据集、有显式 AF 和有效 AC、AN |
| `rna.differential.q`、`.log2fc`、`.delta_log2_cpm` | 研究记录、引擎、细胞类型和精确特征 ID | 冻结差异表的同一受检行，模型效应与置换检验的均值差分开处理 |

数值支持 `==`、`!=`、`<`、`<=`、`>`、`>=`、`in`。分类只支持 `==`、`!=`、`in`。`in` 的 `value` 是符合字段类型的非空数组。组合标签 `P/LP` 是独立代码。布尔值不能充当整数。重复键、未知字段、非有限数和空合取都会报错。求值器不执行规则中的脚本。

[APP 规则](../../examples/hybrid-discovery/claims.json) 对同一变异检查星级与外显子组 AF，可配合[已冻结的公开 APP 案例](../../examples/hybrid-discovery/README.md)使用。AF 恰为 0.0001 时不满足严格小于 0.0001 的条件。没有观测或只有缺失证明时，不把 AF 填作零。此处只比较报告中的数值，没有评估人群覆盖、过滤质量或某种疾病的适用标准，也不根据该阈值自动判定 PM2。

## 求值与重放

从上面的演练目录继续，在已安装 Biomount 的环境中运行。示例目录各含一份快照。实际项目应选择两份已核实的完整目录，保存输入和第一次输出的 `evaluation_id`。

~~~bash
bm claim --baseline frozen/[0-9a-f]* --current drift/snapshots/[0-9a-f]* \
  --rules rules.json --out new-evaluation
biomount audit claims --baseline frozen/[0-9a-f]* --current drift/snapshots/[0-9a-f]* \
  --rules rules.json --verify new-evaluation --fail-on undetermined
~~~

`bm claim`、`biomount impact evaluate` 和 `biomount audit claims` 采用同一逻辑。可用 `--workspace DIR` 替换两个快照参数，完整重放已验证的工作区。`--out` 只接受新目录。`--verify` 在内存中重新计算，逐字节核对结果、清单中的回执和复核表。使用 `--expect ID` 校验独立保存的求值摘要。软件指纹变化也会改变结果摘要。

| 状态 | 含义 | 复核顺序 |
| --- | --- | --- |
| `now_false` | 旧版通过，当前至少一项失败 | 先看 `failed_premises`，再核对两版记录和下游依赖 |
| `undetermined` | 至少一项缺失、身份不一致或不可比 | 查 `unresolved_premises` 和原因。不能作为通过或反例 |
| `baseline_false` | 两侧可比，但基线已经不满足 | 先检查最初的声明和基线选择。当前是否满足另见 `current` |
| `still_holds` | 两侧都满足全部条件 | 仍须单独查看未纳入规则的证据变化 |

缺失前提优先于任何布尔判定。无法判定时保留其他前提的读取记录，并移除该规则的不完整引用。快照摘要不符、无法完整送达或重放不符会终止操作。成功返回 0。`--fail-on now_false`、`--fail-on undetermined` 或 `--fail-on baseline_false` 命中时返回 1，`--fail-on any` 对这三种结果均返回 1，报告仍可读取。配置、证据或验证错误返回 2。

- `review.tsv` 每行对应一项失败或缺失的条件，`premise` 从 1 开始。`drift_item` 对应比较结果 `items` 中从 0 开始的行号。
- `claims.json` 保留全部条件、双方判定、字段指针、回执键、输入摘要与软件指纹。
- `baseline.reads.json` 和 `current.reads.json` 可用 `biomount evidence verify-reads --snapshot DIR --read-set FILE --require-claim ID` 分别核验。回执说明本地求值器收到了完整字段，不能证明人已阅读。

## 随数据库切换自动复核

回到项目目录后，使用自己的基线和规则。基线应与登记时的本地活动版本一致。后续导入或切换版本时，系统将登记基线与每个新版本比较。

~~~bash
biomount impact register --name study --snapshot "$BASELINE" --rules rules.json
biomount impact sync --name study
biomount impact trace --name study --claim below-two-stars
biomount impact verify --name study
~~~

规则内容固定在登记记录中。修改源文件不会改变已登记的历史。每个事件目录下的 `evaluation/` 可独立复核，`impact trace` 的 `evaluation_match` 给出指定规则的结果。事件中的步骤重算、产物核验与规则复核分开统计。仅收到公共公告时，`bm watch --stream clinvar --name study` 只按记录、字段和 VariationID 或频率分层定位待复核规则，不会替换本地快照。

**保密范围。** 若任一快照含样本或项目标记为私有，求值报告使用按顺序分配的 `claim-1` 等别名，隐藏路径、原值、阈值和实体标识，回执用记录摘要定位。报告中的命中组合也可能透露研究方向。完整的 `impact export` 移交包为重放保留原始规则、基线和登记依赖，必须按原始研究资料控制访问。公共候选、核对草稿和私有移交包用途不同。
