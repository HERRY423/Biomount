# 独立复核 50 对公开 ClinVar 修订

`reference.py` 只依赖 Python 标准库。它先从原始 XML 或锁定的存档字段计算每一对的标签，再读取待核对的 `claims.json`。它不导入 Biomount、既有评测代码或评审表，也不会联网。标签代表程序对预设条件的核对，不能代替人工判读或临床分类。

## 从原始 XML 复算

在证据包根目录运行以下命令。包内已有下载日志、100 份原始 XML、评估产物和预先生成的参考结果。所有新文件须使用未占用的路径。

~~~bash
sha256sum -c SHA256SUMS
python examples/independent-vcv/reference.py --capture capture --out local-labels.json
cmp labels.json local-labels.json
python examples/independent-vcv/reference.py --capture capture \
  --evaluation replay/evaluation/claims.json --out local-reference.json
cmp reference.json local-reference.json
~~~

源代码仓库不存放原始 XML。仅用仓库内锁定字段，可以在仓库根目录离线复核已有的公开演练。

~~~bash
python examples/public-drift/claims.py --work replay
python examples/independent-vcv/reference.py --archive-only \
  --evaluation replay/evaluation/claims.json --out field-check.json
~~~

如果需要在本地重新下载原始版本，单独运行以下命令。只有 `capture.py` 联网。它仅请求已按 SHA-256 锁定的 100 个公开版本，限制每次请求结束至下次开始至少一秒，对暂时不可用的记录最多补试两轮。新下载的时间戳、请求次数及 XML 注释可能变化，复核时应查看具体字段差异。

~~~bash
python examples/independent-vcv/capture.py --out another-capture
python examples/independent-vcv/reference.py --capture another-capture \
  --evaluation replay/evaluation/claims.json --out updated-reference.json
~~~

## 判定和证据边界

- 使用 [NCBI ClinVar EFetch](https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/) 的精确 VCV 登录号和版本号，核对 VariationID、AlleleID、基因与变异位置。只解析 `ClassifiedRecord/Classifications/GermlineClassification` 的聚合描述和审核状态，不使用单项提交或特定疾病的 RCV 结论。
- 第一项要求原始分类字符串相同。第二项要求审核星级仍处于原来的分组，即低于两星或至少两星。未知标签会报错。对照同时核实每项的规则、前后数值、通过标记、失效前提及整条规则的状态。候选评估的摘要可检测不一致，无法凭自身证明签发者身份。
- 每对的 `basis` 说明依据。只有两版 XML 均可用时才标为 `two_xml`。其余配对完整使用锁定的存档字段并单列为 `locked_fields`。使用 `--capture` 时，缺失请求日志、文件与日志不符、版本错误、未获取完整面板或发现对照差异都会导致非零退出。失败的请求与最终缺失在 `sources` 中分别列出。
- `placement_basis=gene_chromosome_only` 表示 XML 仅提供了 GRCh38 基因所在染色体，变异的 VCF 位置、参考和替代等位基因均为空。此时仅凭稳定标识复核上述两项条件，不能据此开展坐标匹配。
- `archive_last_updated` 直接取自 VariationArchive 的 DateLastUpdated。它与最后评估日、实际下载日和公开发布日期的含义均不同。以精确版本号标识先后次序。该面板包含经过选择的历史记录，不构成两个同步的全库发布版本。
- `SHA256SUMS` 用于本地完整性检查。需要外部信任时应另行保存证据包摘要。此对照既不认证原始 XML 的签发者，也不替代对 Biomount 读取回执的重放。
