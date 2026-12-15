# 用 bm 离线检查一次证据更新

已有对照结果时，可用 `bm report build DIR --out review.html` 生成[单文件审阅页](report-browser.md)。检查论文及图表关联、固定本地标识符或接入 CI 时，见[四项产品能力的离线验收](product-pillars.md)。

在仓库根目录用 Python 3.9 或更高版本运行下面这一条命令。使用本地 wheel 安装过的读者可以直接运行 `bm watch --demo --text` 或 `biomount watch --demo --text`。无需挂载、联网、编译 Rust 或准备私有数据。

```bash
python -m biomount watch --demo --text
```

预期看到 **3 个字段匹配、4 个字段未覆盖**。内置演示对照 NCBI ClinVar 的历史档案 `VCV000598618.1` 与 `.10`，评审星级从 1 升到 2，提交者从 1 增至 3，最后评估日期也变了。分类保持不变。第二条记录 `VCV000587514.5` 在这份小范围公告之外，无法判定它的四个字段。这些数字统计字段，不能解释为患者数、疾病风险或临床重分类。

去掉 `--text` 查看 JSON。加上 `--out exercise` 可在**新目录**中查看 `audit.json`、`findings.tsv`、`README.md` 和英文 `SUMMARY.txt`。命令每次检查一次，不会启动常驻服务。演示只验核随包的历史材料，不读用户的 VCF，不安装流，不代表官方签名或实时版本。

## 对照本地 VCF 或文稿

先按[公告指南](advisories.md)将取得的公开包安装到本地，安装时必须验证可信签名或用独立取得的摘要固定版本。可用 `bm data advisory list` 检查安装记录。未安装时命令会停止，只有一个流时可省略 `--stream`，多个流需明确选择。检查会复核已安装的公告内容与登记摘要，如需锁定特定版本还可传入 `--revision FEED_ID --expect FEED_ID`。请保护本地登记目录。

```bash
bm watch cohort.vcf.gz --assembly GRCh38 --stream clinvar --text
bm watch cohort.vcf.gz --assembly GRCh38 --stream clinvar --out review --fail-on any
bm watch manuscript.md --stream clinvar --out mentions
```

- VCF 可用纯文本或 gzip。已有稳定标识时，优先检查 ID 和 INFO 中的显式标识。支持 VCV、`VariationID` 和 `VRS_ID` 等。只有 `##source=ClinVar` 声明的文件才将裸数字 ID 当作 VariationID。文稿按显式标识检查。不会从基因型或 rsID 推断关联。
- 无稳定标识的行，传入 `--assembly GRCh37` 或 `--assembly GRCh38` 才会尝试用本地参考序列核对 REF、生成 VRS 2.0 等位基因标识。在 ClinVar 公告下，还会尝试用本地 `clinvar-variants` 索引取得唯一 VariationID。支持包含 hg38、b37、GRCh38.p14 等标识的参考路径，并核对组装、contig 和已知的染色体长度。组装冲突会中止，不会打开头部声明的路径。遇到 DRAGEN 仅声明本地 `/index` 路径时，使用 `--assembly` 至少要有两条不同的主染色体长度与所选组装一致，且其他已声明的主染色体长度不能冲突。重复的 `#CHROM` 会被拒绝。内置参考只覆盖极少数窗口。大部分位点需要先[安装本地参考序列与数据](../README.md)。
- 多 ALT 逐个匹配，按行合并重复线索。跨缺失、符号等位基因、缺参考和参考不符分别记入 `normalization.failures`。整行无标识计入 `unassessed_records`，同一行仍有未解决的 ALT 计入 `partial_records`，两者都触发覆盖缺口检查。已得到标识但公告未覆盖记入 `uncovered`。本地缺 ClinVar 索引或缺少映射分别计入 `normalization.clinvar_index_missing` 和 `normalization.clinvar_unmapped`。记录数和每个标识对应的公告字段数可能不同。命中标识仅计入复核线索 `review`，不计入已核对基线值的 `matches`。
- `--fail-on review` 可让复核线索触发退出码 1，`--fail-on incomplete` 用于拦截覆盖缺口，`--fail-on any` 同时检查匹配、复核和缺口。输入或验核失败返回 2。没有触发所选条件返回 0，不保证覆盖完整。
- `--text` 只展示汇总。确需在本地定位 VCF 行号和相关公告时加 `--show-local-labels --out NEW_DIR`。报告与关联摘要可能透露研究兴趣，须留在受控环境。

## 从源码安装并追到图表

需要进一步查看哪张图受影响时，可在源码根目录用 Bash 运行下面的示例。

```bash
work=$(mktemp -d)
python -m venv "$work/venv"
. "$work/venv/bin/activate"
python -m pip install .
bm watch --demo --text
```

从源码安装时，pip 可能需要下载构建工具。完全离线的机器可用已检查的本地包，把安装命令换成 `python -m pip install --no-index --no-deps /path/to/biomount-*.whl`。未安装时可在源码目录用 `python -m biomount.brief_cli` 代替 `bm`。下方演示还需要仓库中的 `examples/` 和 `benchmarks/`。

```bash
python examples/public-drift/demo.py --work "$work/case"
BIOMOUNT_DATA_DIR="$work/case/recipient/data" bm watch \
  --stream clinvar-replay --name study --out "$work/report"
cat "$work/report/README.md"
```

演示从 50 组历史修订生成公告，在独立的临时目录中登记模拟研究。预期看到 **4 个字段匹配，关联 3 个结论、2 个步骤和 1 份产物**。其中只有一个字段触及已登记的研究依赖。打开 `$work/case/recipient/review/README.md` 可看带本地标签的同一案例，核对星级由 1 到 2 的变化如何影响图注。报告包含研究兴趣，请留在本地。

每次使用新的 `--out` 目录。接入真实项目时，先按[公告指南](advisories.md)验证和安装可信来源，再指定自己的流和研究名称。用 `--fail-on matches` 可以让已确认的匹配返回 1。缺少覆盖时请单独检查 `uncovered`、`unassessed_records` 和 `unresolved_dependencies`。

周度数据可参阅[四源观测与增量求值](round4-infrastructure.md)。[G1–G6 一次重放](round4-generations.md)需要 OpenSSH，演示密钥只在本地临时生成。

## 用同一研究完成一次交接

要让两条预先声明的规则与图表共用同一份模拟私有基线，可运行下面的完整演练。它会新建独立目录，不改动上面的研究。

```bash
python examples/public-drift/demo.py --decisions --work "$work/decisions"
```

查看输出中的 `decisions`。星级从 1 到 2，分层条件 `below-two` 失效，纳入条件 `at-least-one` 仍成立。第二次故意缺行，两者都变成未决。[独立接收与复验步骤](positioning-pilot.md)介绍两次事件与完整包的权限要求。

## 单独核验发布方的公开记录

继续使用上一步生成的两个公开快照。下面检查“VCV000598618 的审核星级低于 2”这一条件。演示目录只有一对快照，真实研究请传入选定的完整目录路径。

```bash
cat >"$work/rules.json" <<'JSON'
{
  "format": "biomount.claim.v2",
  "claims": [{
    "id": "below-two-stars",
    "all": [{
      "record": "gene/BRAF/record.json", "variation_id": 598618,
      "field": "clinvar.review_status", "op": "<", "value": 2
    }]
  }]
}
JSON
bm claim --baseline "$work"/case/producer/frozen/[0-9a-f]* \
  --current "$work"/case/producer/drift/snapshots/[0-9a-f]* \
  --rules "$work/rules.json" --out "$work/result"
cat "$work/result/claims.json"
```

结果为 `now_false`。旧值 1 满足条件，新值 2 不满足。两次读取各有字段路径和回执摘要。这条规则只描述审核星级，不能据此判断致病性。

## 其他入口

| 要做的事 | 快捷命令 | 完整入口 |
| --- | --- | --- |
| 对照已安装的公告 | `bm watch --stream clinvar --name study` | `biomount audit advisories` |
| 比较两个快照中的规则结果 | `bm claim --baseline OLD --current NEW --rules rules.json --out result` | `biomount impact evaluate` |
| 核验冻结快照 | `bm data verify-snapshot DIR --expect SHA256` | `biomount verify` |
| 通过标准输入输出提供快照 | `bm --mode offline serve --snapshot DIR` | `biomount --mode offline serve` |
| 查看本地已安装的公告 | `bm data advisory list` | `biomount advisory list` |

将 `--mode` 或兼容选项 `--private` 放在命令前，例如 `bm --mode offline data check`。运行 `bm watch --help` 等命令可查看原入口的完整参数。只使用 `bm` 时显示帮助，启动 MCP 请用 `bm serve`。

## 维护者检查发行包

内置演示取自[固定历史档案](../benchmarks/results/recheck-vcv-pairs.json)，依照 [NCBI ClinVar 数据使用说明](https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/)保留出处和版本号。压缩包内含来源说明及冻结快照的 MyGene.info 归属。可用 `python examples/public-drift/build_watch_demo.py --out rebuilt.zip` 从源码重建，先核对档案摘要，新建两份公开快照来构建公告，再独立冻结范围更大的本地对照。软件和环境变化会改变快照与公告 ID。发布者需复核来源与差异，再更新 `watch_demo.py` 中的两处固定摘要。

[打包工作流](../.github/workflows/package.yml)先构建源码包，再从源码包构建 wheel。它在仓库外的新虚拟环境中离线安装 wheel，重跑上面的演示并核对摘要。为使用 SPDX 许可标识并保留 LICENSE 与 NOTICE，源码构建需要 setuptools 77.0.3 以上版本。安装 wheel 无需构建工具。可在本地使用预先安装的 `build` 和 `twine` 检查包。

```bash
python -m build
python -m twine check --strict dist/*
```

推送、拉取请求和未填写发布版本的手动运行只做检查。正式发布前，维护者须在 GitHub 为 `pypi` 环境设置审批人与受保护的发布标签，并在 PyPI 为此仓库、`package.yml` 与 `pypi` 环境配置 [Trusted Publishing](https://docs.pypi.org/trusted-publishers/)。手动选择受保护的 `vX.Y.Z` 标签并填写相同的 `X.Y.Z`，检查通过后，发布任务使用短期身份上传本次构建的包。当前开发版不满足该发布条件。
