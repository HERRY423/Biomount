# 核验 ClinVar 月度原件

[NCBI 历史目录](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/)列出从 2015-02 到 2026-12 的 143 份 `variant_summary` 压缩档案，共 19,752,856,533 字节。仓库只保存目录元数据和本次采集计算的 SHA-256。

## 显式下载与离线复核

下载脚本仅依赖 Python 3.9 以上的标准库。需在仓库根目录明确指定月份和新目录。下面两份文件共 18,710,079 字节。

```sh
work=$(mktemp -d)
python examples/clinvar-months/fetch.py --month 2015-02 --month 2016-01 --out "$work/raw"
```

脚本只访问目录指定的 NCBI HTTPS 路径，拒绝重定向。`BIOMOUNT_MODE` 须为开放模式，`BIOMOUNT_PRIVACY` 须允许联网。脚本先核对压缩体大小和 SHA-256，再完整解压到 gzip 尾部，检查校验码、表头并统计物理数据行。所有文件校验通过后才生成输出目录。`.gz.json` 保存摘要、列名、行数、下载及校验的本机 UTC 时间。

使用同一个目录索引，可离线抽取[历史示例](../clinvar-history/)指定的等位基因并核对原件。

```sh
python -m biomount.brief_cli --mode offline claim timeline project \
  --month 2015-02 --input "$work/raw/variant_summary_2015-02.txt.gz" \
  --catalog examples/clinvar-months/catalog.json \
  --alleles examples/clinvar-history/alleles.txt --out "$work/panel.json"
```

将最后的 `--out` 换成 `--verify` 可从原件重新提取并校验已保存的结果。离线测试可运行 `python -m pytest -q examples/clinvar-months`。

## 日期和校验边界

* `catalog.json` 的键取自文件名。`released` 和 `modified` 保留官方目录原文，目录未标时区。22 期文件名月份与实际发布月不同，例如 2016-01 的发布日期是 2016-02-04。143 个发布日期共覆盖 141 个自然月。
* 上游发布日期、下载时间、本地收录时间和程序送达时间分别记录。早期档案今天下载，不能证明当时本机已有这份证据。
* `directories.json` 记录原始目录页的地址、保存时间和摘要。索引中的 SHA-256 用于复核下载字节与本次采集是否一致，不能独立证明发布者身份。下载回执中的 MD5 也由本地计算。
* 同一等位基因可有多个组装或位置，物理行数不能当作唯一变异数。旧表头 `VariantID` 和后期的 `VariationID` 不可互换，部分时期两列都没有。
