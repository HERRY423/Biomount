# 离线比较两版 ClinVar 索引

维护者可以先找出某个组装上发生变化的 VariationID，再选择需要重新冻结和复核的项目。用 [ClinVar 发布导入步骤](recheck.md#准备-clinvar-发布) 安装两版 `clinvar-variants`。仅在已确认输入覆盖该次发布的全部 VariationID 时加 `--complete-release`。

~~~bash
biomount advisory delta --baseline "$OLD_RELEASE" --current "$NEW_RELEASE" \
  --assembly GRCh38 --out private/clinvar-delta
~~~

命令显式选择两个已安装的版本，默认比较 GRCh38，也支持 GRCh37。它在本地核对两侧原始文件与索引的 SHA-256，并检查索引格式、星级表版本及覆盖声明。任何一侧缺少所选组装时会终止。运行过程不切换活动版本。

新目录中有两份文件。标准输出与 `manifest.json` 一致，包含组装、版本、输入摘要、覆盖声明、各类计数、`delta.jsonl` 的 SHA-256 和清单摘要 `delta_id`。两侧按 VariationID 的数值顺序归并，相同记录仅计数，其他记录逐行写入 `delta.jsonl`。

| `change` | 含义 |
| --- | --- |
| `changed` | 两侧都有此 ID，`changed_fields` 列出 `before` 和 `after` 之间的字段差异。星级缺失保留为 `null`。 |
| `added` 或 `removed` | 仅一侧出现，另一侧声明了完整覆盖且所有组装都没有该 ID。具体原因需回查来源。 |
| `baseline_only` 或 `current_only` | 仅在对应一侧的所选组装中看到，另一侧覆盖有限或在别的组装仍有记录。不能据此推断撤回。 |

比较对象为 `variant_summary` 索引按组装合并后的记录，包括等位基因及位置、分类、审核状态和星级、提交者数、日期、VRS ID 以及可选 VCV 修订号。基因列表、多重位置的原始备选行和 XML 中独有的字段不在比较范围内。位置或修订号变化也会列为 `changed`，所以总数不能直接解读为分类改变数。

差量可能暴露本地面板、版本名称和原始字段，请在受限目录保存。它不能直接作为公共公告安装。项目级影响仍通过 [recheck](recheck.md) 或 [公共公告审计](advisories.md) 复核。

## 复现合成规模测试

在仓库根目录运行。默认每版 10,000 条，第二条命令每版 300 万条，建议临时目录至少留出 1 GiB。

~~~bash
python -m benchmarks.clinvar_delta
python -m benchmarks.clinvar_delta --rows 3000000
~~~

[测试脚本](../benchmarks/clinvar_delta.py) 在独立的临时数据目录生成两份 GRCh38 单组装输入，每 1,000 个 ID 改变一条提交者数。它检查每条变化的 ID 与字段、汇总计数和差量摘要，运行结束后清理临时数据。300 万条应得到 3,000 条变更和 2,997,000 条未变。

`delta_seconds` 计时包含 CLI 参数处理、源文件与索引核验、归并和写盘，排除数据生成、建库与事后校验。`peak_rss_kib` 是 Linux 上独立差量进程的峰值常驻内存，其他平台为 `null`。输入只模拟简短索引行，未覆盖真实发布的字段分布、多组装或 VCV XML 解析开销。

在 Linux、Python 3.12.14、SQLite 3.53.1 下，每版 300 万条的单次测试用时 12.692 秒，峰值 RSS 为 26,176 KiB。变化计数符合预期，`delta.jsonl` 的 SHA-256 为 `30706d4a260df95f563590b4a1bc060a6a8f9bababf64d25adba3e97720c546c`。耗时和内存会随运行环境变化。
