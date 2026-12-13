# 每周收集四个公开数据源

[周度工作流](../.github/workflows/observatory.yml)在每周六 07:37 UTC 运行，也可在主分支手动触发。**默认停用，首次成功只建立基线。** 此后每次与上次成功保留的批次比较。若中间缺期，差量覆盖两个采集日之间的变化。此工作流不签名、不推送 Git 或 GHCR，也不读取个人研究项目。

## 先做离线演练

在仓库根目录安装可选列式依赖后，用两组小样本检查构建与重放。示例中有合成数据，输出属于 `sample`，不能通过全量发布检查。

~~~bash
python -m pip install '.[columnar]' pyarrow==21.0.0
work=$(mktemp -d)
python examples/observatory/demo.py --work "$work/demo"
~~~

## 启用与容量

1. 在 `HERRY423/Biomount` 为该工作流分配专用的 Linux x64 自托管 runner，添加 `biomount-observatory` 标签。限制 runner 组只执行可信主分支的该工作流，隔离来自拉取请求的代码及私有研究。机器需能安装 Python 3.12、访问包仓库及下表的 HTTPS 站点。
2. 在 runner 上准备专属、持久、仅运行账户可读写的绝对目录，例如 `/srv/biomount-public`。不要放在 checkout、临时目录、用户数据目录或挂载项目中。若有多台 runner，共享同一份支持原子重命名的存储。设置仓库变量 `BIOMOUNT_OBSERVATORY_ROOT` 指向该目录。未设置时跳过任务。
3. 每次下载需容纳一份完整原始文件，另为临时 SQLite 排序索引、构建和打包预留空间。2026 年 12 月官方目录列出的单份 VCV gzip 已约 6.1 GB。工作流保留每次成功接收的原始批次，不自动回收。定期检查容量并按复现要求归档历史数据，至少保留 `active.json` 指向的批次和上一批。超时为 720 分钟，需在目标设备实测吞吐和峰值占用。

## 数据来源与校验

[采集脚本](../scripts/observatory_inputs.py)不接受外部 URL，不跟随重定向。它使用独立的网络采集阶段，记录原始字节数、SHA-256、官方地址和可用的校验值。后续构建与验证使用 `bm --mode offline`。

| 本地文件 | 上游与核验方式 |
| --- | --- |
| `clinvar.xml.gz` | [NCBI 全量周度 VCV XML](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/xml/weekly_release/) 及同名 `.md5`。[官方说明](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/xml/_README)指出月初发布时会清空周目录，仅当周校验文件返回 HTTP 404，才使用[当期月度 VCV](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/xml/)及其校验文件。拒绝缺失修改日期、超过 14 天、未来日期或早于已采用版本的文件。 |
| `mane.txt.gz` | [NCBI MANE current](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/) 中唯一符合固定命名规则的 GRCh38 summary。核对响应长度，在解析到文件末尾时校验 gzip。 |
| `hgnc.tsv` | [HGNC Complete Set](https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt) 的 Google Cloud Storage 对象，检查 `x-goog-hash` 中的 MD5。 |
| `retractions.csv` | [Crossref 指定的 Retraction Watch 仓库](https://www.crossref.org/documentation/retrieve-metadata/retraction-watch/)。先向 GitLab 文件 API 发 HEAD 取得提交 ID 与 SHA-256，再按该提交下载 CSV。保留通知种类的区分，更正或关注声明不能算成撤稿。 |

官方 MD5 用于检测下载错误。它无法独立证明发布身份。首次运行通过 `inspect_inputs(scope="full")` 完整解析、校验唯一键并逐源检查最低行数。后续 `build --scope full` 与 `verify --require-full` 使用同样的下限，ClinVar 100 万行、MANE 1 万行、HGNC 3 万行、Retraction Watch 1 万行。任一源两期共享键少于较大一期的 80% 也会停止。这些检查用于发现明显截断或范围变化，仍需复核上游覆盖范围和再分发许可。

## 基线晋级与故障恢复

- 原始数据及 `capture.json` 按 `<run_id>-<run_attempt>` 分目录保存。每次检查两侧原始文件摘要、大小与清单是否对应。候选文件合计不得超过 1,500,000,000 字节，为发布包预留 ZIP 开销。首次没有候选，后续即使没有变化也会有经过验证的清单。
- 仅上传候选目录中的 `manifest.json` 和按内容寻址的 `objects/*.parquet`。工作流产物名为 `observatory-<run_id>-<run_attempt>`，保留 90 天，受仓库保留策略限制。公开仓库的工作流产物也可能被下载，因此只应启用已经确认允许分发的公开投影。原始下载、采集回执及临时索引留在 runner。
- 只有本次检查和必要的上传均成功后，才会原子替换 `active.json`。失败时保留原基线，核对失败步骤和源数据后重新运行整个任务。已成功的采集日期不得重复或倒退。若目录中预期存在基线而指针丢失，应先从备份恢复，避免重新初始化。签名和持久发布需要[另行审批](observatory-publishing.md)。
