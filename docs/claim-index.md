# 用持久化依赖索引筛选待复核断言

`bm claim index` 回答一个问题。给定冻结证据中发生变化的记录键，哪些断言依赖其中至少一项？

结果带有 `candidates_only: true`。命中表示需要复核。它不说明结论是否改变、证据是否充分或研究是否可信。索引不会读取证据正文、比较阈值、生成 ReadSet 或签发证明。正式判断仍要对冻结快照重放规则。既有的 [v2 增量预览](incremental.md) 保持原有行为。

## 从已核验的 v3 求值建立索引

`bm claim v3` 输出的 `dependencies.json` 绑定当前快照及规则摘要。它收录所有分支的记录依赖，包括缺失证据和当次未决定逻辑结果的分支。更新这些记录也可能改变后续判断。私有求值使用脱敏断言名与 `sha256:` 开头的记录键。

下例假定已有 `baseline/`、`current/`、规则和求值目录。先从可信记录取得 `EVALUATION_ID`，在本地重新核验整个求值。另建索引目录，保持证明目录内的文件集合不变。

~~~bash
set -eu
bm claim v3 --baseline baseline --current current --rules rules.v3.json \
  --verify evaluation --expect "$EVALUATION_ID"

deps=evaluation/dependencies.json
deps_pin=$(python -c 'import json; print(json.load(open("evaluation/claims.json"))["files_sha256"]["dependencies.json"])')
mkdir -m 700 local-index
bm claim index build --dependencies "$deps" --dependencies-sha256 "$deps_pin" \
  --out local-index/current.idx > local-index/build.json
pin=$(python -c 'import json; print(json.load(open("local-index/build.json"))["index_sha256"])')
key=$(python -c 'import json; print(json.load(open("evaluation/dependencies.json"))["claims"][0]["dependencies"][0])')
bm claim index query --index local-index/current.idx --expect "$pin" --changed "$key"
~~~

示例选取首个依赖键检查连通性。实际使用时从变更记录取得精确键，多个变更可重复传入 `--changed`。默认只返回从零开始的 `affected_ordinals`，顺序对应依赖清单中的断言顺序。额外传入 `--dependencies "$deps"` 会重新编码整张图，逐字节比对快照、规则、断言身份及依赖，匹配后才额外返回清单里的 `claim_ids`。脱敏名称保持原样。

- 构建时可用 `--dependencies-sha256` 校验输入原始字节。省略它意味着信任本机提供的清单。独立制作的清单也能描述已提取的 v2 依赖，调用方负责覆盖全部前提。
- 首次构建后把 `index_sha256` 保存到独立可信的运行记录。后续查询要求 `--expect`。从待核验的索引临时计算摘要，或者同时信任可被替换的文件与旁边的摘要，不能确认来源。
- 键以 UTF-8 原文精确匹配，区分大小写，不展开通配符和路径前缀。遇到未知键时整批拒绝，应核对变更范围、来源版本及键命名。快照、规则或依赖有变化时新建一代索引。不得用旧索引排除新增依赖。
- 磁盘索引保留摘要、偏移和序号，低熵标识可能被猜出。请使用私有目录。命令行参数也可能被本机其他进程看到，敏感操作宜通过进程内 API 完成。

## 在同一进程重复查询

Python 标准库即可完成构建、验证和查询。下面的可选 Rust 后端提供 C ABI，使用 `ctypes` 在当前进程中运行。仅加载来自可信构建且目录不可被其他人修改的库。摘要匹配不能证明原生代码安全。指定原生后端时，库缺失、摘要不匹配或 ABI 异常都会中止查询。

~~~bash
cargo build --manifest-path rust/claim-engine/Cargo.toml --release --offline --locked --lib
lib=rust/claim-engine/target/release/libbiomount_claim_engine.so
lib_pin=$(sha256sum "$lib" | cut -d' ' -f1)
bm claim index query --index local-index/current.idx --expect "$pin" --changed "$key" \
  --native "$lib" --native-sha256 "$lib_pin"
~~~

这是 Linux 本机构建的示例。外部提供的库需要另行取得可信摘要。未设置 `--native` 时使用纯 Python。下例假设 `pin`、`key`、`lib` 和 `lib_pin` 已作为 Python 变量传入。

~~~python
from biomount.claim_index import Index

reader = Index("local-index/current.idx", pin, native=lib, native_sha256=lib_pin)
ordinals = reader.query([key])
report = reader.report([key])
~~~

每次新建读取器都校验整份文件并检查目录顺序、每项引用范围及全部断言的覆盖。该读取器随后复用同一份不可变内存字节，即使磁盘文件被替换也不会切换版本。其他进程用同一个可信摘要重新打开即可，无需重建倒排表。索引文件上限 256 MiB，最多 1600 万条边，每批最多 65,536 个不同键。格式 `BMIDX001` 采用大端序，116 字节头部含快照、规则和有序断言名称摘要以及三个计数。随后是按键摘要排序的目录和逐键严格递增的 32 位断言序号。

## 离线测量

~~~bash
cargo test --offline --locked --manifest-path rust/claim-engine/Cargo.toml
python -m pytest -q tests/test_claim_index.py tests/test_incremental.py
python rust/claim-engine/benchmark_index.py --claims 1000000 --native "$lib" --native-sha256 "$lib_pin"
~~~

Linux x86-64、Python 3.12.14、Rust 1.100.1 release，在 4 个 CPU 的容器配额下做一次合成测试。100 万条断言、10 万个键、200 万条边。变更 8 个键，两种后端的每次查询均与全扫结果一致，命中 150 条。已准备好依赖清单时，构建并落盘耗时 7.956 秒，文件 11,600,116 字节。

| 操作 | 样本数 | Python 中位数 | Rust 后端中位数 |
| --- | ---: | ---: | ---: |
| 扫描内存中的全部依赖 | 5 | 186.420 毫秒 | 未测 |
| 新建读取器并查询，含摘要及结构校验 | 5 | 330.025 毫秒 | 19.339 毫秒 |
| 同一读取器热查询 | 201 | 63.14 微秒 | 25.51 微秒 |
| 启动新 Python 进程执行完整命令 | 3 | 508.472 毫秒 | 230.223 毫秒 |

新进程和新建读取器测试均可能受操作系统页缓存影响。纯 Python 重开索引在此样本上慢于扫描已经载入内存的依赖图。频繁查询时复用读取器更有利。这里测量的是合成依赖检索，未运行百万条实际 v3 规则，也没有计入解析快照、证明重放或人工复核时间。
