# 用 Rust 增量复核研究规则

当多个结论使用同一观察量时，可以先找出哪些规则受到了影响。比如一项记录的审核星级从 0 变成 1，引用它的规则需要重新求值，但“低于两星”的结果依然成立。命令把重算的规则数和结果发生变化的规则数分开处理。

**增量输出只供筛查。** 需要交付可核验的结论、反例和读取回执时，请运行[完整的 Python 求值](claims.md)。即使预览与完整求值一致，预览也不能替代两份冻结快照和逐项读取回执。

## 离线构建

在仓库根目录使用支持第 4 版锁文件的 Cargo（1.78 或更新）。Rust 程序仅依赖标准库，不随 Python wheel 自动安装。已有 Rust 工具链时，构建和测试均无需联网。

~~~bash
manifest=rust/claim-engine/Cargo.toml
cargo test --manifest-path "$manifest" --locked --offline
cargo build --manifest-path "$manifest" --locked --offline --release
engine="$PWD/rust/claim-engine/target/release/biomount-claim-engine"
"$engine" --benchmark
~~~

## 用历史公开数据验证一次更新、重复导入和回滚

以下命令使用仓库随附的 50 对 ClinVar 历史修订。只需 Python、已构建的二进制文件和 jq。这里直接执行 `python -m biomount.brief_cli`，安装项目后可写成 `bm`。

~~~bash
work=$(mktemp -d)
case_dir="$work/replay"
python examples/public-drift/claims.py --work "$case_dir"
report="$case_dir/evaluation/claims.json"
baseline="$case_dir/frozen/$(jq -er .snapshots.baseline "$report")"
current="$case_dir/drift/snapshots/$(jq -er .snapshots.current "$report")"
python -m biomount.brief_cli admin incremental \
  --baseline "$baseline" --rules "$case_dir/rules.json" --engine "$engine" \
  --current "$current" --current "$current" --current "$baseline" \
  --check-full --out "$work/preview"
jq '.batches[0].affected' "$work/preview/incremental.json"
~~~

每个 `--current` 对应一批更新。变化量按传入顺序与上一批比较，所有判定仍以最初的 `--baseline` 为参照。首次建立索引时会先计算全部基线规则。以下数据来自上述演练。

| 批次 | 改变的观察量 | 重新求值的规则 | 仍满足规则 | 当前为假 |
|---|---:|---:|---:|---:|
| 首次更新 | 18 | 17 | 34 | 16 |
| 重复同一版 | 0 | 0 | 34 | 16 |
| 回到基线 | 18 | 17 | 50 | 0 |

50 条合取规则各检查原分类和原审核分组，共有 100 个观察量。3 条记录的分类改变，15 条记录的星级改变，其中 1 条两者均变。星级改变有 1 条仍在原分组内。表中的“当前为假”仅说明预先定义的条件不再同时成立，不表示临床分类错误。

## 计算与核验范围

- Python 校验冻结快照和 `biomount.claim.v2`，按记录、字段和 VariationID 或频率分层去重。每批使用完整求值器相同的身份、可比性、指针与送达检查。选择器不明确、证据缺失或身份冲突均按未知处理，未知前提阻止整个合取给出确定结果。
- Rust 用反向索引记录每个观察量被哪些规则引用。每批只接收变化的量，合并并去重引用它们的规则，重算后在内存里保留状态。重复引用同一量或同时改变几个前提，都只重算一次相关规则。单次进程退出后不保留索引。
- `--check-full` 额外调用 Python 完整求值与读集校验，逐一核对受影响集合、基线真值、当前真值和状态。只在完全一致时返回 `checked_evaluation_id`。命令正常完成返回 0，输入错误、原生引擎失败或结果不一致返回 2。若要用反例阻断 CI，请使用 `bm claim --fail-on any`。
- 标准输出仅含摘要。可选的 `--out` 在新建受限目录中写入 `incremental.json`，其中 `affected` 只列出本批重新求值的规则。涉及样本或私有项目时，整组使用序号代替名称。即使去掉名称，摘要与变化模式也可能透露研究兴趣。
- 仅运行自己构建或已独立验证的 `--engine`。Python 通过本地管道传入编号、操作符、阈值和投影数值，省略路径、名称及原始记录。原生程序有宿主进程的权限，离线策略不能代替操作系统隔离。数量和星级使用无符号 64 位整数，频率使用双精度数。超出支持范围的输入会停止求值。

## 百万条规则的合成基准

运行上面的 `"$engine" --benchmark` 可复测。构造 100 万条单条件规则和 10 万个整型观察量，每个观察量对应 10 条规则。一次更新其中 100 个量，预期只重算 1,000 条。程序随后全量扫描，逐条核对缓存，数量或结果不符会返回非零状态。

在 Linux x86-64、Rust 1.100.1、release 构建下独立运行五次，五次均一致。构建索引并首次求值的耗时中位数为 346,973 微秒，增量处理为 165 微秒，全量扫描核对为 12,112 微秒。

该基准只测原生进程内计算。Python 仍需遍历快照与唯一观察量，首次传递所有规则，按需核对完整结果。上述数字不包含文件读写、进程启动、跨语言传输、快照验证和读取回执的开销，无法据此估算全库周更的耗时。

## Graph preview

Omit `--engine` for graph inputs. The Python evaluator reads each leaf from
fresh evidence and propagates changes only to affected ancestors. A gap
takes precedence over a decisive logical value. Use `--check-full` to compare
every prediction to a fresh evaluation for each snapshot, including repeat
and rollback batches. This path does not use a native graph evaluator.
