# 在 mcpfs 中核对实际读取范围

在 `biomount mount` 加上 `--observe`，或启动仓内 VFS 时设置 `MCPFS_OBSERVE=1`。默认关闭。开启后，挂载根目录的 `.session/readset.json` 展示当前 VFS 实例看到了哪些资源读取与工具调用。它适合查找需要正式登记的证据，不能自动证明某个人读懂了文件、使用了某个字段或认可了结论。

## 在单用户 Linux 挂载中试用

先用 `scripts/install_mcpfs.sh` 构建仓内运行时。下面的操作需要可用的 FUSE 挂载权限。示例使用公开的说明文档，不需要项目资料。每次开启使用独立目录。

~~~bash
set -eu
work=$(mktemp -d)
mnt="$work/bio"
python -m biomount --mode offline mount "$mnt" --observe --background
trap 'fusermount3 -u "$mnt"' EXIT
python - "$mnt" <<'PY'
import json, os, sys
from pathlib import Path

root = Path(sys.argv[1])
doc = root / "resources/bio/about/README.md"
journal = root / ".session/readset.json"
with doc.open("rb", buffering=0) as data:
    print(data.read(12))
    print(json.loads(journal.read_bytes())["resources"])
    data.read()
print(json.loads(journal.read_bytes())["resources"])
for key in sorted(os.listxattr(doc)):
    if key.startswith("user.bio."):
        print(key, os.getxattr(doc, key))
PY
~~~

同一文件描述符先读前缀再读完，通常先显示 `observed_partial`，随后显示 `byte_complete`。每次重新打开观察文件取得一份新快照。同时最多保留 8 份观察快照，另受适配器的打开数和快照总字节上限约束。打开观察文件本身不产生新的资源观察。内核预读、缓冲和客户端行为会影响 VFS 看到的请求，不宜用 `head` 输出的字符数预测实际覆盖范围。

## 元数据不混入文件正文

- 小资源打开后，`user.bio.sha256` 对应实际取得的内容字节。上游通过 `_meta.biomount` 提供适用字段时，还可读取 `user.bio.release`、`user.bio.assembly`、`user.bio.vrs_id`、`user.bio.privacy_class`。服务方声明仍需独立核验，隐私标签本身不执行访问控制。
- `/local/records.parquet` 在挂载根下提供 `user.bio.projection_id` 和 `user.bio.merkle_root`。投影可能包含多个等位基因，整个文件没有单个 `user.bio.vrs_id`。
- 属性缺失时保留未知。路径上的属性可能随刷新而变，核查某次打开的具体版本时以该句柄的内容摘要为准。

## 如何阅读记录

`biomount.observed.v1` 的范围为 `vfs_calls_only`。每个小资源的 `fh` 标识一次打开，`sha256` 对应该次打开固定的内容，`uri_sha256` 是资源 URI 的 UTF-8 摘要。多次打开各自核算，同一 URI 的两个句柄不能拼成一次完整读取。每段 `ranges` 是左闭右开的字节区间，表示 VFS 成功选出的字节，已合并重叠、相邻及重复读取。

| 记录 | 可得出的结论 |
| --- | --- |
| `open`，`scope=vfs_bytes` | 已打开，尚未计入任何非空返回。空文件和仅在文件末尾读取也保留这个状态 |
| `observed_partial` | 同一句柄有一部分字节范围未覆盖。重复读同一段不会增加覆盖量 |
| `byte_complete` | 该句柄的非空返回并集覆盖从 0 到文件长度的全部字节。无法据此确认上层应用收到全部字节、科学家阅读或图表引用 |
| `coverage_overflow` | 该句柄超过跟踪限额，或出现越界、标识冲突等不一致。后续读取不能恢复为完整 |
| `scope=paged_bytes` | Successful VFS byte ranges and a projection ID. This cannot identify a row, record or citation. Legacy `open_only` exports carry no ranges. |

`released` 与覆盖状态分开。释放后保留原有观察，关闭 VFS 时内存中的记录消失。观察范围是整个实例，共享挂载时不可按用户、PID、任务或客户机划分记录。分开研究时请分开进程和挂载。

工具记录在 `tools` 中。通过 `Vfs::invoke` 得到结果后，保存句柄、工具名称摘要、参数摘要、输出摘要及 `json`、`text` 或 `error` 状态。参数摘要对应 Rust 的紧凑 JSON 参数对象，输出摘要对应 VFS 的原始结果字节，文本结果包含 JSON 字符串编码。终端的缩进、解码和换行可能改变最终显示。输入校验前被拒、未返回结果的调用和其他进程绕过该 VFS 的访问不在此范围。

## 限额和引用边界

单个实例最多保存前 8,192 次资源打开和前 4,096 次工具返回。每个小文件句柄最多同时跟踪 32 段互不相邻的区间。超过限额或遇到无法可靠归属的并发读取时，`truncated` 会设为 `true`。另有 `dropped_resources` 和 `dropped_tools` 分别统计未收录的打开和调用结果。即使计数为 0，也要先检查 `truncated`。检查失败时请缩小工作范围并在新实例中重试。

记录不写入原始 URI、工具名、参数或正文。可枚举的标识、低熵输入、摘要组合与访问大小仍可暴露研究兴趣。仅向同一受信任范围开放，共享给不受信任的使用者时保持关闭。若需留存，请将快照写到挂载点外的受控目录，并核对记录是否发生截断。保存的 JSON 没有签名或防回滚保证。

正式引用需要在指定的冻结快照上用 [`evidence read` 和 `evidence cite`](evidence-workspace.md#核对原值与登记引用) 选择并绑定相应字段。软件可以重放已登记条件，科学结论仍需独立判断。

## Incremental export

Open `.session/events.ndjson` for a pinned prefix of the append-only session history. Reopen to see later events. Sequence numbers start at zero. The stream records opens, successful nonempty ranges, releases and tool results. A dropped record or exhaustion of the 16 MiB stream limit produces a terminal truncation event. A client must reject a discontinuous or truncated stream. A saved prefix needs its own trusted digest. Closing a mount discards both views.

`bm.session(observed=...)` accepts either view. For a reviewed draft, copy the export off the mount and use `bm claim draft --observed FILE --expect-observed SHA256`. The selected snapshot must match the URI, size and actual digest. Repeated tool invocations on one handle remain separate observations. A draft still needs an explicit field and predicate before compilation. Cached pages and read-ahead cannot attribute a claim to an application.
