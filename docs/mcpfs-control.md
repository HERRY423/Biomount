# 在 Linux 上复用一个 Biomount 工具会话

`mcpfs serve` 启动一个常驻的 MCP 标准输入输出服务，完成一次目录发现。之后每个 `mcpfs invoke` 通过本机 Unix 套接字调用同一会话中的工具。无须挂载权限、`/dev/fuse` 或网络端口。Rust 入口使用 Unix 流套接字、对端 UID 检查和每会话独立凭据。macOS 与 Windows 原生环境没有经过验证。

## 无挂载调用

从仓库根目录运行。需要安装好 Biomount、固定提交的 `rust/mcpfs` 及已缓存的 Rust 依赖。只构建工具助手时用以下命令。完整安装可用 `scripts/install_mcpfs.sh`。

~~~bash
cargo build --offline --locked --release \
  --manifest-path rust/mcpfs/Cargo.toml -p mcpfs
bin="${CARGO_TARGET_DIR:-rust/mcpfs/target}/release/mcpfs"
~~~

下面的子 shell 在私有临时目录下开一个服务，查询两次本地 HBB 记录，然后关闭服务。已准备好服务后，客户端工具名取自 VFS 的 `tools/` 文件名，例如 `gene_lookup`。工具成功时返回 JSON 或原始文本，失败时退出码非零。工具返回的结构化错误仍会写入标准输出。

~~~bash
(
  set -eu
  run=$(mktemp -d /tmp/biomount.XXXXXXXX)
  sock="$run/tools.sock"
  BIOMOUNT_GENES=HBB "$bin" serve --ctl-sock "$sock" --initialize-first -- \
    python -m biomount --mode offline serve &
  pid=$!
  cleanup() {
    kill "$pid" 2>/dev/null || true
    wait "$pid" || true
    rmdir "$run"
  }
  trap cleanup EXIT
  for i in $(seq 1 300)
  do
    test -S "$sock" && test "$(stat -c %a "$sock")" = 600 && break
    kill -0 "$pid"
    sleep 0.05
  done
  "$bin" invoke --ctl-sock "$sock" gene_lookup '{"gene":"HBB"}'
  echo '{"gene":"HBB"}' | "$bin" invoke --ctl-sock "$sock" gene_lookup --pretty -
)
~~~

## 有挂载时复用工具脚本

如果主机已支持 FUSE，挂载时加 `--ctl-sock` 即可在同一 VFS 会话下开放工具。仅用于单个未命名服务。套接字放在挂载点外。下面的示例要求已安装补丁版 `mcpfs-fusefs`。

~~~bash
run=$(mktemp -d /tmp/biomount.XXXXXXXX)
python -m biomount --mode offline mount "$run/bio" --ctl-sock "$run/tools.sock" --observe --background
MCPFS_CTL_SOCK="$run/tools.sock" "$run/bio/tools/gene_lookup" --gene HBB
cat "$run/bio/.session/readset.json"
fusermount3 -u "$run/bio"
~~~

生成的脚本会调用 `mcpfs invoke TOOL_PATH`。仅当设置了 `MCPFS_CTL_SOCK` 时，助手才从 `tools/NAME` 取出工具名，通过指定的套接字调用。请只为单条命令设置该变量，避免同名工具指向其他会话。套接字调用失败时不会自动重试或回退。未设置时沿用 ioctl。两条路径都经过 `Vfs::invoke`，开启观察时记录输入输出摘要，证据范围见[实际读取范围](mcpfs-observed.md)。独立的 `serve` 不提供读取 `.session` 或任意文件的接口。

## 时限与安全边界

- `mcpfs serve --ctl-sock PATH` 在两个 MCP 时限变量都未设置时采用 5 秒空闲、30 秒总上限。有效进度只能延长空闲等待。若设置任一变量，按[时限配置](mcpfs-deadlines.md)解析。指定 `--fast-fail-s 4` 会覆盖两项为 4 秒，支持 1 至 120 的整数。此选项紧跟套接字路径，之后依次可写 `--catalog-budget-mib M`、`--max-nodes N`、`--initialize-first`，再写 `-- PROGRAM [ARGS...]`。
- 这些限制作用于单次 MCP 请求。Biomount 上游仍有独立的 `BIOMOUNT_DEADLINE`，默认 4 秒。按业务需要单独调高。仍可能出现 `BIOMOUNT_PENDING`。超时、断开或结果过大时，请先核实有副作用的调用是否已执行。
- 使用绝对路径，直接父目录必须由当前有效用户拥有、权限为 0700，且不能是符号链接。服务端拒绝覆盖已有条目，客户端要求套接字归当前用户所有、权限为 0600。双向校验连接对端的有效 UID。服务收到 SIGINT 或 SIGTERM 正常退出时清理自己的套接字。异常退出后建议新建私有目录。
- 同一 UID 且能读取会话凭据的进程可以调用会话开放的全部工具，共享服务的凭据和策略。勿用于共享账号的租户隔离，勿转交已连接的描述符。控制通道本身不接受命令行、服务器地址或文件路径。具体工具参数仍受服务端权限约束。
- 每个连接仅一次调用，最多并行处理 8 个连接。第 9 个并发连接会在上传参数前收到忙碌响应。请求名 1–255 字节，参数为最多 1 MiB 的 JSON 对象，响应最多 16 MiB。请求读取与响应发送各限 5 秒。客户端等待回复最多 130 秒，以覆盖可配置的最长 MCP 请求。格式错误、截断及多余数据均拒绝。

The server creates `PATH.token` with 32 random bytes and mode 0600. The helper reads it from the same private directory as the socket. Never copy this file, pass a token on the command line, or distribute it with a report. A normal shutdown removes the socket and credential. A crash may leave both behind. Use a new directory for every session. Processes sharing an account may be able to read the credential.

After peer and directory checks, read one admission byte. `0xa2` means the server is busy and no request has been accepted. On `0xa1`, send the 32 credential bytes, then wait for `0xa1` before sending any tool name or arguments. `0xa3` rejects the credential. Older helpers must be upgraded with the server.

调试原始接口时，长度均按字节用大端序编码。请求由工具名长度（u16）、JSON 长度（u32）、UTF-8 工具名和 JSON 正文依次组成。客户端写完后必须关闭写端，服务端确认 EOF 后才会调用工具。响应依次为状态（u8）、正文长度（u32）和正文。状态 1 为 JSON 成功，2 为 JSON 错误，3 为 JSON 字符串编码的文本。自编客户端也要在发送参数前核验服务端 UID 和端点权限。

## 离线复验

~~~bash
python tests/mcpfs_control.py "$bin"
~~~

脚本使用真实的离线 Biomount 标准输入输出服务检查工具输出、错误、并发、恶意帧、权限及退出清理。另用模拟的 5.5 秒后端检查进度续期和 4 秒快速失败。每次原始套接字调用均新建连接，命令行测量还包含新建进程及收集输出。每次计时的查询都核对 HBB 标识。计时仅描述本机负载和这个小查询，不能外推到网络服务、实际 FUSE 吞吐或其他平台。

### 本机样本

Linux x86-64、Python 3.12.14、Rust release 构建，容器配额相当于 4 个 CPU。每批原始套接字和命令行各 31 次，重新启动 Python 的基线各 11 次。表内为中位数 / P95，单位为毫秒，采用最近秩分位数。11 次样本的 P95 对应最大值。前三批测量期间还有其他构建和测试在运行。前两批使用单独构建的 mcpfs，第三批使用完整工作区构建的同一工具。

| 测量批次 | 进程内直接连接套接字 | 每次启动 `mcpfs invoke` | 每次启动 `python -m biomount … call` |
| --- | ---: | ---: | ---: |
| 第一次 | 1.075 / 2.631 | 5.635 / 7.370 | 216.861 / 385.005 |
| 第二次 | 2.395 / 173.858 | 48.998 / 223.793 | 464.014 / 708.730 |
| 第三次 | 1.113 / 15.258 | 6.201 / 25.932 | 215.585 / 330.779 |
| 构建与测试结束后 | 0.741 / 1.170 | 4.984 / 7.194 | 179.495 / 298.417 |

四批模拟慢工具在 5.520–5.594 秒后成功，启用快速失败后在 4.013–4.020 秒返回超时。即使直接调用的中位数低于 5 毫秒，繁忙主机的尾延迟仍可能大幅增加。完整命令行包含进程启动成本，不能承诺每次低于 5 毫秒。
