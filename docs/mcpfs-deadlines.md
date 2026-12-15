# 让慢请求有时间完成

固定版本 [mcpfs 的请求实现](https://github.com/openai/mcpfs/blob/48b359f59fb58b7d679594d42dadaa205fd2e62c/vfs/src/mcp.rs) 给 `resources/read` 和 `tools/call` 各留五秒。这个限制对本地文件读取、远端查询和工具调用同样生效。目录发现、订阅和连接另有超时。Biomount 还为上游请求单独计时，默认等四秒，届时可能返回 `BIOMOUNT_PENDING`。

[补丁](../scripts/mcpfs-patches/request-deadlines.patch) 复用锁定的 rmcp 3.6.0 的请求机制。旧二进制需要重新构建。安装脚本和 VFS 探针在固定提交上使用同一组补丁。自行选择其他 mcpfs 提交时，这组补丁不会应用。

## 本轮默认值

在补丁版上，`biomount mount` 和 [`mcpfs serve`](mcpfs-control.md) 在两个 MCP 时限变量都未显式指定时采用 **5 秒空闲、30 秒总上限**。单服务 `biomount mount` 还会把未指定的 `BIOMOUNT_DEADLINE` 设为 25 秒，给排队、编码和返回留出余量。多服务挂载和独立工具桥保留各自上游的配置。任一时限变量已设置时按下表解析，保留原有上游预算。

可用 `biomount mount DIR --fast-fail-s 4` 或 `mcpfs serve --ctl-sock PATH --fast-fail-s 4 -- PROGRAM` 压测固定时限，覆盖两个 MCP 变量，忽略进度续期。超时不撤销已发生的服务端操作，长任务仍可能返回等待标记。

## 在 Linux 上启用

下面的示例让服务端最多等上游 25 秒。客户端等待进度的空闲期限为 5 秒，单次 RPC 的响应总上限为 30 秒。

~~~bash
scripts/install_mcpfs.sh
mkdir -p "$HOME/bio"
MCPFS_REQUEST_IDLE_MS=5000 MCPFS_REQUEST_MAX_MS=30000 BIOMOUNT_DEADLINE=25 \
  scripts/mount.sh "$HOME/bio"
~~~

| 环境变量 | 默认值 | 适用范围 |
| --- | --- | --- |
| `MCPFS_REQUEST_IDLE_MS` | 5000 毫秒 | 两次匹配进度消息之间，或发出请求到首次进度消息之间的等待时间 |
| `MCPFS_REQUEST_MAX_MS` | 与空闲期限相同 | 即使进度持续到达，客户端也不会接受晚于这个期限的成功响应 |
| `BIOMOUNT_DEADLINE` | 4 秒 | Biomount 上游请求的等待预算，独立于 VFS 设置 |

前两个设置在挂载进程级生效，覆盖该进程下的各个 MCP 服务。只接受十进制整数，要求 `100 ≤ IDLE_MS ≤ MAX_MS ≤ 120000`。无效设置在连接前报错。只改空闲期限即可使用新的固定时限。直接启动底层驱动且没有注入这两个变量时，单次请求最多等待五秒。

总上限严格大于空闲期限时，rmcp 按连接和请求令牌匹配 `notifications/progress`。Biomount 的标准输入输出服务在操作进行期间约每秒发送一次已等待时间。建议将空闲期限设为几秒，为线程调度留出余量。计时消息只说明请求仍在处理中，无法证明上游取得进展或已经读取任何证据。没有进度消息或令牌不匹配时，空闲时限不会延长。

超时后，rmcp 尝试发出取消通知。补丁为排队、响应和取消的整个交换过程设置外层计时器，最多额外给取消 250 毫秒。文件打开、其他 RPC、线程调度和解析不在这一次 RPC 的响应预算内。取消无法保证远端任务停止，也不会自动重新执行工具。遇到 `BIOMOUNT_PENDING` 时后台缓存仍可能继续填充。应检查返回结果，尤其要避免重复执行可能产生副作用的工具。

**证据边界保持不变。** 进度消息、成功返回或普通文件读取都不产生可引用的 ReadSet。需要证明时使用专门的读取或规则求值命令。

## 离线验证

需要本地固定的 mcpfs 源码和缓存好的 Rust 依赖。以下命令从仓库根目录运行，不需要内核挂载。构建包装脚本会在退出时撤销本次临时应用的补丁，并保留用户原有的补丁和暂存变更。

~~~bash
bash scripts/with_mcpfs_patches.sh cargo test --offline --locked \
  --manifest-path third_party/mcpfs/Cargo.toml -p mcpfs-vfs
bash scripts/with_mcpfs_patches.sh cargo build --offline --locked \
  --manifest-path tests/vfs_probe/Cargo.toml --example deadlines
python tests/mcpfs_deadlines.py tests/vfs_probe/target/debug/examples/deadlines
python -m pytest -q tests/test_mcpfs_deadline_patch.py
~~~

如设置了 `CARGO_TARGET_DIR`，探针路径改为 `$CARGO_TARGET_DIR/debug/examples/deadlines`。Rust 测试包括错误令牌、服务端静默、固定时限、持续进度达到总上限，以及取消后的迟到响应。集成探针使用真实的 VFS 和 Biomount 标准输入输出服务，替换两个后端为可重复的本地延时。它验证 5.4 秒的资源读取和 2.4 秒的工具调用均能越过 1.8 秒空闲期限，8 秒的工具调用应在 6.6 秒总上限附近超时。它没有测量实际 FUSE 或虚拟机性能。

## Cancellation and saturated queues

A stdio client can cancel a pending tool or resource request with `notifications/cancelled` and its exact string or integer `requestId`. The server skips queued work, stops reporting progress, interrupts waits for upstream futures and suppresses a cancelled response. Work already in a library or an operating system call can still finish. A shared upstream download can complete for other consumers. Cancellation does not undo effects or rewrite audit history.

Pending calls are bounded per session. An overload returns JSON-RPC error `-32001`. Cancelled queue entries count until drained. A blocked progress writer does not own the active-request registry. Output ordering prevents progress messages after a final reply.
