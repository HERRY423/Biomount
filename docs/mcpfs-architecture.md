# mcpfs 五项升级与实测边界

2026-12-14 · Linux x86-64 · [固定上游 48b359f5](https://github.com/openai/mcpfs/tree/48b359f59fb58b7d679594d42dadaa205fd2e62c) · [技术审阅](strategy-review.md)

**重复调用工具时优先使用常驻套接字。** 已知基因或区间的工作流可按路径读取，需要全库枚举时沿用原目录。要复核一条结论，先通过会话记录定位候选文件，再在固定快照中登记具体字段。对未受信任的作业，虚拟机隔离仍需专门的实机验收。

| 任务 | 操作入口 | 验证范围 |
| --- | --- | --- |
| 避免每次查询都启动 Python | [常驻服务与套接字](mcpfs-control.md)和[请求时限](mcpfs-deadlines.md) | 真实 Linux 进程、并发、超时、非法输入和权限检查。客户端与服务器均核验 UID。一个账号内的进程需要相互信任 |
| 追查程序打开和读取的内容 | [挂载时加 `--observe`](mcpfs-observed.md) | VFS 的文件句柄、实际返回区间和工具摘要。真实 vhost-user 测试跨过 virtqueue，核对了 `READ` 和 `ioctl RUN`。没有作出引用或人工理解的判断 |
| 随机读取大投影 | [一次性文件描述符交接](mcpfs-paged.md) | 已接入单份本机 v2 Parquet，按 64 KiB 块核对至固定根。只读文件描述符留在宿主。其他二进制格式仍需各自验证 |
| 用标识符直接读取资源 | [挂载时加 `--dynamic`](mcpfs-dynamic.md) | 四种 URI 模板，覆盖基因 JSON、摘要、ClinVar 和 GRCh38 短区间。协议撤回、引用回收和容量上限有测试。内核行为待验证 |
| 将冻结材料交给隔离作业 | [`bm exp sandbox doctor / probe / plan / run`](mcpfs-sandbox.md) | 宿主校验镜像、密封输入，已验证只读快照服务和真实后端协商。没有在本机启动 KVM 客体，禁止自动降低隔离级别 |

## 数据与权限如何流动

工具脚本原有的 ioctl、可选的本机控制套接字以及 virtiofs 适配器最终调用同一个 Rust VFS 接口。在一次带控制套接字的挂载内，两个工具入口共用同一服务、缓存和观察记录。另起 `mcpfs serve` 会得到独立会话。工具桥只接受工具名和有界 JSON 对象。

小资源来自 `resources/read`。按实际返回字节计算 SHA-256，已知的版本、组装、VRS 与隐私元数据走扩展属性。每次打开锁定该次字节，只对同一句柄归并读取区间。启用观察时，挂载点下的 `.session/readset.json` 按打开时间固定一份记录。先检查 `truncated`，再看 `scope` 和 `state`。可枚举标识符的摘要仍可能泄露研究兴趣，默认关闭观察。

大文件由操作者指定独立可信的投影 ID 和私有端点。清单与两个只读描述符经 `SCM_RIGHTS` 一次交接。表数据不进入 MCP 的 JSON 或 Base64 链路。宿主每次按范围重新校验，避免把可变文件的旧缓存当作新验证。当前禁用内核的持续页缓存，只记录 `open_only`。按块核验不覆盖未读部分，首次构建证明仍需扫描全表。

动态查找只接纳已认可的模板和严格格式的标识符。已知名字的语法检查在查找阶段完成，覆盖情况在打开时判断。目录不列出基因、VCV 或区间。引用用完后通过 `FORGET` 回收，同一挂载最多保留 4,096 个标识符，并受总节点数约束。资源列表变更会清空内容缓存，下次动态打开重新确认模板。新模板要重挂。此机制不会自动切换已固定的本地数据发布。

隔离作业单独使用只读快照服务，关闭工具、控制套接字、动态扩展和外部文件描述符入口。宿主给 QEMU 的命令固定为 KVM、无虚拟网卡和只读根盘。客体镜像中的受信任初始化程序负责只读挂载 `/bio` 与创建临时 `/work`。没有 KVM 或合适的 QEMU 时返回 2。镜像哈希只标识输入，客体回报也不能代替远程证明。

## 可复跑的检查

从仓库根目录运行。首次构建会下载固定的上游和 Rust 依赖。安装包单独提供 Python 入口，驱动需要独立构建。已有旧驱动时请重建，尤其不要依靠老版本识别新的环境变量。

~~~bash
bash scripts/install_mcpfs.sh
bin=third_party/mcpfs/target/release
bash scripts/with_mcpfs_patches.sh cargo test --workspace --locked \
  --manifest-path third_party/mcpfs/Cargo.toml
bash scripts/with_mcpfs_patches.sh cargo build --locked --release \
  --manifest-path tests/vfs_probe/Cargo.toml --examples
probes=tests/vfs_probe/target/release/examples
python tests/mcpfs_deadlines.py "$probes/deadlines"
python tests/mcpfs_control.py "$bin/mcpfs"
python tests/mcpfs_architecture.py "$probes/architecture"
python benchmarks/mcpfs_lookup.py "$probes/catalog_startup" --genes 20000 --pairs 6
~~~

基础探针只需 Python 标准库。可选的第一条用 PyArrow 写 80 万行合成记录，第二条写稀疏字节样本，在本地计算完整索引并验证跨 GiB 读取。两条命令都在临时目录中修改数据以验证拒绝路径。不要直接将 Rust 测试程序指向生产目录。

~~~bash
python tests/mcpfs_architecture.py "$probes/architecture" --parquet
python tests/mcpfs_architecture.py "$probes/architecture" --sparse-gib 10
~~~

[内核测试](../tests/mcpfs_kernel.py)要求能挂载 FUSE 的 Linux 主机，命令为 `python tests/mcpfs_kernel.py`。退出 77 表示当前环境不能提供该项验证。[定时工作流](../.github/workflows/fuse-smoke.yml)要求真正通过，未把跳过算作成功。KVM 部署另见[镜像准备、初始化与验收](mcpfs-sandbox.md)。

## 测量记录与上线判据

本机 Python 全套 647 项通过，5 项因可选 R 包、BioMCP 或网络命名空间条件缺失跳过，20 条警告。mcpfs Rust 工作区 78 项通过，1 项要求内核挂载的测试按上游设置忽略。源码包和 wheel 通过 Twine 严格检查，在新环境断开包索引安装后重验了模板发现、快照握手与依赖完整性。

- **工具调用**。用同一 HBB 请求区分直接连接、完整命令和冷启动 Python。构建期间首批中位数分别为 1.075、5.635 和 216.861 毫秒，其他批次波动明显。构建结束后再次测量，三者分别为 0.741、4.984 和 179.495 毫秒，完整命令的 P95 为 7.194 毫秒。详见[各批次与 P95](mcpfs-control.md)。未达到稳定的 5 毫秒命令行承诺。5.5 秒受控后端能完成，四秒快速失败按时返回。上游仍可能返回 `BIOMOUNT_PENDING`，保留旧的显式重试入口。
- **按需查找**。6 组交替顺序的配对测试使用同一份含 20,000 个合成基因的物化目录和 release 探针。每次新建 stdio 服务，保留系统缓存。静态与动态的 VFS 连接中位数分别为 1,626.6 与 344.4 毫秒，减少 **78.8%**。首次查找、打开和读取的中位数分别为 14.17 与 2.59 毫秒。每次读取同一条记录，12 份内容摘要一致。目录可见基因由 20,000 降为 0。未达到 100 毫秒启动目标，也未测内核挂载启动。
- **读取观察**。探针先读前 10 字节、重复读取、跳过 10 字节再读到文件尾。日志保留 `observed_partial`。填完缺口才变为 `byte_complete`。释放后保留记录，重复打开独立计数。已验证忘记 inode 后仍能从既有句柄完成读取。工具输入输出和资源内容摘要与独立计算一致。
- **分页验证**。真实 Parquet 为 19,268,197 字节，另有 10 GiB 逻辑长度的稀疏文件。两者均在 1 MiB 资源快照预算下打开。抽查文件头、跨块、跨证明页和文件尾，与本地读取逐字节相符。篡改请求范围外、同一块内的字节后，整个跨块请求失败，其他未受影响的块仍可读取。没有比较真实 10–100 GB 密集表的冷盘吞吐，无法推出十倍提速。
- **系统验收**。后端对固定离线 HBB 快照的 `VHOST_USER_GET_FEATURES` 返回 5637144576。FUSE 在描述符交接后收到 `Operation not permitted`。本机缺少 `/dev/kvm` 和 QEMU。暂不将该运行方式用于要求已验证隔离的敏感工作负载。

[机器可读记录](../benchmarks/results/mcpfs-architecture-linux.json)包含运行环境、输入类型、分项结果和未验证项。正式部署前分别在目标主机复跑内核、负载、冷缓存和隔离检查，并保留未通过的批次。

## 补丁维护

[构建包装脚本](../scripts/with_mcpfs_patches.sh)在固定提交上临时应用七份补丁。新增的 [VFS 补丁](../scripts/mcpfs-patches/biomount-vfs.patch)集中处理资源、元数据、观察和两个适配器的回收。[工具桥补丁](../scripts/mcpfs-patches/control-bridge.patch)负责命令行与控制协议。脚本用独立索引识别已经应用的补丁，只撤销本次添加的部分。已验证空白、旧系列、新系列以及部分暂存的检出状态。自行选择其他上游提交时不应用这套补丁。
