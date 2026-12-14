# 在 mcpfs 中按块读取已固定的 Parquet

Linux 上可把一份 [Biomount v2 列式投影](columnar.md) 暴露为挂载点内的 `local/records.parquet`。读者可直接使用支持随机读取的 Parquet 工具。只向获准读取**整张表**的用户开放挂载点。按块校验不提供行级或列级授权。

## 挂载与读取

需要支持本仓库补丁的 `mcpfs-fusefs`、可用的 FUSE 和 `fusermount3`。接续[离线演练](columnar.md#离线复查一个-clinvar-位点)，沿用可信导出时单独保存的 `id`、临时目录 `work` 和本地发布。外部投影应先用可信本地发布和独立取得的 ID 完整复核。直接读取待挂目录中的 ID 无法防止整个目录被替换。

以下命令在同一 Bash 会话中执行。请使用独立的离线核心，不设置 `BIOMOUNT_PROJECT` 或 `BIOMOUNT_SNAPSHOT`。每次挂载都需要重新启动一次文件描述符服务。

```bash
(
set -e
table="$work/clinvar"
bm admin columnar verify "$table" --expect "$id"
run=$(mktemp -d /tmp/bm-fd.XXXXXXXX)
sock="$run/panel.sock"
bm admin backing "$table" --socket "$sock" --expect "$id" --timeout 60 &
broker=$!
for _ in {1..100}; do
  if [ -S "$sock" ] && [ "$(stat -c %a "$sock")" = 600 ]; then break; fi
  kill -0 "$broker"
  sleep 0.05
done
test -S "$sock"
bm admin mount "$run/mnt" --background --backing-socket "$sock" --backing-expect "$id"
wait "$broker"
trap 'fusermount3 -u "$run/mnt"' EXIT
python - "$run/mnt/local/records.parquet" <<'PY'
import sys
import pyarrow.parquet as pq

with pq.ParquetFile(sys.argv[1], memory_map=False, pre_buffer=False) as f:
    print(f.metadata.num_rows, f.num_row_groups)
    if f.num_row_groups:
        print(f.read_row_group(0, columns=["chrom", "position"]).slice(0, 5))
PY
fusermount3 -u "$run/mnt"
trap - EXIT
rmdir "$run/mnt" "$run"
)
```

`backing` 默认等待 30 秒，允许指定 1 至 3600 秒。端点仅接收一个连接，交接结束后删除。已打开的描述符持续有效，替换文件名不会切换已挂载的数据。若挂载失败或需要更换版本，请使用新端点重新挂载。旧版 mcpfs 可能忽略选项，请确认目标文件确实存在。

## 读取和校验的边界

1. 管理员指定现有的投影目录、独立保存的 64 位小写十六进制投影 ID 和新建的绝对套接字路径。路径最长 107 字节，避免符号链接。父目录须归当前用户所有，权限为 `0700`。套接字权限为 `0600`。Linux 双方用 `SO_PEERCRED` 检查有效 UID。同一 UID 下的其他进程、宿主机和挂载程序均处在信任范围内。
2. 启动时 mcpfs 读取一对显式配置 `MCPFS_BACKING_SOCKET` 和 `MCPFS_BACKING_EXPECT`。Python 服务仅通过本地 `SOCK_SEQPACKET` 一次性交付规范化的清单内容（去除 `projection_id`，至多 64 KiB）和两个只读的 `SCM_RIGHTS` 描述符，依次对应数据与证明。接收端等待响应上限为 3 秒，核对清单 SHA-256、格式、版本字段、文件类型、打开模式及两个文件的长度。数据路径、描述符及文件正文都不经过 MCP。访客和 MCP 服务不能选择宿主路径。
3. 每次读取通过 `pread` 取得覆盖请求的完整 64 KiB 块，末块按实际长度读取。叶摘要为 `SHA256(0x00 || block)`，证明页最多 4096 字节，每页至多 128 个摘要，父摘要为 `SHA256(0x01 || page)`。逐层核对至投影 ID 绑定的根。页脚与首部遵循相同校验。任一相关数据或证明失败，整次请求返回 I/O 错误，先前已验证的片段也不会部分返回。
4. 单次 VFS 读取上限为 1 MiB，跨文件尾时仅返回剩余字节。Rust 返回已验证缓冲区中的请求切片，每次访问重新检查相关块。FUSE 使用 `FOPEN_DIRECT_IO`，宿主机仍可能缓存底层文件，应用也可能预取或重复利用读出的内容。小范围随机读取会放大底层 I/O。此路径有内存复制，未承诺 `mmap` 支持、零拷贝或冷盘吞吐量。

按块读取仅认证实际访问的内容。未读取区域中的损坏可能一直未被发现。挂载阶段不会重算整张表的 SHA-256、重放源记录、重验 Parquet 语义或验证发布者身份。需要这些检查时，请结合 `columnar verify` 与来源审核。单次传递仅支持一份 v2 投影，未开放任意二进制文件、H5AD、远程路径或其他 MCP 服务器。离线策略本身也不提供操作系统级网络隔离。

## 无 FUSE 的测试

```bash
python -m pytest -q tests/test_backing.py
base=$(mktemp -d)
python tests/mcpfs_backing_fixture.py "$base/arrow" --rows 700000
python tests/mcpfs_backing_fixture.py "$base/bytes" --synthetic
python tests/mcpfs_backing_fixture.py "$base/large" --sparse-gib 10
```

第一份样本用 PyArrow 写出真实 Parquet 编码，所有记录均为合成数据。后两份只测试字节读取与证明，不能交给 Parquet 解码器。稀疏文件覆盖 4 GiB 以上偏移和多层证明，生成证明仍会扫描全部逻辑字节。样本没有源登记库，输出 ID 仅用于本地测试。Rust 的 `paged::tests::authenticated_boundary_reads_and_denials` 还检查跨块读取、末块、错误摘要、事后改写和截短。
