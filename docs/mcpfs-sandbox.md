# 通过 mcpfs 在 KVM 客体中只读检查冻结证据

`bm exp sandbox` 是可选的 Linux x86_64 实验入口。它只接受一个已核验的本地快照和镜像中预装的作业名。宿主启动离线 stdio 服务，`mcpfs-virtiofs` 将资源通过私有 Unix 套接字提供给 QEMU。客体没有虚拟网卡，没有可写的宿主目录，临时结果只放在客体内存中。宿主只接收完成状态。

**验证边界**　本轮已用真实 `mcpfs-virtiofs` 和离线 HBB 快照完成 vhost-user 特性协商。开发机缺少 `/dev/kvm` 和 QEMU，客体引导、挂载和隔离仍需在具备 KVM 的宿主上验收。仓库没有预制内核或根镜像。所有记录都标明 `attested=false`。

## 四步检查

1. 使用独立的非 root 账户和可信宿主。按仓库的 [构建脚本](../scripts/install_mcpfs.sh) 编译固定版本的后端。安装包用户用 `--backend` 指向绝对路径。QEMU 默认是 `/usr/bin/qemu-system-x86_64`，可用 `--qemu` 提供可信的绝对路径。需支持 KVM、seccomp、共享 memfd 及 vhost-user-fs。检查缺项会返回 2，不会尝试 TCG、普通宿主挂载或直接执行作业。

```sh
backend="$PWD/third_party/mcpfs/target/release/mcpfs-virtiofs"
bm exp sandbox doctor --backend "$backend"
```

2. 单独检查后端。在无 KVM 的 Linux x86_64 主机也可运行这一步。先从受信的交付记录取得快照目录 `SNAPSHOT_DIR` 和完整快照 ID `SNAPSHOT_ID`。后者应由独立可信记录固定。根据待核验目录现算的摘要无法鉴别替换。

```sh
bm exp sandbox probe --backend "$backend" \
  --snapshot "$SNAPSHOT_DIR" --expect "$SNAPSHOT_ID" --timeout 30
```

`vhost_features_received` 表示服务连接成功、后端返回了带有 VIRTIO_F_VERSION_1 的 GET_FEATURES 回复且正常退出。这里只占用一个独立后端的一次连接，没有创建客体或读取客体挂载点。

3. 从已审核的发布记录取得 Linux bzImage 和**裸** SquashFS 或 EROFS 根镜像的 SHA-256。摘要都是 64 位小写十六进制。内核上限 128 MiB，根镜像上限 2 GiB。两个源文件必须是常规文件且最后一级不能为符号链接。`plan` 重新校验快照及两份文件，不创建子进程。`inputs_verified_only` 只表示输入通过校验，宿主缺项仍列在 `checks` 中。

```sh
set -- --backend "$backend" --snapshot "$SNAPSHOT_DIR" --expect "$SNAPSHOT_ID" \
  --kernel "$KERNEL" --kernel-sha256 "$KERNEL_SHA256" \
  --rootfs "$ROOTFS" --rootfs-sha256 "$ROOTFS_SHA256" --job check --timeout 120
bm exp sandbox plan "$@"
```

4. 在满足全部条件的宿主上用同一组参数执行。

```sh
bm exp sandbox run "$@"
```

`run` 会再次验证输入。它一边计算摘要一边将镜像复制到两个 memfd，核对后禁止写入、扩缩和进一步修改密封状态。QEMU 只通过继承的描述符读取这两份复制件，根盘以 raw、只读模式加载。宿主需为镜像复制件、1 GiB 客体内存和进程开销预留空间。启动预算为 1 至 3600 秒，从启动后端前开始计时，不含快照和镜像校验。超时退出时向子进程组发送终止信号，必要时强制结束并短暂等待回收。

## 可信镜像契约

内核需内建 virtio-pci、virtio-blk、virtio-fs、根文件系统驱动、串口控制台、devtmpfs 自动挂载、procfs、sysfs、tmpfs 和关机支持。根盘直接作为 `/dev/vda`，没有分区和外部 initrd。镜像需预置下例用到的目录、命令及其运行库。mcpfs 的 guest-helper 配置为 `/usr/local/bin/mcpfs`，只读检查无需调用它。

`/sbin/biomount-init` 作为 PID 1 接收作业名和快照 ID。以下是镜像内的最小检查脚本，使用 util-linux 的 `setpriv`。构建和审核镜像时应固定允许的作业。作业名限定为字母开头的 1 至 48 个小写 ASCII 字母、数字、下划线或连字符。不得把它解释成 shell 命令或拼接成可执行路径。

```sh
#!/bin/sh
set -eu
export PATH=/usr/sbin:/usr/bin:/sbin:/bin
trap 'poweroff -f' EXIT
[ "$#" -eq 2 ] && [ "$1" = check ] || exit 1
mount -t proc proc /proc
mount -t sysfs sysfs /sys
mount -t virtiofs -o ro,nodev,nosuid,noexec mcpfs /bio
mount -t tmpfs -o size=128m,mode=0700,uid=1000,gid=1000,nodev,nosuid,noexec tmpfs /work
for dev in /sys/class/net/* ; do
    [ "$dev" = /sys/class/net/lo ] || exit 1
done
cd /work
export HOME=/work TMPDIR=/work
setpriv --reuid=1000 --regid=1000 --clear-groups --no-new-privs \
  /bin/sh -ec '
    index="/bio/resources/bio/snapshot/$1/evidence.json"
    test -s "$index"
    test ! -w "$index"
    cat "$index" > /work/readback
    test -s /work/readback
  ' check "$2" </dev/null >/dev/null 2>&1
printf '\nBIOMOUNT_OK %s %s\n' "$1" "$2" > /dev/ttyS0
```

宿主要求 QEMU 和后端退出码都为零，并且串口中只出现一次与该作业、该快照匹配的完成行。缺行、重复行、超时、串口超过 64 KiB 或任一进程失败都会拒绝成功。未将串口原文、子进程错误、宿主路径或环境凭据写入 JSON 记录。成功状态 `guest_reported_success` 表示客体自报完成。宿主记录包含作业名、快照 ID、样本数据标志、两份镜像摘要等，可能具有可关联性，请按项目敏感级别保管。

## 风险与验收

- 宿主、QEMU、后端、镜像构建者与摘要来源均需信任。摘要校验无法提供硬件远程证明，也无法证明客体执行了某个特定程序。受信的镜像负责挂载参数、权限降低、限制作业与清理。
- 子进程使用固定环境和私有临时目录。stdio 服务以 offline 模式运行，复核指定快照 ID，逐次校验读取的文件。工具列表为空，拒绝工具调用。没有实时数据源、任意外部 MCP 地址或宿主结果目录。客体可以读到快照**全部**已列出的资源，包括来源字节、技能和可能含样本信息的文件。仅使用获准交付的快照。
- 无虚拟网卡只限制客体常规网络路径。宿主后端仍是信任边界。串口状态和时序可能携带信息，主机交换分区、故障转储及特权进程可能保留内容。未承诺零泄露或抵御恶意宿主。高敏环境还需独立的宿主隔离、网络与数据留存控制。
- 发布前用非敏感快照在真实 KVM 上执行上述检查。确认能读预期索引、无法写入证据、只能看到回环网络、重启后 `/work` 内容消失。再分别替换一个摘要、让作业失败、取消完成行并触发超时，核对每种情况返回 2 且无残留子进程或套接字。[自动化测试](../tests/test_sandbox.py) 覆盖宿主编排和真实快照服务，模拟进程的成功不计入客体验收。
