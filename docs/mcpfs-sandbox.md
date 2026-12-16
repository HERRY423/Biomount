# Inspect a frozen snapshot in an experimental KVM guest

`bm exp sandbox` is an optional Linux x86-64 experiment. It accepts a verified local snapshot and the name of a job preinstalled in the image. The host starts an offline stdio service. `mcpfs-virtiofs` supplies resources to QEMU over a private Unix socket. The guest has no virtual network adapter or writable host directory. It keeps temporary results in guest memory. The host records only completion status from the guest.

**Validation status.** A real `mcpfs-virtiofs` backend negotiated vhost-user features with an offline HBB snapshot. The test host lacked `/dev/kvm` and QEMU. Guest boot, mounting and isolation still need verification on a KVM host. The repository supplies neither a kernel nor a root image. Every record reports `attested=false`. See [known probe limitations](mcpfs-architecture.md#experimental-sandbox-remains-blocked) before testing. Use only nonsensitive data.

## Check prerequisites, inputs and execution

1. On a trusted host, use a dedicated non-root account and the [build script](../scripts/install_mcpfs.sh) to compile the in-tree backend. Supply an absolute path with `--backend`. QEMU defaults to `/usr/bin/qemu-system-x86_64`. Override it with `--qemu` and a trusted absolute path. The host must support KVM, seccomp, shared memfd and vhost-user-fs. Missing requirements cause exit 2. No fallback to TCG, a host mount or direct execution is attempted.

```sh
backend="$PWD/rust/mcpfs/target/release/mcpfs-virtiofs"
bm exp sandbox doctor --backend "$backend"
```

2. Check a dedicated backend on Linux x86-64, even without KVM. Set `SNAPSHOT_DIR` to the delivered snapshot directory. Obtain the full `SNAPSHOT_ID` independently from a trusted handoff record. Computing a digest from the incoming directory alone cannot detect substitution.

```sh
bm exp sandbox probe --backend "$backend" \
  --snapshot "$SNAPSHOT_DIR" --expect "$SNAPSHOT_ID" --timeout 30
```

`vhost_features_received` means the probe connected, received a GET_FEATURES response containing VIRTIO_F_VERSION_1 and observed a clean backend exit. It uses a single connection to a dedicated instance. This check never starts a guest or reads a guest mount.

3. Set `KERNEL` and `ROOTFS` to the Linux bzImage and **raw** SquashFS or EROFS image. Set `KERNEL_SHA256` and `ROOTFS_SHA256` to the corresponding reviewed release digests in 64-digit lowercase hexadecimal form. The kernel limit is 128 MiB and the root image limit is 2 GiB. Both paths must end in regular files, with no final symlink. `plan` rechecks the snapshot and images without spawning processes. `inputs_verified_only` confirms inputs alone. Inspect `checks` for missing host requirements.

```sh
set -- --backend "$backend" --snapshot "$SNAPSHOT_DIR" --expect "$SNAPSHOT_ID" \
  --kernel "$KERNEL" --kernel-sha256 "$KERNEL_SHA256" \
  --rootfs "$ROOTFS" --rootfs-sha256 "$ROOTFS_SHA256" --job check --timeout 120
bm exp sandbox plan "$@"
```

4. Only on a host satisfying every prerequisite, run with the same arguments in the same shell.

```sh
bm exp sandbox run "$@"
```

`run` verifies the inputs again. It hashes the images while copying them into separate memfds, then seals the verified copies against writes, resizing and further seal changes. QEMU reads the copies through inherited descriptors and opens the raw root disk read-only. Reserve memory for both copies, 1 GiB of guest RAM and process overhead. The timeout ranges from 1 to 3,600 seconds. Its clock starts just before backend launch, after snapshot and image verification. On timeout the host signals child process groups, forces termination if needed and waits briefly for cleanup.

## Trusted image requirements

Build the kernel with virtio-pci, virtio-blk, virtio-fs, the root filesystem driver, a serial console, automatic devtmpfs mounting, procfs, sysfs, tmpfs and poweroff support. The whole root disk appears directly as `/dev/vda` without a partition or external initrd. Include the directories, commands and runtime libraries used below. The configured mcpfs guest helper is `/usr/local/bin/mcpfs`. This read-only check does not call it.

`/sbin/biomount-init` runs as PID 1 and receives the job name and snapshot ID. The following minimal image-side check uses `setpriv` from util-linux. Fix the list of approved jobs at image build and review time. A name must start with a lowercase ASCII letter and contain 1–48 lowercase ASCII letters, digits, underscores or hyphens. Never interpret the name as a command or use it to construct an executable path.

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

The host requires zero exit codes from QEMU and the backend and exactly one serial completion line matching the job and snapshot. A missing or duplicate line, timeout, more than 64 KiB of serial data or process failure prevents success. The JSON omits raw serial output, child errors, host paths and environment credentials. `guest_reported_success` is the guest’s own report. Job name, snapshot ID, sample flag and image digests can still link records to a project. Protect them accordingly.

## Risks and acceptance checks

- Trust extends to the host, QEMU, backend, image builder and digest provider. Digests cannot provide hardware attestation or establish that a guest ran a particular program. The trusted image controls mount options, privilege reduction, job restrictions and cleanup.
- Child processes use a fixed environment and private temporary directory. The offline stdio service checks the pinned snapshot ID and verifies every file read. It exposes an empty tool list and rejects tool calls. Live sources, arbitrary external MCP addresses and host result directories are excluded. A guest can read **all listed resources** in the snapshot, including source bytes, skills and potentially sample-bearing files. Use only snapshots cleared for transfer.
- Removing virtual adapters limits ordinary guest network paths. The host backend remains trusted. Serial status and timing can communicate information. Host swap, crash dumps and privileged processes may retain content. This design offers no guarantee against leaks or a malicious host. Sensitive environments need independent host isolation, network policy and retention controls.
- Before release, repeat the checks with a nonsensitive snapshot on real KVM. Confirm that the guest can read the intended index, cannot write to the evidence, sees only loopback and loses `/work` contents after reboot. Separately try an invalid digest, a failed job, a missing completion line and a timeout. Each must return 2 with no orphan processes or sockets. [Automated tests](../tests/test_sandbox.py) cover host orchestration and the real snapshot service. Simulated processes cannot demonstrate guest isolation.
