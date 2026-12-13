# 在两台机器之间复用公开的结论求值

`bm claim cache` 对两份冻结快照和一份规则计算唯一的 `action_key`。研究者可在另一台机器上用相同输入定位结果、验证发布者并检查每项引用。命中后直接得到与 [`bm claim`](claims.md) 相同的四个文件。整个过程在本地完成。

普通模式复用冻结证据的差异比较和规则求值。已有的 ClinVar 修订、APP 多源面板以及随仓库分发的合成 RNA 表均可演练。`bm claim cache rna` 另可从合成计数输入构建并复用两张统计结果表。当前没有全局公共服务，也没有发布 20 个数据集和 3 个引擎的计算结果。

## 签发、接收与抽验

从仓库根目录执行，需要已安装的 `bm` 和支持 `ssh-keygen -Y` 的 OpenSSH。下列脚本模拟两个研究者，用不同的本地目录存储缓存。教学密钥只用于演练。实际接收方应从独立可信渠道管理允许签名的身份和公钥。

~~~bash
set -eu
work=$(mktemp -d)
export BIOMOUNT_DATA_DIR="$work/local"
python examples/public-drift/claims.py --work "$work/panel"
results="$work/panel/evaluation/claims.json"
base=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["snapshots"]["baseline"])' "$results")
now=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["snapshots"]["current"])' "$results")
set -- --public --baseline "$work/panel/frozen/$base" --current "$work/panel/drift/snapshots/$now" \
       --rules "$work/panel/rules.json"
bm claim cache key "$@" > "$work/key.json"
ssh-keygen -q -t ed25519 -N '' -f "$work/demo"
printf 'lab namespaces="biomount-claim-cache-v1" %s\n' "$(cat "$work/demo.pub")" > "$work/allowed"
bm claim cache build "$@" --oci-layout "$work/sender" --identity lab --key "$work/demo" > "$work/built.json"
cp -R "$work/sender" "$work/receiver"
pin=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["receipt_id"])' "$work/built.json")
bm claim cache use "$@" --oci-layout "$work/receiver" --identity lab --allowed-signers "$work/allowed" \
  --expect "$pin" --out "$work/hit"
bm claim cache use "$@" --oci-layout "$work/receiver" --identity lab --allowed-signers "$work/allowed" \
  --expect "$pin" --replay --out "$work/replayed"
bm claim cache stats --oci-layout "$work/receiver"
~~~

- `key` 先逐文件验证两份快照并解析规则。摘要覆盖有序的两个快照 ID、规则和项目设置摘要、漂移规则版本、软件实现、Python 版本与可执行文件摘要。运行于固定镜像时，两端都应提供 `--container-sha256` 和 64 位小写十六进制摘要。此值由调用者声明，工具无法从进程内证明实际镜像。省略时写入空值，带镜像摘要的请求不会命中它。
- `build` 在本地执行预设比较，生成求值文件和读集，签署包含参数、耗时及输出摘要的 `engine.json`。同一位置的同一键不可覆盖。不同签发者可在各自独立目录保存同一计算，比较 `evaluation_id`。签发者和实测 CPU 时间会影响 `receipt_id`。
- `use` 要求接收者独立持有相同快照与规则。先检查签名、动作和可选回执 ID，再核对文件摘要、结果 ID 和两侧的读集。对频率模板还会核对质量上下文，对 RNA 核对表摘要、特征、细胞类型与列。命中时跳过重算。需要独立复现某次命中时加 `--replay`，逐字节比较四个产物。签名表明指定身份签发了这些结果，无法单独证明判读正确。
- 退出码 0 表示操作成功，1 表示未找到对应键，2 表示验证或输入失败。缓存命中可能包含 `now_false` 或 `undetermined`。请检查 `summary`。新输出目录包含 `claims.json`、`review.tsv` 和前后两个 `*.reads.json`，可用普通的 `bm claim --verify` 再次复核。

## 复用合成 RNA 的读集

接续上面的临时密钥和目录即可运行。此例在两期合成数据中读取汇总差异表，对规则中的特征逐行核验。

~~~bash
python examples/rna/prepare.py --work "$work/rna"
bm claim compile --input examples/claim-cycle/rna.claim --out "$work/rna-rules.json"
pair="$work/rna/workspace/snapshots"
set -- --public --baseline "$pair/baseline" --current "$pair/current" --rules "$work/rna-rules.json" \
       --store "$work/rna-store" --identity lab
bm claim cache build "$@" --key "$work/demo"
bm claim cache use "$@" --allowed-signers "$work/allowed" --out "$work/rna-hit" --replay
~~~

## 从合成计数输入复用两张统计表

沿用上面的演示密钥与允许签名者文件。这里输入研究描述文件，命中时可跳过置换检验和富集计算。缓存包含 `differential.tsv`、`enrichment.tsv` 以及引擎回执和签名。表格按字节核验，`--replay` 会独立执行计算并逐字节比较两份表。

~~~bash
set -- --public --input examples/rna/cells.json --oci-layout "$work/tables" --identity lab
bm claim cache rna build "$@" --key "$work/demo"
bm claim cache rna use "$@" --allowed-signers "$work/allowed" --out "$work/first-tables"
bm claim cache rna use "$@" --allowed-signers "$work/allowed" --out "$work/checked-tables" --replay
bm claim cache stats --oci-layout "$work/tables"
~~~

此入口限定为仓库 `examples/rna/` 中的 `bulk.json`、`cells.json`、`cells-current.json` 和对应的固定输入。它核验描述文件和各原始文件的摘要，在临时目录用同一批字节运行内置引擎。动作键还记录参数、解释器、平台、架构、libc、软件与规则版本。未知描述、改动后的原始计数、真实样本或外部执行器均不在许可范围。普通命中时的表头和行结构检查不能替代重算。

## 存储、计量和公开边界

`--store DIR` 使用 `DIR/<action_key>/`。也可选 `--oci-layout DIR` 将同一组文件保存为 OCI Image Layout，标签等于完整动作摘要。每个文件上限 64 MiB。只解析本地允许的普通文件层，拒绝附带下载地址的层。缓存不包含执行入口，不会按来件运行程序。单独传送一条记录时，可在上面的 ClinVar 例子中用以下命令代替 `cp -R`。已用 ORAS 1.3.2 对两个本地布局做复制验证。

~~~bash
key=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["action_key"])' "$work/key.json")
oras cp --from-oci-layout --to-oci-layout "$work/sender:$key" "$work/receiver:$key"
~~~

`stats` 只在本机 `BIOMOUNT_DATA_DIR/claim-cache-usage` 下按缓存路径和类型累计计数。命中率为成功命中次数除以命中与未命中次数之和。抽验也算命中，节省记为零。验证失败不计为命中或未命中。普通命中的估计节省为签名回执中的生产端计算 CPU 时间减去接收端查找、验证及写出 CPU 时间，最低记零。两端共同的输入快照核验、传输和外部存储费用不在此估算内。计时使用进程 CPU 时间，并在操作系统支持时包含已结束子进程的 CPU 时间。机器性能和发布者自报的计时都会影响结果。

`--public` 表示操作者已核准快照及衍生结果、研究标识、标签、版本名、规则和阈值的再分发。引用可能显示原始路径、研究关注点和观测值。严禁将隐私项目、样本衍生数据或尚未获准公开的规则放入共享缓存。程序会拒绝私有标记、样本标记、脱敏引用、空间研究和内嵌项目结论。RNA 仅接受显式空 `sample_derived`、已核实合成来源、研究身份及全部输入摘要符合仓库样例的 `bulk-demo` 和 `cells-demo`。上述检查无法自动判断未标记数据的权利或来源。此命令没有联网或发布操作。
