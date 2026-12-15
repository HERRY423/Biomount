# 用已知标识直接打开离线资源

适合已知基因、ClinVar 登录号或短区间的分析。动态挂载只在启动时发现少量说明文件、模板和工具。访问路径时，驱动在本地校验名称，FUSE 首次查询文件时仅获取所选叶节点的大小和正文。需要用通配符、`find` 或搜索索引枚举全量基因时，使用普通挂载和物化目录。

## 试用

在 Linux 上先运行 `scripts/install_mcpfs.sh` 构建仓库内的运行时。下列示例需要 FUSE 权限，使用软件包内已有的示例数据。

~~~bash
set -eu
mnt=$(mktemp -d)
python -m biomount mount "$mnt" --dynamic --background
trap 'fusermount3 -u "$mnt"' EXIT
ls -A "$mnt/bio/gene"
cat "$mnt/bio/gene/TP53/record.json"
cat "$mnt/bio/region/GRCh38/chr11:5227001-5227003.fa"
ls -A "$mnt/bio/gene"
~~~

两次列目录都不显示基因符号。已知符号下的文件名可以枚举，如 `ls "$mnt/bio/gene/TP53"`。说明、状态和数据版本位于 `resources/bio/about/`。动态入口直接位于挂载根下的 `bio/`，便于同一挂载中区分静态目录和按需查找。

| 相对挂载点的路径 | 规则与来源 |
| --- | --- |
| `bio/gene/TP53/record.json` 或 `bio/gene/TP53/summary.md` | 首字符为 ASCII 大写字母或数字，后续还可用 `_@.-`，最多 64 个字符。由本地基因资源提供 |
| `bio/clinvar/VCV000018088` | `VCV` 加 9 位数字，排除全零和修订号后缀。优先查询已选中的 `clinvar-variants`，未安装时才采用 `clinvar`。本机需要相应的索引及记录 |
| `bio/region/GRCh38/chr11:5227001-5227003.fa` | `chr` 后接 1–22、X、Y、M 或 MT。坐标从 1 开始，包含两端，最多 9 位且无前导零。区间上限为 10,000 bp 与本机配置中的较小值，并受染色体长度和本地覆盖限制 |

Use `--dynamic` with a single offline server. Plain mounts use the selected releases. With `--live`, mutable aliases follow local updates. With `--project` or `--snapshot`, the two gene templates are confined to declared files. With `--workspace`, they resolve only against the current snapshot. A scoped miss never tries the local catalog. The entrypoint remains listed and canonical resource URIs remain readable. Use normal discovery to enumerate a whole view. A frozen view cannot also follow live updates. Extra servers and arbitrary additional URIs are excluded. A separate local Parquet projection can be supplied alongside any of these views. Its independent digest authorizes the whole table and does not imply membership in the project or snapshot.

## 解析与容量

- 驱动通过 `resources/templates/list` 发现精确匹配的四种 URI 模板，仅启用对端实际声明的子集。未知模板跳过。已知模板的 MIME 类型冲突、重复的已知模板、空白许可集、顶层 `bio` 冲突、超过 8 页、每页超过 64 条、游标超过 1,024 字节或发现耗时超过 5 秒都会使挂载失败。
- FUSE 会在返回文件属性前异步获取动态文件的长度，避免依赖首次文件长度的客户端误判空文件。枚举目录不会读取全部文件。非法名称和服务报告的资源缺失（MCP `-32002`）返回 `ENOENT`，其他读取错误返回 `EIO`。缺少本地数据时请核对已安装版本和覆盖区域，无需放宽网络策略。
- 动态标识与静态目录共享全挂载的 `--max-nodes`（默认 262,144 个节点）。四个模板都启用时，固定目录占 5 个节点，每个基因含目录及两个文件，共占 3 个节点。一个 VCV 或一个区间占 1 个节点。预算不足时新标识返回 `ENOSPC`。已引用的标识保持有效。
- FUSE 和 virtio-fs 使用 `FORGET` 释放查询引用，最后一个引用释放后回收整组目录及文件。操作系统可能在关闭文件后继续保留引用。直接调用 Rust VFS 的客户端也要按成功的 `lookup` 次数（不含 `.` 和 `..`）配对调用 `forget`。重新查找已回收的标识会获得新的 inode，旧 inode 不复用。
- 文件内容使用独立的会话缓存，最多 256 项、16 MiB，最长 30 秒。动态文件启用直接读取，内核的目录项和属性缓存超时设为零。已打开的句柄保留当次读取的字节。若服务发送 `notifications/resources/list_changed`，驱动清空内容缓存，在下次动态打开时重新校验模板。撤回的路径仍可能通过语法校验，重新打开时无法再取得内容。新增模板需重新挂载。

可在 `rust/mcpfs` 目录运行 `cargo test --locked -p mcpfs-vfs dynamic::`，无需挂载即可验证模板分页及撤回、非法输入、目录可见性、引用回收和容量上限。按需查找只控制驱动需要管理的目录规模，本地数据库的覆盖率和查询耗时需要另行测量。

Each mount reserves a separate ceiling for retained MIME and provenance attributes equal to the configured catalog byte budget. An open that would exceed this limit returns `ENOSPC` without discarding the previous revision or recording a successful open. The last lookup reference to a dynamic family releases the charge on `FORGET`. A large file alone does not consume this metadata budget.
