# 跨机构移交与受控查询

接收者关心三件事。收到的文件是否完整，谁对这些内容签名，某份签名最迟何时已存在。下表区分三种核验所需的独立材料。

| 要检查的事实 | 接收者准备 | 命令或结果 |
| --- | --- | --- |
| 文件与指定版本一致 | 独立渠道保存的快照、工作区或包 ID | `--expect` 约束具体版本，防止把较早的有效包当作最新版本 |
| 指定身份的密钥签发了这份收据 | 自己管理的 OpenSSH allowed_signers 文件和明确的身份 | `attest verify` 校验签名并核验目录，`impact trace --bundle` 可在同一次调用中验签并追踪结论 |
| 时间戳机构曾见过这份签名收据的摘要 | RFC 3161 响应文件和可信 TSA 的 PEM 证书链 | 同时给出 `--timestamp` 和 `--tsa-ca`，检查 `timestamp_verified` 和 `tsa_time` |

签名只覆盖特定内容和声明的发布身份。它不能证明分析正确、符合临床用途或允许再分发。收据没有加密功能。请保留原始只读目录，把密钥、信任名单和签名收据留在目录外。移交前按来源条款和项目权限检查文件。

## 离线演练

需要支持 `ssh-keygen -Y sign` 和 `-Y verify` 的 OpenSSH。以下命令在仓库根目录运行。示例用无口令的临时教学密钥，真实交接请使用机构受控的签名密钥。真实接收方应从自己的信任库获取允许的公钥，切勿把来件所附的公钥直接当作信任根。

~~~bash
set -eu
work=$(mktemp -d)
run="$work/demo"
export BIOMOUNT_MODE=offline
python examples/rna/release_demo.py --work "$run" > "$work/events.json"
ssh-keygen -q -t ed25519 -N '' -f "$work/demo-key"
printf 'review@example.org namespaces="biomount-evidence-v1" %s\n' \
  "$(cat "$work/demo-key.pub")" > "$work/allowed_signers"
bundle_id=$(python -c 'import sys,json; print(json.load(open(sys.argv[1]))["bundle_id"])' "$run/handoff.json")
python -m biomount attest sign "$run/handoff" --key "$work/demo-key" \
  --identity review@example.org --expect "$bundle_id" --out "$work/proof.json"
~~~

接收端只需要移交包、收据和独立的信任材料。下面故意换用空数据库目录。

~~~bash
export BIOMOUNT_DATA_DIR="$work/empty"
python -m biomount attest verify "$run/handoff" --receipt "$work/proof.json" \
  --identity review@example.org --allowed-signers "$work/allowed_signers" --expect "$bundle_id"
python -m biomount impact trace --bundle "$run/handoff" --claim figure-2a \
  --receipt "$work/proof.json" --identity review@example.org \
  --allowed-signers "$work/allowed_signers" --expect "$bundle_id"
~~~

`attest sign` 和 `attest verify` 也接受单个快照目录或由 `workspace build` 生成的工作区。工具会检查清单、逐文件摘要和完整文件列表。工作区和移交包还会按当前规则重放比较。重放需要相容的实现版本，不会执行移交包中的脚本。收到未签名的历史包时，原有 `impact verify --bundle DIR --expect ID` 仍可用。只要传入任一验签选项，身份、信任名单、收据缺一就会失败。

收据封装 [in-toto Statement v1](https://github.com/in-toto/attestation/blob/main/spec/v1/statement.md) 和 OpenSSH 签名。`subject` 绑定清单原始字节的 SHA-256，`predicate` 绑定对象类型、项目内的版本 ID、签名身份和签发者自报的 UTC 时间。签名输入是 `projects.json_bytes(statement)` 的 UTF-8 字节，命名空间为 `biomount-evidence-v1`。收据采用规范 JSON，转存请保留原始字节。单独签名没有独立时钟，`timestamp_verified` 默认为 `false`。

### 独立核时

有机构时间戳服务时，用 OpenSSL 生成本地摘要请求。此命令不会发送数据。

~~~bash
openssl ts -query -data "$work/proof.json" -sha256 -cert -out "$work/proof.tsq"
~~~

按所在机构的方式取得响应。给验签命令加上 `--timestamp proof.tsr --tsa-ca approved-tsa.pem`。两项必须一起给出。OpenSSL 先核对响应的签名、证书链和整份收据的摘要，随后 Biomount 检查摘要算法和时间字段。支持 SHA-256、SHA-384 和 SHA-512。验签失败会返回非零状态。TSA 时间只说明这份签名收据最迟于该时刻已存在。没有联网查询吊销状态或透明日志。

### 存储和取用

同一订阅、独立工作区或移交包内部，POSIX 文件系统可通过硬链接共享内容相同且至少 4096 字节的只读副本。新工作区不会链接回原快照，独立移交包也不会链接回订阅目录。不能使用硬链接时会写入独立副本。复制时可用保留硬链接的归档格式，普通 ZIP 解压可能恢复成多份文件。文件内容和 ID 不受这一差异影响。共享副本属于同一 inode，强行改写会影响该目录内所有链接。需要修改时请导出到新的可写路径。

## Managed BioMCP

The optional bridge was checked with BioMCP CLI 0.9.3 on Linux. Install a trusted local copy of `biomcp` and the pinned mcpfs binary. Use a fresh shell for the following example. Running the tools will submit the approved identifier to MyGene.info or UniProt. The offline walkthrough above requires none of these calls.

~~~bash
project=$(mktemp)
cat > "$project" <<'JSON'
{"format":"biomount.project.v1","name":"public-panel","assembly":"GRCh38",
 "privacy":"private","allow_public_ids":true,"genes":["TP53"],"proteins":["P04637"]}
JSON
python -m biomount mount "$HOME/bio" --project "$project" --mode private \
  --govern-peers --with-biomcp --biomcp-public --background
"$HOME/bio/wide/tools/get" '{"entity":"gene","id":"TP53","json":true}'
"$HOME/bio/wide/tools/search" '{"entity":"gene","query":"TP53"}'
"$HOME/bio/wide/tools/get" '{"entity":"protein","id":"P04637"}'
python -m biomount audit egress
fusermount3 -u -- "$HOME/bio"
~~~

- The public profile requires all three peer flags and a live project with `allow_public_ids=true`. A stricter parent policy still applies. Offline mounts, snapshots, workspaces and projects with sample-derived gene or protein lists cannot enable the bridge.
- Only exact project gene symbols confirmed by the local catalog and primary UniProt accessions listed in the project are accepted. The only optional field is a Boolean `json`. The broker refuses free text, variants, user-supplied URLs and extra sections. A future change in the upstream request shape requires a new review.
- The child runs in a separate network namespace. A loopback listener created there is passed to the parent. One authorized call permits one matching GET. The parent builds the HTTPS request from a fixed template, checks the source policy, records the decision before sending and refuses redirects. Caller headers, metadata and arbitrary commands never become HTTP requests. Optional Open Targets context receives a local denial. This can appear as a denied broker request even when the main lookup succeeds.
- This is network isolation for trusted programs. The child retains the operating system user's filesystem permissions. Its results are live peer responses. Freeze evidence through a supported project adapter before relying on a result in a tracked claim.
- The stdio gateway tracks up to 32 requests, limits a frame to 8 MiB, expires requests after 60 seconds and discards malformed peer log lines. The pinned mcpfs client has a shorter 5-second tool deadline. Catalog changes revoke old discovery permissions. A client may still need to refresh its view. Progress tokens are translated in both directions, and client callbacks stay disabled.
