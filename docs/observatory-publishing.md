# 发布和核验每周观测站增量

[采集任务](../.github/workflows/observatory.yml) 生成候选，[发布任务](../.github/workflows/publish-observatory.yml) 由维护者手动启动。发布物仅含规范化的 `manifest.json`、独立签名 `manifest.sigstore.json` 和清单引用的 `objects/<sha256>.parquet`。没有变化时可以没有分片。

## 维护者检查清单

- 保护 `main` 和发布工作流。在 GitHub 配置 `public-observatory` 环境，仅允许主分支、设置必要审核人并禁止自行审批。工作流文件声明了环境名，**环境审批须由仓库管理员启用**。限制 `observatory` 分支和 GHCR 包的写入者，禁止强推和删除。
- 对照采集记录核实四个公共来源 ClinVar、MANE、HGNC 和撤稿记录的版本、完整性、许可与署名要求。必要时用两期输入重新核算。记录独立确认的 `release_id`。行数下限和重合度检查只能发现部分截断问题。
- 选择主分支一次成功运行的 `observatory-<run_id>-<run_attempt>`，在发布任务中填写数字 artifact ID 和对应的 64 位十六进制 `release_id`。审批人应核对这两个输入。只对获准公开的数据运行发布任务。签名会向 Sigstore 公开发布身份和摘要，两个渠道都会分发增量。
- [发布脚本](../scripts/publish_observatory.py) 核对公开仓库、工作流、事件、分支、提交、运行次数和文件范围。签名前执行 `bm --mode offline admin observatory verify DIR --require-full --expect ID` 对应的校验，拒绝样本、错误摘要、额外文件及非标准字段。每个分片上限 32 MiB。为适应单次 Git 推送限制，此发布流程对压缩包及解压总量各设 1.5 GiB 上限。
- 工作流通过 GitHub OIDC 调用 Cosign 签署清单，核验证书和 Rekor 包含证明。清单绑定每个分片的摘要。签名不保证上游数据正确或获准再分发。

## 双通道与重试

1. Git 先写入独立无父提交起始的 `observatory` 分支，路径为 `releases/<release_id>/`。追加提交只使用普通推送，工作流不改动主分支。已有版本必须逐文件一致，重试会重新核验并复用之前的签名。
2. ORAS 在本地生成 OCI 布局，逐个分片作为独立层，先按 OCI 摘要复制到 `ghcr.io/herry423/biomount-observatory`，再为缺失的版本创建 `<release_id>` 标签。若已有标签的 OCI 摘要不一致，任务失败。最后检查匿名客户端可否解析为同一摘要。
3. Git 与 GHCR 之间没有跨服务事务。Git 成功、GHCR 失败时，在候选仍有效期间可用相同输入重新执行发布任务。**GHCR 首次建包通常默认私有**，需管理员按许可审核结果将包设为公开后再试。工作流会串行执行，仍须防止工作流之外的凭据并发改写标签。请独立保存发布日志给出的 OCI 摘要和原始两期输入。

## 接收端核验

下列示例假定已有通过独立渠道核对的 `release_id` 和 `oci_digest`，后者以 `sha256:` 开头。OCI 摘要涵盖签名及分层元数据，与 Biomount 的 `release_id` 用途不同。下载需联网。两种方式任选其一。

~~~bash
oras pull "ghcr.io/herry423/biomount-observatory@${oci_digest}" -o weekly
dir=weekly
~~~

~~~bash
git clone --depth 1 --single-branch --branch observatory --filter=blob:none --sparse \
  https://github.com/HERRY423/Biomount.git mirror
git -C mirror sparse-checkout set "releases/$release_id"
dir="mirror/releases/$release_id"
~~~

在本地准备 `biomount[columnar]`、Cosign 3 和由接收方通过 Sigstore TUF 校验的[独立信任根](public-signatures.md)。显式传入签名文件，缺失时也会失败。两种渠道都用同一命令。

~~~bash
bm --mode offline admin observatory verify "$dir" --require-full --expect "$release_id" \
  --sigstore-bundle "$dir/manifest.sigstore.json" --trusted-root /etc/biomount/trusted_root.json
~~~

证书身份固定为 `https://github.com/HERRY423/Biomount/.github/workflows/publish-observatory.yml@refs/heads/main`，签发者固定为 `https://token.actions.githubusercontent.com`。检查输出中的 `sigstore` 和各来源计数。仅做签名和文件检查时，`replayed` 为 `false`。需要验证增量是否忠实于两期采集时，在命令末尾加 `--baseline OLD_DIR --current NEW_DIR`。公开观测站包与[项目公告](advisories.md)使用各自的格式和证书身份。

## Standalone recipient and release asset

The approved publisher prepares a deterministic `observatory.zip` containing
only the verified manifest, its official Sigstore bundle and referenced
Parquet objects. The GitHub release uses a dated `observatory-YYYY-MM-DD` tag,
leaves the product's latest release intact, and checks a fresh download against
the original bytes. A retry never overwrites an existing release.

Generate the separate action directory with the reviewed wheel's exact hash.

~~~bash
python scripts/distribution.py action channels --version 0.3.0 \
  --expect "$TRUSTED_CHANNEL_MANIFEST_SHA256" --out biomount-watch-action
~~~

Review the generated directory separately. Distribution and public posting
require explicit authorization. The [action guide](../.github/actions/biomount-watch/README.md)
describes offline execution and independent trust. A development checkout can
test the legacy stream action with its installed environment. Regenerate the
standalone action every time the wheel bytes change.
