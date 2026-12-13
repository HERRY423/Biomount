# 用 Sigstore 发布和离线核验公共公告

公共公告可以由项目的 GitHub Actions 工作流签发。机构间的 [OpenSSH 移交](verified-handoff.md) 和独立摘要校验继续可用。三个途径都不会把接收者的订阅或研究数据发给发布者。

## 维护者如何发布

[每周任务](../.github/workflows/hybrid-discovery.yml) 只生成候选。启用正式发布前，请保护主分支和工作流文件，并在 GitHub 的 `public-advisories` 环境中配置必要审核人、禁止自行审批、限制为 `main`。**仓库文件无法替你启用环境审批。** 未配置这些保护时，拥有手动调度权限的人可以直接触发签名。建议同时启用不可变 Release。

1. 在本仓库主分支的每周运行中选择 `review-clinvar-…` 或 `review-app-…`。检查来源、公开许可、观察日期、覆盖缺口和变更内容。核对 `biomount advisory verify DIR` 输出的 `feed_id`，保存候选的数字 artifact ID。两个 ID 的用途不同。
2. 从主分支手动运行 [Publish a reviewed public evidence feed](../.github/workflows/publish-advisory.yml)，输入 artifact ID 和审阅通过的 64 位十六进制 `feed_id`。审核者在环境审批时核对这两个输入。工作流限制候选的仓库、分支、生成任务、事件和流名，仅解出单个 `feed.json`，再检查内容及摘要。
3. 工作流使用 GitHub OIDC 和 Cosign 签名，向公共透明日志提交签名材料。验签通过后，版本标签 `advisory-<stream>-<YYYY-MM-DD>` 对应的 GitHub Release 保存原文和独立的 `feed.sigstore.json`。不会自动替换同名发布。日常监控不需要写权限，手动发布作业单独申请 OIDC 和发布权限。

发布会向外部服务公开身份、摘要、签名材料，并公开公告内容。只处理可公开的候选。Release 保留期独立于候选的 90 天有效期。透明日志能核实签名记录，无法恢复被删除的公告原文，也不保证研究结果或版本新鲜度。

## 接收者如何离线核对

预先从受信任的独立渠道安装 Cosign 3（验证接口使用 v3.1.5），并取得通过 Sigstore TUF 验证的 `trusted_root.json`。可在联网的受信任管理机运行 `cosign initialize`，从已验证的缓存导出该文件，按机构流程定期更新并单独分发。不要用公告随附的根文件。根文件包含服务密钥和证书，与 TUF 的 `root.json` 不同。

将同一次发布的两份文件分别保存为 `incoming/clinvar/feed.json` 和 `incoming/feed.sigstore.json`。候选目录中只允许有原始 `feed.json`。按实际路径调整下列命令。

~~~bash
biomount advisory verify incoming/clinvar \
  --sigstore-bundle incoming/feed.sigstore.json --trusted-root /etc/biomount/trusted_root.json
biomount advisory install incoming/clinvar --stream clinvar \
  --sigstore-bundle incoming/feed.sigstore.json --trusted-root /etc/biomount/trusted_root.json
~~~

默认的 `advisory verify DIR` 只检查内容结构和完整性。上面两条命令均要求本地信任根、带 Rekor 包含证明的签名包，以及下列固定的证书条件。

| 条件 | 精确值 |
| --- | --- |
| 证书身份 | `https://github.com/HERRY423/Biomount/.github/workflows/publish-advisory.yml@refs/heads/main` |
| OIDC 签发者 | `https://token.actions.githubusercontent.com` |

可另加 `--expect FEED_ID` 固定接收者认可的具体版本。任一签名选项缺失、混用 SSH 选项、验签失败或 Cosign 不可用均会停止导入，即使指定了正确摘要。核验使用本地临时副本和本地根，安装沿用同一份已验内容并检查流、日期和参照面板。索引中的 `trust.sigstore` 保存身份、签发者和两份验证材料的 SHA-256。请另存原始签名包和信任根供日后复核。核验完成后可继续[本地公告审计](advisories.md)。
