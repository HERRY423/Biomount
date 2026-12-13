# 独立判读表的签名、验签与计分

`bm claim adjudicate` 在本机离线运行。组织者保管冻结快照、编译后的规则、机器结果和独立取得的 OpenSSH 公钥清单。两位复核者各自收到同一份原始 `cases.json`、经核对的原文和各自的空白表。收表前应隔离算法结果、对方的答案以及任何汇总。仅向此流程提供已获准分享的公开证据。`prepare` 会拒绝样本数据和隐私模式生成的证据。

**验签只能确认事先登记的不同密钥分别签过这些文件。** 它不能证明密钥由不同自然人控制，不能证明盲法、阅读过程、资质、判读时间或结论正确。组织者仍需核对身份与独立性，记录分发和回收情况。测试只使用虚构的案例和临时密钥，不提供真实人工判读结果。

## 准备面板和信任清单

先为 `BASELINE`、`CURRENT`、`RULES` 指定两份冻结快照目录与规则 JSON。若已收到 `prepare` 生成的面板，保留其原始字节。

~~~bash
bm --mode offline claim adjudicate prepare \
  --baseline "$BASELINE" --current "$CURRENT" --rules "$RULES" --out blind
~~~

输出 `blind/cases.json`、`blind/first.tsv` 和 `blind/second.tsv`。面板摘要 `panel_id` 绑定两份快照的标识、规则以及各项观测和读取回执。另附的原文、网页和分发记录不在该摘要内，应另外核对。不同复核者可以按不同顺序收到 TSV 各行，计分按案例标识对齐。不要改动 `cases.json`。

每位复核者应自行保管专用私钥。要求支持 `ssh-keygen -Y` 的 OpenSSH 和普通 Ed25519 密钥。组织者通过独立渠道核对公钥与指纹，再在受控位置维护 `allowed_signers`。以下三行是格式示意，需替换公钥占位符。不要将随回传表单附送的清单直接用作信任根。

~~~text
reviewer-a namespaces="biomount-review-v1" ssh-ed25519 <A_PUBLIC_KEY_BASE64>
reviewer-b namespaces="biomount-review-v1" ssh-ed25519 <B_PUBLIC_KEY_BASE64>
reviewer-c namespaces="biomount-review-v1" ssh-ed25519 <C_PUBLIC_KEY_BASE64>
~~~

事先固定每个角色对应的签名身份。清单必须显式列出指定的身份。只有通配符记录或证书均无法通过。严格模式分别比较三类信息，即 TSV 复核者代号、预先指定的签名身份和签名内的原始公钥。每一类在已提交的各个角色间都必须互不相同，代号及身份的去重忽略大小写。同一把密钥即使登记多个身份也无法通过。使用与发布、缓存签名分开的命名空间 `biomount-review-v1`。

## 复核者独立签收

保留 TSV 的四列 `panel_id`、`claim`、`reviewer`、`decision`。每张表使用一个代号，全部行独立判读后再签名。代号可与签名身份不同。每个案例选用 `still_holds`、`now_false`、`baseline_false` 或 `undetermined` 中的一项。保留无法判定项，禁止漏填和重复。签名前应核对组织者给出的面板摘要及对应原文。

以下命令由第一位复核者在自己的设备上运行。`PANEL` 指向原始 `cases.json`，`MY_FORM` 指向已完成的 TSV，`MY_KEY` 指向本人的私钥。

~~~bash
bm --mode offline claim adjudicate sign \
  --panel "$PANEL" --form "$MY_FORM" --role first \
  --identity reviewer-a --key "$MY_KEY" --out first.receipt.json
~~~

第二位复核者独立运行同一命令，使用 `--role second`、`--identity reviewer-b` 和新的 `second.receipt.json`。分别交回本人 TSV 和对应回执，私钥留在本机。签名绑定面板、角色、签名身份、复核代号及 TSV 全部原始字节的 SHA-256。签名后即使只改变行序、换行或编码也会导致核验失败。回执含明文身份及代号，需限制访问。

## 组织者核验与仲裁

`TRUST` 指向已独立核对的 `allowed_signers`，`FIRST` 和 `SECOND` 指向两份已完成的 TSV。以下示例假设各回执已置于当前安全工作目录。每次输出都使用新目录。

~~~bash
set -- --baseline "$BASELINE" --current "$CURRENT" --rules "$RULES" \
  --strict --allowed-signers "$TRUST" --min-agreement 0.95 \
  --first "$FIRST" --first-identity reviewer-a --first-signature first.receipt.json \
  --second "$SECOND" --second-identity reviewer-b --second-signature second.receipt.json
bm --mode offline claim adjudicate score "$@" --out initial
~~~

计分时从两份快照和规则独立重建面板。未通过验证时不生成计分报告。不提供 `--strict` 仍可按原方式对未签名的表单计分，报告明确标为 `authentication=unauthenticated`、`signatures_verified=false`。提供任一验签参数后不可省略 `--strict`。

若 `initial/score.json` 中 `scored=false`，则仅输出复核者间统计、签收信息和待仲裁的 `initial/arbitrate.tsv`，不显示算法答案。将空白仲裁表、同一面板和对应原文交给第三位复核者。第三人独立填写后按上述方式使用 `--role arbitration`、`--identity reviewer-c` 签至 `arbitration.receipt.json`。仲裁签名允许面板的非空子集，计分时要求该子集恰好等于两份已签原表的全部分歧。没有分歧时无需第三份表。

收到仲裁人的表单 `THIRD` 和回执后，组织者在保留上面 `set --` 参数的同一个 shell 中重新核验全部材料。

~~~bash
bm --mode offline claim adjudicate score "$@" \
  --arbitration "$THIRD" --arbitration-identity reviewer-c \
  --arbitration-signature arbitration.receipt.json --out resolved
~~~

严格验签成功时记录 `authentication=distinct_trusted_keys`、`signatures_verified=true`、信任清单摘要和各份表单、回执、身份与公钥的摘要。身份摘要可能被猜出，报告仍应受控保管。两种模式都保留 `reviewer_identity_verified=false`。

## 统计与退出码

| 比较对象 | 原始一致率 | Cohen’s κ | 描述性 Wilson 95% 区间 |
| --- | --- | --- | --- |
| 两名初评者，仲裁前 | `reviewer_agreement` | `reviewer_cohens_kappa` | `reviewer_wilson_95` |
| 最终参考结论与算法，全部分歧解决后 | `agreement` | `cohens_kappa` | `wilson_95` |

四个类别等权计入。κ 按 `(观察一致率 − 机会一致率) / (1 − 机会一致率)` 计算，机会一致率为两侧各类边际比例乘积之和。若双方全选相同的单一类别，κ 为 `null`。Wilson 区间假设案例独立，同一变异、基因或数据源的相关性可能使区间偏窄。固定面板结果不能直接外推到总体。

`score` 返回 0 表示已完成且最终一致率达到 `--min-agreement`，默认比较点估计与 0.95。返回 1 表示仍待仲裁或最终一致率未达阈值，可查看 `scored` 区分。返回 2 表示输入或验签失败。门槛不使用 κ 或置信区间下限。
