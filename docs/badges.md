# 给一条可复核条件签发限时徽章

`bm claim badge` 在本地检查另一份冻结快照中的证据是否仍满足基线指定的一条规则。每枚徽章可以关联一张图。图表的其他前提、整篇论文、临床结论、研究质量与撤稿状态都超出签名范围。

## 用历史修订重放一次

在已安装本项目和 OpenSSH 的源码根目录用 Bash 运行。示例生成一次性演示密钥，真实订阅请通过独立渠道核对受信公钥和签名人身份。未安装 `bm` 时可用 `python -m biomount.brief_cli`。

```bash
work=$(mktemp -d)
python examples/public-drift/claims.py --work "$work/case"
ssh-keygen -q -t ed25519 -N '' -f "$work/demo-key"
printf 'editor@example.org %s\n' "$(cat "$work/demo-key.pub")" > "$work/allowed_signers"
observed=$(date -u +%F)

evidence=(--baseline "$work"/case/frozen/[0-9a-f]*
          --current "$work"/case/drift/snapshots/[0-9a-f]*
          --rules "$work/case/rules.json" --claim VCV000598618)
trust=(--identity editor@example.org --allowed-signers "$work/allowed_signers")
issue=(--public --key "$work/demo-key" --identity editor@example.org
       --observed "$observed" --valid-days 7)

bm claim badge build "${issue[@]}" "${evidence[@]}" --out "$work/badge"
bm claim badge verify "$work/badge" "${trust[@]}" "${evidence[@]}"
bm claim badge subscribe "$work/badge" "${trust[@]}" --out "$work/site"
```

示例先离线核对 50 对公开历史修订，再单独重放 `VCV000598618`。预期 `state=now_false`、`failed_premises=[2]`，带原始输入的核验显示 `replayed=true`。分类条件仍然满足，第二个条件要求评审星级小于 2，星级从 1 升到 2 后该条件不再满足。这个例子说明条件失效也可能源自评审等级提高。两份档案均不代表今天的在线数据库。

`--observed` 是签发者声明的 UTC 核查日，最晚为今天。它不证明数据的采集时间、最新版本或可信授时。`--valid-days` 默认为 7，自核查日开始，至 `expires` 当日 UTC 零时失效。静态 SVG 始终显示核查日和截止日，不会自动变色。需要定期用新快照重算并重新生成索引。

## 绑定图表

沿用[影响分析的依赖声明](impact.md)。以下演示用一张只显示条件阈值的示意图。实际使用时，换成自己的公开成图文件与依赖图。`--figure` 使用成图相对路径，必须由唯一一步产出。省略 `--artifacts-root` 时，从基线快照读取产物。

```bash
mkdir "$work/plots"
cat > "$work/plots/figure.svg" <<'SVG'
<svg xmlns="http://www.w3.org/2000/svg" width="240" height="32">
  <text x="8" y="20">Review stars &lt; 2</text>
</svg>
SVG
cat > "$work/dag.json" <<'JSON'
{
  "format": "biomount.dependencies.v1",
  "steps": [
    {"id": "source", "claims": ["VCV000598618"],
     "depends": [{"claim": "VCV000598618", "field": "clinvar.review_status"}]},
    {"id": "plot", "after": ["source"], "outputs": ["figure.svg"],
     "illustrates": ["VCV000598618"]}
  ]
}
JSON
plot=(--figure figure.svg --artifacts-root "$work/plots" --dependencies "$work/dag.json")
bm claim badge build "${issue[@]}" "${evidence[@]}" "${plot[@]}" --out "$work/figure-badge"
bm claim badge verify "$work/figure-badge" "${trust[@]}" "${evidence[@]}" "${plot[@]}"
```

有 `illustrates` 时必须明确列出目标规则。否则需由产图步骤或其上游声明该规则。签名绑定产物字节和依赖图摘要，图表与规则的关联由作者声明，脚本不解释图像语义。图表、依赖声明、规则或基线发生变化时，`subject_id` 随之改变，订阅者需核对新的绑定。

## 读懂结果

| `status` | 限定含义 |
| --- | --- |
| `still_holds` | 两份快照均满足全部前提 |
| `now_false` | 基线满足，新快照至少一个前提失败 |
| `baseline_false` | 基线已不满足，不能据此断言后来失效 |
| `undetermined` | 至少一个前提缺失、不可比或不受支持，即使其他前提失败也优先显示此状态 |

`failed_premises` 标记当前不满足的前提，`unresolved_premises` 标记证据缺口，都从 1 编号。用 `state` 决定页面上当前可显示的状态。它会将过期、尚未生效和订阅缺项分别标为 `expired`、`future`、`missing`。核验和订阅可用 `--as-of YYYY-MM-DD` 回看某天。退出码 0 表示得到了在期的核查结果，包含否定与缺证据状态。1 表示有过期、未来或缺项。2 表示输入、签名或重放核验失败。用作自动化门禁时必须检查状态本身。

## 签名、信任与离线订阅

- `badge.json` 为单条规则记录前提顺序、结果、受限原因码、两份快照 ID、规则与求值摘要。可比较的前提还包含两侧的读取凭据、记录与来源版本摘要、字段指针或表摘要与列名。频率模板额外记录上下文凭据。`evaluation_id` 来自选中规则单独求值，和 50 条规则合并求值的 ID 不同。
- `badge.sig` 以 `biomount-claim-badge-v1` 命名空间绑定身份和 JSON 摘要，JSON 再绑定 `badge.svg`。核验会重建并比对这两个文件。仅凭三件套可检查签名与内部一致性。提供完整证据参数还会校验快照、重算规则、重查绑定并逐字节比较。求值摘要包含实现代码摘要，重放需保留签发时使用的软件版本。使用 `verify --expect` 固定通过其他可信渠道取得的完整 `badge_id`。
- `subscribe` 逐件验签。可传入多个目录，含上次本地留存的历史版本。同一 `subject_id` 只取核查日以前或当天的最近一次，遇同日冲突即失败，最新过期不会回退旧的绿色结果。可重复使用 `--subject` 固定独立核对过的完整主题摘要。缺项会显式列出，意外主题会被拒绝。只交给订阅器一个旧版本时，离线验签无法发现被省略的更新。
- `--out` 只写新目录。订阅输出 `index.json` 与每个在期主题下的 `<subject_id>/badge.svg`、`badge.json`、`badge.sig`。经人工审核可把这些静态文件用于 Pages，并将 SVG 链接到同目录 JSON。索引是本地汇总，未单独签名，接收方须独立核验三件套并重建索引。命令不上传、不联系期刊、不定时拉取数据。密钥、信任文件和原始工作区都应留在分发目录之外。
- `--public` 表示已经核查公开权限。程序拒绝私有或样本派生快照、含内嵌研究结论或空间材料的项目和掩码记录。RNA 仅放行明确声明 `sample_derived: []` 且来源和输入摘要与仓库合成示例一致的材料。输出不复制路径、作者文字、规则名、签名人姓名、图像或测量原值。摘要可能被关联到已知输入，不构成匿名化。切勿对敏感材料使用这一流程。
