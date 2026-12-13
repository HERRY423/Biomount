# 起草带证据的公共记录核对请求

`bm claim contribute` 只在本地生成和核对文件。它不会联系 ClinVar、PubPeer 或其他平台。两个入口能回答的问题不同。

| 已有证据 | 可生成的草稿 | 还需研究者确认 |
| --- | --- | --- |
| 已验证的两份公开快照中，同一规则从真变假 | 带读取回执和规则反例的核对请求，有 ClinVar 前提时另附 SCV 字段映射 | 版本变化是否合理，是否另有独立、可公开的证据 |
| 公共差异表达快照和单独取得的补充表，检验集合及原始 p 值一致，BH 复算与表中 q 值不一致 | 一段可编辑的 PubPeer 核对问题、复算依据和差值 | DOI 和表的对应关系、原始分析设计、校正方法、舍入与授权 |

两个分支都生成 `nanopub.trig` 草稿。它包含头部、断言、来源、发布信息四个命名图，用 SHA-256 引用输入和计算。未创建 DOI，未登记或发布 nanopublication。版本差异和复算差异本身均不足以证明数据源或论文有错。此工具不给出医学结论。

## 重放一个真实历史前提

在仓库根目录运行，使用 Bash 和当前版本的 Python 包。演练用临时 OpenSSH 密钥给草稿签名，仅用于测试。独立交接时应使用接收方另行配置的可信身份、公钥和摘要。

~~~bash
work=$(mktemp -d)
python examples/public-drift/claims.py --work "$work/replay"
read_snapshot_id() {
  python -c 'import json,sys; print(json.load(open(sys.argv[1]))["snapshots"][sys.argv[2]])' \
    "$work/replay/evaluation/claims.json" "$1"
}
base="$work/replay/frozen/$(read_snapshot_id baseline)"
now="$work/replay/drift/snapshots/$(read_snapshot_id current)"
inputs=(--public --baseline "$base" --current "$now" --rules "$work/replay/rules.json" --claim VCV000582734)
ssh-keygen -q -t ed25519 -N '' -f "$work/demo-key"
printf 'demo %s\n' "$(cat "$work/demo-key.pub")" > "$work/trusted"
python -m biomount.brief_cli claim contribute draft "${inputs[@]}" \
  --identity demo --key "$work/demo-key" --out "$work/question" > "$work/created.json"
draft=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["draft_id"])' "$work/created.json")
python -m biomount.brief_cli claim contribute verify "$work/question" --expect "$draft" \
  --identity demo --allowed-signers "$work/trusted" "${inputs[@]}"
cat "$work/question/evidence.json"
~~~

`VCV000582734.8` 和 `.9` 的分类均为意义未明。审核等级由一星升为二星，第二条前提“低于二星”失效。这足以解释该规则为何改变，不支持改写变异分类。

- 生成时重新校验快照，运行[规则求值](claims.md)并检查送达凭据。只有选中的 `now_false` 才能生成草稿。`evidence.json` 记录失败前提在求值文件中的指针、两侧原始字段指针、值、投递凭据摘要及快照摘要。该分支使用与公共计算缓存相同的 `action_key`，也接受 `--container-sha256 HEX`。
- `clinvar-scv.json` 按 [NCBI 完整提交模板](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/submission_templates/) 5.1 版的 Variant 工作表映射。可定位的单碱基替换填入 F–J 列，起止位置均采用相同的一基坐标。其他变异留给研究者定义。W 列仅收 OMIM 或 dbSNP 标识，不能填 VCV。模板文件摘要保存在草稿中，机构提交前还需核对当前版本、组装、疾病、提交者证据与分类。草稿不分配 SCV 号，不能直接上传。

## 独立核对论文补充表

准备一个已获公开许可的 RNA 快照和一份独立取得、已核对 SHA-256 的 UTF-8 TSV。表中至少包括 `cell_type`、`feature_id`、`p_value`、`q_value`。同一分组须包含完整受检集合，每个特征只能出现一次。若含 `status`，选定组每一行都应是 `tested`。输入最多 64 MiB。保留原始文件及任何整理步骤的记录，不要用待检文件自身的摘要冒充独立来源。

~~~bash
bm claim contribute draft --public --current "$snapshot" \
  --result "transcriptome/$study/differential.tsv" --cell-type "$group" --feature "$feature" \
  --supplement "$table" --expect-table "$table_sha256" --doi "$doi" --atol 1e-8 \
  --identity "$author" --key "$author_key" --out "$new_directory"
~~~

程序复核冻结表中的完整检验集合、表格摘要和选中行的读取凭据。它从补充表的原始 p 值重新计算 Benjamini–Hochberg 校正，要求特征与原始 p 值按键精确匹配，且复算值与冻结结果一致。仅当报告值与两者的差异均超过绝对容差时才生成 `pubpeer.txt`。默认容差为 1e-8，应根据原表精度选择。缺行、重复、原始 p 值已舍入或结果一致都会停止生成。该分支的 `action_key` 绑定补充表、冻结快照、表路径摘要、程序、DOI、选择条件和容差。它检查的是多重校正结果，不重跑上游计数模型，不把此类研究数据写入公共缓存。

## 核验与人工复核

`receipt.json` 绑定草稿文件的名称与摘要，文件本身的 SHA-256 即 `draft_id`。可省略成对的 `--identity` 和 `--key` 先起草，未签名草稿只能按摘要核对，不能进入签名审批。在 `verify` 时提供与生成时相同的输入参数可独立重放，成功时输出 `replayed: true`。只传目录、摘要和验签参数时仅核验完整性和签名。重放须使用一致的软件和执行环境。

`approve` 是由实际审核人主动执行的独立步骤。请在阅读完整草稿、核实证据与披露许可之后再按需执行。接收端的 `allowed_signers` 必须信任指定的作者和审核人。凭据、密钥、信任文件均放在草稿目录外。

~~~bash
bm claim contribute approve "$directory" --expect "$reviewed_draft_id" \
  --identity "$author" --allowed-signers "$trusted" --reviewer "$reviewer" \
  --key "$reviewer_key" --out "$approval_file"
bm claim contribute verify "$directory" --expect "$reviewed_draft_id" \
  --identity "$author" --allowed-signers "$trusted" --reviewer "$reviewer" --approval "$approval_file"
~~~

只有独立审核凭据通过验证时才显示 `approved_for_manual_followup`。原始草稿保持不变，审批不触发对外操作。任何改动都需要重新生成、核对摘要并签名。

**隐私边界**　`--public` 是对输入和披露范围的明确确认，不能覆盖私有项目、含样本标记或已脱敏快照的拒绝条件。历史规则路线还拒绝内嵌研究结论、RNA 和空间研究的快照。补充表路线仅适用于可公开的汇总数据。DOI、特征、分组、阈值、标识及其组合仍可能暴露研究兴趣。请保存在受控目录，由研究者自行决定是否另行沟通。
