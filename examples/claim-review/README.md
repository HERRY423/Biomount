# ClinVar 独立判读表

每个 HTML 只供一人判读。页面显示归档原文、观测字段和需要比较的条件，不预选答案。请在接触程序结果或他人判定前独立完成。这里复核的是两次归档中的研究条件，不能据此推断临床风险。

## 组织者生成空表

本工具使用 Python 3 标准库。请将 `form.py` 和模板 `form.html` 保存在同一目录。模板本身没有案例。下面的 `panel` 指向已准备好的公开 ClinVar 盲评目录，须含 `cases.json`、对应归档的 `source.tsv` 以及空白 TSV。通用的 `adjudicate prepare` 只提供案例和空表，原文需要另外从匹配档案中提取。

```bash
python examples/claim-review/form.py --panel "$panel" --form "$panel/first.tsv" --out review-a.html
python examples/claim-review/form.py --panel "$panel" --form "$panel/second.tsv" --out review-b.html
```

程序按空表顺序生成，核对面板摘要、条件摘要、记录编号、基因和归档标识。两份完整表都必须覆盖面板全部记录。单独生成仲裁表时改用 `--form "$score_dir/arbitrate.tsv"` 和新的输出文件名。仲裁页面只包含待仲裁的行。每次生成会输出 HTML、空表和来源表的 SHA-256，组织者需自行核对原文来源并通过可信方式核对交付文件。摘要本身不能证明来源真实。

## 复核者填写与恢复

组织者可一次生成两份独立 ZIP。顺序按角色、面板 ID 和案例 ID 的 SHA-256 排序。两份材料的题目相同，顺序不同，不包含另一位的表格或机器判定。文件清单另附摘要。复核者先读包内的 `START.md`，再打开 `review.html`，完成后按[严格计分说明](../../docs/zh/review-signing.md)分别签名。

~~~bash
python examples/claim-review/packets.py --panel "$HISTORICAL/blind" --xml "$HISTORICAL/capture/raw" --out "$work/original"
python examples/claim-review/packets.py --panel "$HOLDOUT/blind" --sample "$HOLDOUT/sample" --out "$work/holdout"
~~~

1. 用支持本地 JavaScript 的浏览器打开分配给自己的 HTML。它无需运行服务器，不加载网络资源。输入个人代号，逐项核对记录身份、原文、字段值与条件。方括号表示存档发布日期，句点后的数字表示 VCV 修订号。
2. 在清单中切换记录，或点击「下一条未判读」。如需暂停，请用「下载草稿」保存个人 TSV。页面不自动保存，关闭前请确认文件已经下载。
3. 重新打开**原来的 HTML**，点击「导入 TSV」恢复自己的草稿。导入会核对面板、行序、代号和答案格式。空白模板用于生成页面，不是已保存的个人草稿。
4. 全部判读后点击「导出完整答案」。导出的 UTF-8 TSV 保留原表头和顺序，尚未签名。若组织者要求使用 `bm exp adjudicate sign`，需另取原始盲评 `cases.json`，签名时使用导出文件的原字节。勿用电子表格重新保存已签名的文件。

页面不验证真实身份和独立性，不自动交卷。请分别保管文件和独立笔记。
