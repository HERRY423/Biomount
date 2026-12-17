# 从本地审计起草一份核对请求

当公共数据更新触及研究依赖时，可通过 `audit advisories --out DIR --draft` 生成 `DIR/draft.json`。操作全程离线，不联系数据库、期刊或第三方。输出只供研究者核对。**公开标识的组合也可能暴露研究兴趣，请将整个目录保密。**

## 用仓库中的历史数据演练

在仓库根目录执行下列命令。示例重放历史修订，使用独立目录中的模拟研究。

~~~bash
work=$(mktemp -d)
python examples/public-drift/demo.py --work "$work/case"
private="$work/case/recipient"
export BIOMOUNT_DATA_DIR="$private/data"
python -m biomount --mode offline audit advisories --stream clinvar-replay \
  --name study --out "$private/questions" --draft
cat "$private/questions/draft.json"
~~~

示例中的 `VCV000598618` 从第 1 版到第 10 版，审核星级由 1 变为 2。草稿请研究者核对两版的原始记录。星级变化本身不能证明原记录有错，也不能据此给出临床判断。

## 选择范围与核验

- 只有快照的 `matched` 或 `in_range` 确认匹配、且关联本地结论或工作流步骤时，才会列入草稿。未核实版本、覆盖缺口和手稿或 VCF 提到的标识均不足以入选。`--all` 按公告 ID 去重。失败的订阅不会入选，仍须查看审计退出码和 `audit.json`。
- 状态 `needs_review` 表示有待核对的条目。`no_eligible_matches` 和空的 `entries` 仅表示没有符合上述条件的条目。请另行查看审计报告中的未覆盖记录和未解析依赖。
- 草稿固定审计当次的 `feed_id`，通过 `feed_uri` 读取本地已安装的公告包。按 `advisory_id` 在 `advisories` 中查找该条公告。`notice_sha256` 是对整条公告使用 `biomount.execution.digest` 算出的摘要。标识、范围、版本与字段值均来自该公告。即使使用 `--show-local-labels`，草稿也不会复制本地项目名、路径、样本标签、结论或快照摘要。
- 对每个条目，先核对数据源、日期、组装和适用范围。遇到普通版本更新可结束核对。如发现可重复的差异，在本地副本填写公开依据 `independent_public_sources`、差异说明 `discrepancy` 和建议修正 `proposed_correction`，并核实披露许可。这些字段初始为空。与上游沟通须由研究者独立审核，草稿不符合 ClinVar 的正式提交格式。

更多匹配和信任规则见[证据公告](advisories.md)。

## 在本地核对草稿的出处

沿用上面的数据目录运行。下面的检查逐条核实草稿中的公共字段。人工补充的内容仍须单独复核。

~~~bash
python - "$private/questions/draft.json" <<'PY'
import json
import sys
from pathlib import Path
from biomount import advisory, advisory_store
from biomount.execution import digest

draft = json.loads(Path(sys.argv[1]).read_bytes())
feed = advisory_store.read(draft["feed_uri"])
if feed["feed_id"] != draft["feed_id"] or feed["observed"] != draft["observed"]:
    raise ValueError("feed mismatch")
notices = {n["id"]: n for n in feed["advisories"]}
for entry in draft["entries"]:
    source = notices[entry["advisory_id"]]
    if entry["source"] != advisory.source(source["database_specific"]["field"]):
        raise ValueError("source mismatch")
    fields = ("keys", "scope", "field", "versions", "before", "after")
    if digest(source) != entry["notice_sha256"] or any(
        digest(entry[k]) != digest(source["database_specific"][k]) for k in fields
    ):
        raise ValueError("evidence mismatch")
print("已核对公共记录条数", len(draft["entries"]))
PY
~~~
