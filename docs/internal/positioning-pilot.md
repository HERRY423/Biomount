# 从一张旧表开始验证产品价值

[定位与竞品对照](blue-ocean.md) · [研究登记](../zh/impact.md) · [签名与接收](../verified-handoff.md)

## 先用公开材料复验

从源码目录运行，Python 3.9 以上和标准库即可。下面的 Bash 命令只读随仓库提供的公开历史记录。演练把研究标为私有来验证输出限制，没有真实患者资料。请使用新的工作目录。

```bash
work=$(mktemp -d)
python examples/public-drift/demo.py --decisions --work "$work/study" > "$work/result.json"
cat "$work/result.json"
cat "$work/study/recipient/review/findings.tsv"
cat "$work/study/handoff/artifacts/figure.tsv"
```

[演练程序](../../examples/public-drift/demo.py)从 50 对历史 VCV 版本生成一份公开公告。模拟研究本地只用两条 BRAF 记录。先把实际读取的星级、步骤、旧表与[两条规则](../../examples/public-drift/decision-rules.json)登记到同一个基线，再接收公告。收到公告时，本地活动版本须保持不变。随后分别导入完整新版和人为缺掉目标行的对照版，均与登记基线比较。

| 核对位置 | 必须观察到的结果 |
| --- | --- |
| `summary` | `matches=4` 和 `unchanged=4` 均按字段计。仅星级变化触及已引用的依赖。5 个关联标签包含 1 条方向声明、2 个工作流标签和 2 条可计算规则 |
| `decisions.rules` | 公告阶段两条都为 `REVIEW`。完整更新时 `below-two` 为 `now_false`、`at-least-one` 为 `still_holds`。模拟缺行时两条均为 `undetermined` |
| `decisions` 中的 `figure.tsv` 键 | 完整更新时建议 `rerun`，缺行时建议 `review`。旧表保留 1 星，完整更新的记录为 2 星。演练不重写原件 |
| `handoff/events/00000002-*/` 和 `00000003-*/` | 依次对应完整更新与人工缺行。每个事件有 `artifacts.tsv`、`steps.tsv` 和 `evaluation/claims.json`。事件 1 是登记前的旧版导入 |

接收者只需相同版本软件、完整移交目录和独立取得的可信摘要。下方从演练进程保存的文件取摘要，模拟接收者使用空的登记库。真实移交请另走可信通道或核验[发布者签名](../verified-handoff.md)。同一输入重建时，环境和登记路径可影响包 ID。

```bash
export BIOMOUNT_MODE=offline BIOMOUNT_DATA_DIR="$work/receiver-data" BIOMOUNT_CACHE_DIR="$work/receiver-cache"
pin=$(cat "$work/study/handoff.id")
args=(--bundle "$work/study/handoff" --expect "$pin")
python -m biomount impact verify "${args[@]}" > "$work/verified.json"
python -m biomount impact trace "${args[@]}" --output figure.tsv > "$work/table.json"
python -m biomount impact trace "${args[@]}" --claim below-two > "$work/group.json"
python -m biomount impact trace "${args[@]}" --claim at-least-one > "$work/include.json"
```

`events[].matches` 记录受影响的产物和步骤。查具体条件时，`evaluation_match.status` 才是条件复核结果。即使步骤需要重算，研究条件也可能保持成立。演练核对了双向关联、两个条件的同一证据行、移交包基线和接收端的结果。测试还把包移离登记目录，将旧表的 1 改为 2，验证摘要不符会阻止接收。

**范围限制**　接收端重算登记过的比较和决定。无法自动发现未登记的表、漏写的依赖或错误的科学假设。仅有 VCF 或文稿里的 ID 只能提供复核线索。私有结果显示别名，完整移交包仍含登记规则、依赖、原始快照和选定产物。请在原研究的权限范围内保存。此处的演练包没有发布者签名。应用层离线模式和独立数据目录没有提供内核级隔离。

## 复算提醒口径与 SQL 对照

在仓库根目录使用下列命令。`RAW` 指向已核查的 [2019–2020 年 24 份原始归档](../../examples/clinvar-months/README.md)目录。若已有本轮交付的 `panel.jsonl.gz`，可直接执行第二条，替换路径即可。

```bash
python -m benchmarks.release_screen --archives "$RAW" --save-projection "$work/panel.jsonl.gz" \
  --verify benchmarks/results/release-screen.json
python -m benchmarks.release_screen --projection "$work/panel.jsonl.gz" \
  --verify benchmarks/results/release-screen.json
python -m pytest -q tests/test_release_screen.py tests/test_claim_replay.py tests/test_fragility_backtest.py
```

前两条不需要 pytest。原件路径核对锁定的目录、文件摘要和抽样，紧凑重放核对解压后的行数据摘要。后者能复算已投影的行，无法单独证明原始抽样完整。详见[入组与可比性限制](../zh/fragility-backtest.md)。

[SQLite 对照](../../benchmarks/release_screen.py)与 Python 算法共用字段投影、分类词典和星级表。对每个候选等位基因的相邻两期记录，分别取唯一正整数 VariationID、分类代码和星级。多解和缺项无法形成完整输入。SQL 在可比集合内计算 `c0 <> c1 OR (s0 >= 2) <> (s1 >= 2)`。逐期核对标识集合，任何一个不同即停止。没有独立检验共享词典或逐条运行产品 CLI。SQL 为自行编写的基线，不能代表某家软件的输出。

## 真实试点如何做决定

以下为**拟议方案**。当前尚未招募团队，也没有收集人时、付费意愿或独立判读结果。两期指登记后的两次更新。历史演练可以测试操作，不能计作主动复用。

建议前 30 天完成访谈和基线登记，第 31 至 60 天对照第一轮真实更新，第 61 至 90 天核查第二次复用、接收与成本。若尚未出现两次合格更新，继续观察，不把演练或时间届满作为通过。

1. **先访谈最近一次返工。** 请分析员展示上一次更新时保留的旧表、变更清单、脚本和复核记录。记录实际花时间的步骤和资料缺口。请接收者说明哪些结论无法独立检查。请负责人给出当前维护成本、访问权限和愿意继续的条件。
2. **锁定范围。** 建议先找 3 个彼此独立的研究团队。各选一个将继续更新的项目、至少一张表和两个预先写明的条件。另一人从旧报告独立列出应查的条件与产物，保留工具未登记的部分，防止只在成功登记的对象上评分。冻结允许的数据源、时间预算、条件、主指标、失访处理和停止规则。
3. **公平比较。** A 组用团队已有的 SQL、脚本、工作流和人工签核。B 组用相同输入加 Biomount。两组获得同一旧表、完整条件、发布和权限。使用独立操作员，第二次更新互换工具，封存各自产物后再看另一组结果。接收者独立验证。无法完全隐藏工具外观时记录此限制。单人重复演示标作可用性调查。
4. **记录代价。** 在[空白记录表](../../examples/public-drift/pilot.tsv)中每个团队、项目、更新、工具各填一行。只记匿名代码和聚合数。登记、管理版本、核查、更正和移交均按所有参与人的主动分钟求和，机器等待另计。首次建表或安装只在首轮计入。保留超时、拒绝、缺证和中途退出。不要把缺失时间填成零。
5. **独立判定。** 先冻结两组输出，再由两名独立复核者依据原始记录判定应处理的规则、过期表和缺口，分歧保留并仲裁。参考集合由原研究任务确定。不能把任一组的输出当成真值。人工签审、科学解释与程序一致性分列。该试点与 G1 留出集分开。

### 记录表口径

- `team, project, round, arm` 为复合键，`round` 取 1 或 2，`arm` 取 A 或 B。参考集合在每对中必须一致。前两列使用项目内匿名代码，勿写患者标识或未发表结论。
- `setup_min, update_min, check_min, handoff_min, repair_min` 互斥计时，`wait_min` 另报。团队净节省 = 两轮 A 主动总分钟 − 两轮 B 主动总分钟。先逐团队报告，再取配对差的中位数。若 B 的额外登记成本为 S，以后每轮净节省为 D，只有 D 大于 0 时才有回本轮次，按 S/D 向上取整。两轮不足以可靠预测长期留存。
- `required_rules, missed_rules, required_outputs, missed_outputs` 分别记录独立参考需处理数与漏报数。`unresolved, unsafe_reuse` 记录证据不足数及其中被错误复用的数量。分母为零标为不适用。`extra_reviews` 为超过参考范围的复核任务数。保留误判原因分类。
- `replay_ok` 要求在限定时间内从交付材料重建同一决定、定位证据和产物，且不询问原作者。两组都允许使用各自原有工具。`requested_again` 只记录团队主动发起的再次使用。按实验要求完成第二轮不算主动使用。`outcome` 保留 completed、timeout、blocked、withdrawn 等结局。`reason_code` 只填受控类别。

### 停止、调整与继续

| 观察到的事实 | 预先约定的行动建议 |
| --- | --- |
| 已确认的缺证误放行、越权披露、核验失败仍接受，或漏掉应处理的关键产物 | 暂停扩大试点，复现并修复后从失败案例重新验收。不能以省时抵销 |
| 未完成两轮对照，或缺少独立参考 | 保留失败与待测状态，不计算成功率或节省承诺 |
| 3 个团队都完成且无上述风险，每队 B 组独立复验成功次数不少于 A、漏报不多于 A，至少 2 个团队两轮累计净省时且主动要求继续 | 才进入扩大验证。该门槛是小规模资源决策约定，不能据此估计市场份额或统计显著性 |
| 已有脚本追平核查和交接，或登记成本抵销收益 | 缩小到可嵌入的证据复验环节。若仍无复用，停止投入该用户群 |

当用户只需分类更新通知时，优先沿用其已有提醒系统。只有必须让第二位研究者解释同一次更新对不同条件及产物的影响，才值得试用完整流程。

## 本地验收记录

2026-12-14，Linux、Python 3.12.14。原版演练保持 4 处字段匹配、3 个标签、2 步、1 份产物。新增演练额外绑定 2 条条件，已核对表格与条件的双向关联、缺行对照、空目录复验和改表拒绝。24 份归档的完整重算与紧凑重放生成同一份统计结果，SHA-256 为 `572ae51d790f28c76ab6e79dbdf5685ca3bda24894acff7e8884696bbe088dc5`。

相关 12 项测试通过。全量 Python 测试 600 项通过，5 项跳过，20 条警告。跳过项涉及 BioMCP CLI 和 Linux 用户网络命名空间，以及可选 R 包 SeuratObject、edgeR、DESeq2。新增 CI 任务已通过工作流语法检查，尚未在远端执行。本地验收没有测量外部产品、真实实验室成本或独立人工一致率。
