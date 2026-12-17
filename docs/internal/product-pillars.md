# 四项产品能力的离线验收

**2026-12-14 · 适用范围为研究证据复核。** 从同一条历史记录开始，先查出哪个字段发生变化，再判断它是否改变了原先的条件。接收人可以在断网环境中核对来源和复跑。此次没有连接外部模型、向数据库发起患者查询或提交研究材料。

## 一条命令查看三个结果

在源码仓库根目录运行。需要 Python 3.9 以上，主流程只用标准库。选择一个尚不存在的目录。

~~~bash
python examples/pillars/demo.py --work review-run
~~~

| 打开结果 | 可以核对的内容 |
| --- | --- |
| `review-run/graph.html` | BRAF 记录的四个判断。新版分类仍为 VUS，但“星级低于 2”已不成立。最后一条有缺失分支，无法升为完整引用 |
| `review-run/fields.html` | 50 对公开 ClinVar 历史修订中每条声明的基线与当前值、具体条件和取值凭据 |
| `review-run/watch.html` | 历史公告练习中的 3 个字段匹配和 4 个未覆盖字段。随包练习没有发布方签名 |
| `review-run/summary.json`、`controls.json` | 机器结果、复验标识、拒绝原因、合成数据与模型运行状态 |

[演示程序](../../examples/pillars/demo.py)还会迁移规则、逐条比对新旧结果、重放证明文件、在持久化索引中查询依赖，并比较两份注明合成来源的领域表。传入 `--public-case DIR` 可复用 [公开对照](../../examples/public-drift/claims.py)的输出。保留两侧快照和当次软件供复核。打开单文件 HTML 无需启动服务，文件内的摘要校验不能替代独立信任的摘要、可信签名或源快照重放。

## 1　阻止无证据的字段进入报告

[确定性报告编译器](../report-compiler-v2.md)要求明确指定声明、前提序号、字段和版本。严格模式 `bm report verify --anchored` 只接受字段请求或按规则展开的表，额外文字、未绑定数值及错误字段直接拒绝。这样避免对否定、别名或因果方向作无依据的自然语言判断。旧模板仍可用于解释性叙述。接收方应固定严格模式和期望模板，避免仅验证发布者自己选择的子集。

[对抗样例结果](../../benchmarks/results/report-controls.json)包含 4 个应通过样例和 17 个应拒绝样例，全部符合预期。覆盖包括非目标行的错误 BH 调整、混合组装、频率缺测、阈值舍入翻转、合成撤稿和裸写标识符。另用独立解析器对照 50 对公开历史修订，两个字段在两个版本共 200 个测量一致。星级上升 14 对、下降 1 对，分类变化 3 对，组间有重叠。

The fixed-string cases above are labeled `deterministic_controls`.
[The later local model study](../../benchmarks/README.md#measured-draft-review)
reports false rejections and false acceptances on the same historical pairs.
Independent human agreement and clinical utility remain unmeasured.

## 2　从证据到断言和受影响范围

- [claim.v3](../claims-v3.md)保留三值逻辑、证据缺口和人类签审三个维度。50 条 v2 规则迁移后，逐条两侧真值和状态均相同，34 条仍成立，16 条已不成立。这里只检验固定档案中的条件，未做全库患病率或风险推断。
- [捕获与草稿](../zh/capture.md)支持论文、Notebook、Python 产物及 Nextflow trace 摘要。观察日志和产物摘要不会自动生成引用。需要将图表输出显式交给 session，任务和文件间的归属不从时间相近推断。
- [持久化索引](../claim-index.md)在 100 万条合成断言中用 8 个变更键命中 150 条，与全扫一致。本机同一读取器的中位数为 Python 63.14 微秒、Rust 25.51 微秒。重新打开并校验后 Rust 为 19.34 毫秒，完整 Rust 后端 CLI 约 230 毫秒。这只测候选筛选，不能宣称 165 微秒内完成科学重检。
- 进程内 Rust 走显式固定摘要的本地动态库。主 wheel 仍为纯 Python，重放保留在 Python。浏览器验签使用 WebCrypto。未发布 PyO3、WASM、Nextflow 或 Snakemake 插件，未把全量 Parquet 计算或 BH 验算迁到 Rust。

## 3　论文改动、数据更新和审稿

[已有可信公告](../quickstart.md)可在本地检查 VCF，规范化只用本地参考。检查论文时，可以把旧版标识符、行号与断言、图表标签一起锁定。下面用公开样例演示，实际工作中须先核实文稿、公告与映射。

~~~bash
printf 'VCV000598618.1\n' > manuscript.md
bm claim lock manuscript.md --bind review 1 VCV000598618.1 figure-1 --out .biomount/claims.lock
bm watch manuscript.md --claims .biomount/claims.lock --stream "$STREAM" \
  --revision "$FEED_ID" --expect "$FEED_ID" --expect-lock "$LOCK_ID" --out local-audit
bm report build local-audit --out review.html
~~~

在第二步记录输出的 `lock_id`，从可信来源另存为 `LOCK_ID`。公告安装和 `FEED_ID` 由接收人核实。行号从 1 开始，`--bind` 可以重复，声明名和输出名均为短标识符。文稿任意字节变化、错行、错版本或锁摘要不符都会阻止输出。其他未绑定的标识符仍照常扫描。文稿命中是 `REVIEW` 线索，正式改判须回到冻结证据。报告默认隐藏本地标签。若使用 `--show-local-labels`，生成的 HTML 和目录也须按私有文件管理。

[本地复合 Action](../../.github/actions/biomount-watch/action.yml)可放进受信任的工作流。运行环境需预先安装当前 wheel 和所选公告，提供 Python、可信变量与必要本地数据。敏感输入仅在授权的隔离运行机上处理，避免交给外部 runner 或在不可信 PR 中执行。本地流模式不下载输入。独立发布包另支持受信任周报和固定 wheel，详见[独立 Action 说明](../../.github/actions/biomount-watch/README.md)。所有模式均不上传研究结果或自动评论。

~~~yaml
- uses: ./.github/actions/biomount-watch
  with:
    path: manuscript.md
    claims: .biomount/claims.lock
    expect-lock: ${{ vars.MANUSCRIPT_LOCK_ID }}
    stream: clinvar-replay
    expect: ${{ vars.FEED_ID }}
    fail-on: any
~~~

检查 VCF 时将前面三个文稿参数换为 `path` 和 `assembly`。默认 `any` 会在命中、待复核或覆盖不足时失败。流水线并未发布到外部 Action 市场，也没有官方定期推送。演示使用归档数据，生产使用需要独立可信的摘要或公告签名。详见[离线浏览器和 Ed25519 验签](../report-browser.md)。

## 4　六项领域能力的实际边界

| 需求 | 已实现和核验 | 尚缺的证据或功能 |
| --- | --- | --- |
| ClinVar 肿瘤 | 胚系、体细胞影响与致癌性三轴分离，合成两版演练只改变后两轴 | 真实多版、分癌种样本复核，完整版本覆盖 |
| 现代预测器和专家资料 | 分开核验 SpliceAI、AlphaMissense、REVEL、ClinGen、OMIM 到 HPO 的已提供字段和上下文 | 授权数据、外部校准和专家规则验证，不能据此赋予 PP3 |
| 多物种 | 人、小鼠、大鼠和恒河猴同源基因表，保留组装、命名空间与一对多关系 | 主快照的人类坐标引擎未改为跨物种引擎 |
| 单细胞和多组学 | 用实际格式生成的合成 Zarr v3 与双模态 H5MU 验证单模态、单计数层转 H5AD，再通过现有 RNA 导入 | Seurat 分层合并、连续协变量、多剂量、GO 祖先传播与扩充通路配方 |
| 空间 | 选定点表、坐标和变换分别校验。支持微米半径、kNN 与 Delaunay。示例 10 点分 3 组，生成 22 条有向边 | 厂商原始导入、多边形与图像分析，空间统计仍需单独验证 |
| 靶点和用药资料 | ClinVar 和 Open Targets 两种直接导入，另可读 CIViC、ChEMBL、CPIC、PharmGKB 等标准化摘录 | 全量镜像、再分发授权、FDA 对照与真实跨季度追踪 |

[领域索引](../zh/domain-evidence.md)共有 12 种来源配置，采用独立可信的索引摘要，不会自动进入 v3 快照。示例和异常对照均为合成数据。[组学投影](../zh/omics.md)需要可选依赖 `biomount[omics]`。两者不会静默切换当前研究版本、下载外部数据或生成患者建议。
