# APP 家族性阿尔茨海默病的联邦发现与离线监测

这个公开案例从 BioMCP 的基因与论文检索开始，得到 APP 和 24 篇候选论文。选中的论文是 Goate 等人的 1991 年研究，PMID 1671712。ClinVar 的候选记录给出版本化 SPDI `NC_000021.9:25891783:C:T`。冻结包里保留三份完整探索响应，每个选择都能从原始字节追溯到本地证据记录。[论文](https://pubmed.ncbi.nlm.nih.gov/1671712/) · [ClinVar 18088](https://www.ncbi.nlm.nih.gov/clinvar/variation/18088/)

## 先核验交付的证据包

在安装 Biomount 的仓库根目录执行。这个步骤完全离线，只需要 Python。

```sh
case_dir=examples/hybrid-discovery
work=$(mktemp -d)
(cd "$case_dir" && sha256sum -c SHA256SUMS)
tar -xzf "$case_dir/baseline.tar.gz" -C "$work"
id=$(cat "$case_dir/baseline.id")
base="$work/$id"
python -m biomount --mode offline verify "$base" --expect "$id"
jq '.discovery_links' "$base/evidence.json"
jq '.source_notices' "$base/manifest.json"
jq '.sources[] | {operation, version, sha256, candidates}' "$base/discovery.json"
```

例如，`/results/4/pmid` 指向 BioMCP 排名第五的论文。按 `discovery_links[].source_sha256` 可读取 `sources/<sha256>.bin` 的原始 JSON-RPC 消息，按同一条链接中的 `record` 可读取独立索引的 PubMed 记录。BioMCP 的搜索排序、警告和其他候选仍在原始响应中。

| 本地证据 | 本例实测 |
| --- | --- |
| 等位基因 | GRCh38 `21-25891784-C-T`，已核对 REF，VRS 2.0 `ga4gh:VA.luB18IWQEbhi_3Uuqg_-efEW3TJ4c_i9` |
| VEP | 引擎 115.2，通过 Docker 断网运行。Ensembl 公开验证缓存 release 84 覆盖此位点，实际返回一条代表转录本 |
| gnomAD | r4 外显子 AC 2，AN 1,461,620，AF 0.0000013683447134001998。基因组层缺少本站点观测 |
| MANE | 基因层 Select 为 `ENST00000346798.8` / `NM_000484.4` |
| ClinVar | VCV000018088.2 → .62，分类均为 Pathogenic，审评星级 1 → 2，提交方 4 → 12 |
| PubMed | 已收录 PMID 1671712。这次本地记录没有撤稿标记 |

历史演示用 `freeze --use` 和 `recheck --use` 分别固定 ClinVar 的两个真实归档版本，可以在同一活动数据库上重跑。两份归档在审评星级和提交方数上有实测差异，`evidence_equal` 和 `execution_equal` 均为 `false`。复查还报告两项覆盖缺口，分别是缺少基因约束指标和旧 VEP 缓存缺少转录本 MANE 标记。基因层有独立的 MANE 数据。项目里的频率阈值用于演示监测。

## 重跑完整案例

公共输入准备可在独立联网节点完成。将以下三个依赖传至计算节点即可。VEP 用自己的验证缓存和配套 FASTA 做离线注释，身份核对使用完整的 RefSeq 染色体并独立校验 refget。

```sh
rev=2beada0d57ca6234f467b14a6c60280f4a082717
curl -fL --retry 3 "https://codeload.github.com/Ensembl/ensembl-vep/tar.gz/$rev" -o "$work/vep.tgz"
tar -xzf "$work/vep.tgz" -C "$work" "ensembl-vep-$rev/t/testdata/cache"
curl -fL --retry 3 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_000021.9&rettype=fasta&retmode=text' -o "$work/chr21.fa"
docker pull ensemblorg/ensembl-vep@sha256:ff3c7e20d68e7e499c0bd79d398c7c121465db65f311ee87df425b2b600b853e
```

以下命令只使用本地输入。`prepare.py` 将版本安装到这个案例专用的 `$work/run/data`。`replay.py` 从原始探索响应生成项目，冻结历史基线，再调用 `recheck --against current`。在支持非特权用户命名空间的 Linux 上，可在两个命令前加 `unshare -Urn` 验证断网运行。使用已有 SIF 时，在第一条命令后加 `--runtime apptainer --image /absolute/path/vep.sif`。

```sh
python "$case_dir/prepare.py" --work "$work/run" --reference "$work/chr21.fa" \
  --cache-dir "$work/ensembl-vep-$rev/t/testdata/cache"
python "$case_dir/replay.py" --work "$work/run"
cat "$work/run/monitor/DRIFT.md"
```

重跑会输出历史和当前快照路径、VRS 身份及报告摘要。 `baseline.tar.gz` 使用 .62 作为今后每周检查的固定基线。跨机器的 SQLite 构建、VEP 镜像或技能版本发生变化时，新冻结的包会记录自己的摘要。

## 来源与纳管范围

- `explore/gene.json` 和 `explore/papers.json` 是 BioMCP 0.9.3 的原始 stdio `tools/call` 响应。捕获时用仅绑定回环的适配器访问 MyGene.info 和 NCBI E-utilities，由系统证书库验证 HTTPS。`plan.json` 保存了实际命令和选择指针。[BioMCP 源码](https://github.com/genomoncology/biomcp/tree/v0.9.3) · [MyGene.info](https://mygene.info/)
- `explore/clinvar.json` 是 NCBI ESummary 的原始响应，为本例提供基因组等位基因。独立复核使用 `local/clinvar-2.xml.gz` 和 `local/clinvar-62.xml.gz` 的正式 VCV XML，按 GRCh38 的 VCF 位点和胚系聚合字段生成局部表。两份表的覆盖范围均为该条记录。[历史记录 .2](https://www.ncbi.nlm.nih.gov/clinvar/variation/VCV000018088.2/) · [记录 .62](https://www.ncbi.nlm.nih.gov/clinvar/variation/VCV000018088.62/)
- `local/gnomad.json` 保存 gnomAD GraphQL 的实际返回。`prepare.py` 将已观测的外显子计数逐字段投影为 sites-only VCF。Ensembl 的 APP 响应提供 MANE 映射。HGNC 输入是固定镜像中的一条原始 APP 行。[gnomAD 位点](https://gnomad.broadinstitute.org/variant/21-25891784-C-T?dataset=gnomad_r4) · [Ensembl 基因](https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000142192) · [HGNC](https://www.genenames.org/data/gene-symbol-report/#!/hgnc_id/HGNC:620)
- `local/pubmed.xml` 保留 EFetch 的 PMID、题名、文献类型及更正关系，适合分发和撤稿复核。原始 EFetch 响应 SHA-256 为 `4fcd68c47c81f524fa5c59a461b92efe9b4e3a7de3011328cf55218030e94167`。[PubMed 记录](https://pubmed.ncbi.nlm.nih.gov/1671712/) · [使用条款](https://pubmed.ncbi.nlm.nih.gov/disclaimer/)

## 每周对照同一个基线

每周任务还将 [研究规则](claims.json) 应用于该归档基线与本次快照。规则要求审核星级至少为 2，且已观测的外显子组 AF 小于 0.0001。两项均为字段检查。未分层到具体人群，过滤信息也不完整，不能直接认定 PM2 或给出变异分类。任一条件失效或无法判断都会触发复核，报告保存在公开案例产物的 `evaluation/` 子目录。详见[离线回放与证据边界](../../docs/zh/claims.md)。

仓库工作流每周一 08:17 UTC 更新这个公开案例的 ClinVar、PubMed、Ensembl MANE 和 gnomAD 输入，随后在独立的无网络命名空间中运行核验与复查。工作流使用固定的 RefSeq、HGNC 和 VEP 验证缓存。GitHub Actions 保存当期报告、当前证据包和 SHA-256 引用。已确认的实质性变化会触发失败状态，缺少可比证据的字段始终列在报告中。归档或获取数据失败会使当次运行报错。[每周任务](../../.github/workflows/hybrid-discovery.yml)

内网项目可使用随附的 systemd 用户定时器。先把基线、最新的独立数据发布、运行程序放到服务账号可读的位置。以下示例沿用前面的公开案例路径，正式部署时使用持久存储目录。

```sh
mkdir -p "$HOME/.config/systemd/user" "$HOME/.config/biomount/monitors"
install -m 644 "$case_dir"/systemd/biomount-recheck@.* "$HOME/.config/systemd/user/"
cli_dir=$(dirname "$(command -v biomount)")
(umask 077
 printf 'BASELINE="%s"\nBASELINE_SHA256=%s\nBIOMOUNT_DATA_DIR="%s"\nPATH="%s:%s"\n' \
   "$base" "$id" "$work/run/data" "$cli_dir" "$PATH" > "$HOME/.config/biomount/monitors/app.env")
systemctl --user daemon-reload
systemctl --user enable --now biomount-recheck@app.timer
systemctl --user list-timers biomount-recheck@app.timer
```

定时器按主机当地时间每周一 03:00 运行，用户管理器恢复后会补跑错过的一次。报告、不可变版本和每次执行的回执存放在 `~/.local/state/biomount/recheck/app/`。定时服务核对基线摘要，用当前已安装的发布进行离线复查。长期运行需要持续更新本地发布，并使该账号的定时器保持可运行。

### 将 APP 历史复核接入工作流

用重放产生的历史与当前快照构建工作区，再按 VRS 标识定位 APP 等位基因。

```bash
biomount workspace build --baseline "$BASELINE" --current "$CURRENT" --out app-review
biomount workflow plan --workspace app-review --dependencies examples/hybrid-discovery/dependencies.json
```

从 VCV000018088.2 到 .62，审查星级从 1 升为 2，`review-stars` 和 `review-summary` 需要重算。致病性分类维持 P，gnomAD 外显子组频率维持原值，两个对应步骤均可复用。`exome-frequency` 显式设置 `value_only: true`，只展示 AF 数值。涉及质控或阈值判定时去掉此选项，缺少过滤信息的投影将要求人工复核。相同的依赖文件可交给 Nextflow 或 Snakemake，省略读取记录参数即可。[工作流入口](../spatial-workflow/README.md)
