# 用 bm 离线检查一次证据更新

研究者可以用 `bm watch` 判断新公告是否影响已登记的图表，用 `bm claim` 检查写成规则的结论是否仍满足条件。两个命令都单次执行。已有的 `biomount` 命令和退出码继续可用。

如需从周度数据开始复核，参阅[四源观测与增量求值](round4-infrastructure.md)。维护命令使用 `bm admin observatory`、`bm admin incremental` 和 `bm admin columnar`。

## 第一次审计

若要直接演练六项新功能，请使用 [G1–G6 一次重放](round4-generations.md)。它需要 OpenSSH，演示密钥只在本地临时生成。

在仓库根目录使用 Python 3.9 或更高版本和 Bash。无需挂载文件系统或配置数据库凭据。

```bash
work=$(mktemp -d)
python -m venv "$work/venv"
. "$work/venv/bin/activate"
python -m pip install .
bm --mode offline admin call gene_lookup --gene HBB
```

从源码安装时，pip 可能需要下载构建工具。完全离线的机器可用已检查的本地包，把安装命令换成 `python -m pip install --no-index --no-deps /path/to/biomount-*.whl`。未安装时可在源码目录用 `python -m biomount.brief_cli` 代替 `bm`。下方演示还需要仓库中的 `examples/` 和 `benchmarks/`。

```bash
python examples/public-drift/demo.py --work "$work/case"
BIOMOUNT_DATA_DIR="$work/case/recipient/data" bm watch \
  --stream clinvar-replay --name study --out "$work/report"
cat "$work/report/README.md"
```

演示从 50 组历史修订生成公告，在独立的临时目录中登记模拟研究。预期看到 **4 个字段匹配，关联 3 个结论、2 个步骤和 1 份产物**。其中只有一个字段触及已登记的研究依赖。打开 `$work/case/recipient/review/README.md` 可看带本地标签的同一案例，核对星级由 1 到 2 的变化如何影响图注。报告包含研究兴趣，请留在本地。

每次使用新的 `--out` 目录。接入真实项目时，先按[公告指南](advisories.md)验证和安装可信来源，再指定自己的流和研究名称。用 `--fail-on matches` 可以让已确认的匹配返回 1。缺少覆盖时请单独检查 `uncovered`、`unassessed_records` 和 `unresolved_dependencies`。

## 验证同一条记录的条件

继续使用上一步生成的两个公开快照。下面检查“VCV000598618 的审核星级低于 2”这一条件。演示目录只有一对快照，真实研究请传入选定的完整目录路径。

```bash
cat >"$work/rules.json" <<'JSON'
{
  "format": "biomount.claim.v2",
  "claims": [{
    "id": "below-two-stars",
    "all": [{
      "record": "gene/BRAF/record.json", "variation_id": 598618,
      "field": "clinvar.review_status", "op": "<", "value": 2
    }]
  }]
}
JSON
bm claim --baseline "$work"/case/producer/frozen/[0-9a-f]* \
  --current "$work"/case/producer/drift/snapshots/[0-9a-f]* \
  --rules "$work/rules.json" --out "$work/result"
cat "$work/result/claims.json"
```

结果为 `now_false`。旧值 1 满足条件，新值 2 不满足。两次读取各有字段路径和回执摘要。这条规则只描述审核星级，不能据此判断致病性。

## 其他入口

| 要做的事 | 快捷命令 | 完整入口 |
| --- | --- | --- |
| 对照已安装的公告 | `bm watch --stream clinvar --name study` | `biomount audit advisories` |
| 比较两个快照中的规则结果 | `bm claim --baseline OLD --current NEW --rules rules.json --out result` | `biomount impact evaluate` |
| 核验冻结快照 | `bm verify DIR --expect SHA256` | `biomount verify` |
| 通过标准输入输出提供快照 | `bm --mode offline serve --snapshot DIR` | `biomount --mode offline serve` |
| 查看本地已安装的公告 | `bm admin advisory list` | `biomount advisory list` |

将 `--mode` 或兼容选项 `--private` 放在命令前，例如 `bm --mode offline admin check`。运行 `bm watch --help` 等命令可查看原入口的完整参数。只使用 `bm` 时显示帮助，启动 MCP 请用 `bm serve`。

## 维护者检查发行包

[打包工作流](../.github/workflows/package.yml)先构建源码包，再从源码包构建 wheel。它在仓库外的新虚拟环境中离线安装 wheel，重跑上面的演示并核对摘要。为使用 SPDX 许可标识并保留 LICENSE 与 NOTICE，源码构建需要 setuptools 77.0.3 以上版本。安装 wheel 无需构建工具。可在本地使用预先安装的 `build` 和 `twine` 检查包。

```bash
python -m build
python -m twine check --strict dist/*
```

推送、拉取请求和未填写发布版本的手动运行只做检查。正式发布前，维护者须在 GitHub 为 `pypi` 环境设置审批人与受保护的发布标签，并在 PyPI 为此仓库、`package.yml` 与 `pypi` 环境配置 [Trusted Publishing](https://docs.pypi.org/trusted-publishers/)。手动选择受保护的 `vX.Y.Z` 标签并填写相同的 `X.Y.Z`，检查通过后，发布任务使用短期身份上传本次构建的包。当前开发版不满足该发布条件。
