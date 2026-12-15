# Verify the 0.3.0 release candidate

This is an unpublished local build. The receipt, Bioconda recipe and MCP metadata all refer to the same source archive and wheel. See the [English quickstart](../README.md).

## 构建与校验

在仓库根目录运行。构建机需要预装 `build`、`twine`、`setuptools>=77.0.3` 和 `wheel`。脚本调用本机工具，用 `--no-isolation` 构建源码包及其 wheel，并运行 `twine check --strict`。只有构建可信源码时才执行这一步。校验命令只用 Python 标准库。

```bash
work=$(mktemp -d)
out="$work/biomount-0.3.0"
python scripts/distribution.py build --version 0.3.0 --out "$out"
python scripts/distribution.py verify "$out" --version 0.3.0
```

| 生成文件 | 核对内容 |
| --- | --- |
| `dist/biomount-0.3.0.tar.gz` 和 `dist/biomount-0.3.0-py3-none-any.whl` | 包名、版本、长描述的 MCP 标识、两套 CLI 入口和 `biomount/` 下运行文件的一致性 |
| `recipes/biomount/meta.yaml` | 版本、源码包地址和该份源码包的真实 SHA-256 |
| `server.json` | GitHub 命名空间、具体 PyPI 版本、stdio 传输和离线参数 |
| `SHA256SUMS` | 上述四份文件的摘要，命令另输出这份清单的 `manifest_sha256` |

跨机器交接时，使用相同版本的脚本与模板，并从独立可信渠道取得清单摘要。为 `verify` 增加 `--expect "$TRUSTED_MANIFEST_SHA256"`。缺少独立摘要时只能检查内部一致性。验证器不导入待检包。核验通过后再安装。

```bash
python -m venv "$work/install"
. "$work/install/bin/activate"
cd "$work"
python -m pip install --no-index --no-deps "$out"/dist/*.whl
python -m pip check
bm --mode offline admin check
for cmd in watch claim verify serve; do bm "$cmd" --help; done
```

在仓库外安装可排除工作目录源码遮蔽已安装包的问题。[快速上手](quickstart.md) 提供完整的离线公告审计和条件复核。默认发行包覆盖标准库核心。列式存储、原生分析引擎及外部 Rust 增量工具有独立依赖。

## 正式发布前的分工

1. **PyPI**　维护者先确定名称与发布权限，将 `pyproject.toml` 和 `biomount/__init__.py` 更新到同一正式版本，审核变更并创建相符的受保护标签。[打包流程](../.github/workflows/package.yml) 在常规运行中生成 `channel-review` 供检查。只有维护者手动指定匹配的正式版本、通过已配置的 `pypi` 环境审批且满足 [Trusted Publishing](https://docs.pypi.org/trusted-publishers/)，才会请求上传 `distributions` 中的 Python 文件。正式流程使用 `build --from-dist dist`，将配方绑定到实际待发包。重复构建的源码包摘要可能变化。
2. **Bioconda**　先确认官方 PyPI 上的源码包与已审核摘要相符。根据 [Bioconda 贡献指南](https://bioconda.github.io/contributor/guidelines.html)，将生成的 `recipes/biomount/meta.yaml` 放入 bioconda-recipes 工作副本，检查名称冲突、构建与测试结果，再由维护者提交评审。配方使用 `noarch: python`，同时检查 `biomount` 和 `bm`。生成配方不代表已通过 Bioconda 构建。
3. **MCP Registry**　[PyPI 所有权校验](https://modelcontextprotocol.io/registry/package-types#pypi-packages) 读取正式包长描述中的 `mcp-name` 标识。它须与 [server.json](../distribution/server.json) 的 `io.github.HERRY423/biomount` 完全一致。持有对应 [GitHub 命名空间](https://modelcontextprotocol.io/registry/authentication) 的维护者可用 `mcp-publisher validate "$out/server.json"` 检查，再决定是否登记。启动参数对应 `biomount --mode offline serve`。运行时的离线策略只约束 Biomount，客户端安装包时可能访问索引。

已预装 uv 的测试机可直接用本地 wheel 检查 MCP 初始化，无需登录或访问索引。

```bash
printf '%s\n' '{"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-06-18","clientInfo":{"name":"check","version":"0"},"capabilities":{}}}' |
  uvx --offline --no-index --find-links "$out/dist" biomount@0.3.0 --mode offline serve
```

响应中的 `result.serverInfo.name` 和 `version` 应分别为 `biomount`、`0.3.0`。本地构建工具没有上传、提交配方或注册服务器的命令。
