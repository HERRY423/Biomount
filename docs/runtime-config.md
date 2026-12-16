# Running independent configurations in Python

Use one explicit runtime per trusted caller. This works in a notebook or service without a filesystem mount. The example reads a bundled gene record offline. No network connection or API key is required.

~~~python
from pathlib import Path
from tempfile import TemporaryDirectory

from biomount import policy
from biomount.config import RuntimeConfig, current_config, runtime
from biomount.server import call_tool

with TemporaryDirectory() as folder:
    root = Path(folder)
    cfg = RuntimeConfig(mode="offline", data_dir=root / "data", cache_dir=root / "cache")
    with runtime(cfg):
        assert current_config() is cfg
        assert policy.current().mode == "offline"
        result = call_tool("gene_lookup", {"gene": "HBB"}, deadline=None)
        assert not result.get("isError"), result
        print(result["structuredContent"]["symbol"])
~~~

## Import scope

Use the documented `biomount` imports in the example. The `bm` CLI keeps experiments under `bm exp`, but the Python package still includes the `experimental` directory on its module search path for compatibility with older imports. A caller can import these modules directly. The demo does not load them. Deployment policies that forbid experimental code must account for the files shipped in the wheel.

## Settings and policy

- Imports defer reading the configuration environment, gene panel and HTTP worker settings. The first unscoped access to `CONFIG` loads the process default once. `RuntimeConfig.from_env()` reads a fresh snapshot each time. Pass a mapping to replace the environment as the source of settings, for example `RuntimeConfig.from_env({"BIOMOUNT_MODE": "offline"})`.
- `RuntimeConfig(...)` takes explicit values and uses the standard defaults for omitted fields, including `mode="open"`. Settings are frozen. Use `dataclasses.replace(cfg, ...)` for a variation. Secret fields are excluded from the representation. Never serialize a settings object or print its attributes for diagnostics.
- `current_config()` gives the selected settings. Check `policy.current().mode` for the **effective** mode. Process and enclosing privacy restrictions still apply. The strictest of `open`, `private` and `offline` wins. Legacy local privacy enforces offline access. A nested project cannot undo its parent's denial of public identifiers. Enter the runtime first, then pass the project to `call_tool` or enter `policy.mount(project=project)`.
- Existing `CONFIG.field = value` assignments replace the active settings snapshot. Outside an explicit scope such writes affect process defaults. Avoid changing these defaults while work is running. Assign whole collections for genes and local hosts.

## Scope and limits

Each entry clears the inherited call provenance and pinned dataset, catalog and advisory selections. Exiting restores them even on an exception. HTTP and aggregation worker pools, SQLite cache connections, in-flight requests, failure caches and upstream metrics belong to the scope. Background work that already started can finish under its original settings after the caller returns. Exiting a scope does not cancel work or erase its output. Keep storage available until pending operations have finished.

Use separate absolute `data_dir` and `cache_dir` paths and a distinct egress ledger per caller. The ledger defaults to a file under the cache directory. Setting identical paths intentionally shares on-disk data, including persisted HTTP responses. VEP workers belong to their runtime, including when two scopes point at the same data directory. NCBI throttling remains process-wide.

Python context variables propagate to asyncio tasks and Biomount's request workers. Enter a separate runtime inside each independently configured task. Use `biomount.config.submit_runtime(executor, fn, *args)` for thread jobs that can outlive the scope. The last completed or cancelled job releases the scoped pools and SQLite connections. A raw context copy does not extend their lifetime. Arbitrary native threads and subprocesses may use their own defaults. Keep request objects with explicit secrets within their originating scope.

This API coordinates cooperating code in one process. It cannot block direct socket calls, environment access or shared file reads by other code. Use separate processes and OS-enforced storage and network policies for mutually untrusted callers. An explicit runtime passes its own project, snapshot and settings to the mounted core. Catalog mmap limits, external programs and system proxy settings remain process concerns.

Run `python -m pytest -q tests/test_runtime_config.py` for the offline regression checks.
