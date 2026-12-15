"""Immutable settings, lazy legacy defaults and context-local runtime resources."""

from __future__ import annotations

from contextlib import ExitStack, contextmanager
from contextvars import ContextVar, copy_context
from dataclasses import dataclass, field, replace
from functools import lru_cache
import math
import os
import threading
from pathlib import Path

# A curated default gene panel projected as files under resources/bio/gene/<SYMBOL>/.
# Clinically and experimentally common genes (hereditary cancer, oncology drivers,
# cardiogenetics, lipid genes, classic Mendelian loci). Override with BIOMOUNT_GENES.
DEFAULT_GENES = (
    "TP53 BRCA1 BRCA2 PALB2 ATM CHEK2 PTEN CDH1 STK11 APC MLH1 MSH2 MSH6 PMS2 "
    "RB1 VHL NF1 EGFR KRAS NRAS BRAF PIK3CA ERBB2 ALK RET MET MYC IDH1 IDH2 "
    "CFTR LDLR APOB PCSK9 MYBPC3 MYH7 SCN5A KCNQ1 HBB DMD SMN1"
).split()


def _float(env, name: str, default: float) -> float:
    try:
        return float(env.get(name, default))
    except ValueError:
        return default


def _genes(env) -> list[str]:
    path = env.get("BIOMOUNT_GENES_FILE")
    raw = ""
    if path and Path(path).is_file():
        raw = Path(path).read_text()
    elif env.get("BIOMOUNT_GENES"):
        raw = env["BIOMOUNT_GENES"]
    if not raw:
        return list(DEFAULT_GENES)
    out: list[str] = []
    for token in raw.replace(",", " ").split():
        token = token.strip().upper()
        if token and not token.startswith("#") and token not in out:
            out.append(token)
    return out


def privacy_mode(value):
    mode = value.strip().lower()
    if mode in ("local", "offline", "strict", "true", "1"):
        return True
    if mode in ("online", "false", "0"):
        return False
    raise ValueError("BIOMOUNT_PRIVACY must be local or online")


ENSEMBL = {"ensembl_url": "https://rest.ensembl.org", "ensembl_grch37_url": "https://grch37.rest.ensembl.org"}


@dataclass(frozen=True)
class RuntimeConfig:
    """Settings for one trusted caller. Use from_env() to read environment overrides."""

    mode: str = "open"
    private: bool = False
    local_hosts: frozenset[str] = frozenset()
    data_dir: Path = field(default_factory=lambda: Path.home() / ".local" / "share" / "biomount")
    cache_dir: Path = field(default_factory=lambda: Path.home() / ".cache" / "biomount")
    prefer: str = "local"
    ledger_path: str | None = None
    ledger_key: str | None = field(default=None, repr=False)
    hgnc_tsv: str | None = None
    reference_dir: str | None = None
    l0_snapshot: str | None = None
    l0_snapshot_id: str | None = None
    deadline_s: float = 4.0
    http_timeout_s: float = 60.0
    cache_ttl_s: float = 7 * 86400
    clinvar_counts_ttl_s: float = 7 * 86400
    clinvar_index: str | None = None
    genes: tuple[str, ...] = tuple(DEFAULT_GENES)
    ncbi_api_key: str = field(default="", repr=False)
    contact_email: str = field(default="", repr=False)
    ensembl_url: str = field(default=ENSEMBL["ensembl_url"], repr=False)
    ensembl_grch37_url: str = field(default=ENSEMBL["ensembl_grch37_url"], repr=False)
    gnomad_dataset: str = "gnomad_r4"
    max_region_bp: int = 1_000_000
    workers: int = 16
    project: str | None = None
    snapshot: str | None = None
    language: str = "en"
    _explicit_endpoints: frozenset[str] = field(default=frozenset(), repr=False)

    def __post_init__(self):
        from .policy import mode_name
        mode_name(self.mode)
        if not isinstance(self.private, bool):
            raise ValueError("private must be a boolean")
        if any(type(n) is not int or n < 1 for n in (self.workers, self.max_region_bp)):
            raise ValueError("workers and max_region_bp must be positive integers")
        if any(not math.isfinite(t) or t < 0 for t in
               (self.deadline_s, self.http_timeout_s, self.cache_ttl_s, self.clinvar_counts_ttl_s)):
            raise ValueError("durations must be finite non-negative numbers")
        if isinstance(self.local_hosts, str) or isinstance(self.genes, str):
            raise ValueError("use a collection of local hosts or genes")
        object.__setattr__(self, "_explicit_endpoints", frozenset(self._explicit_endpoints))
        object.__setattr__(self, "genes", tuple(self.genes))
        object.__setattr__(self, "local_hosts", frozenset(h.strip().lower() for h in self.local_hosts if h.strip()))
        for name in ("data_dir", "cache_dir"):
            object.__setattr__(self, name, Path(getattr(self, name)))
        for name in ENSEMBL:
            object.__setattr__(self, name, getattr(self, name).rstrip("/"))

    @classmethod
    def from_env(cls, env=None):
        """Parse a fresh snapshot. An explicit mapping replaces the environment."""
        env = dict(os.environ if env is None else env)
        get = env.get
        return cls(
            private=privacy_mode(get("BIOMOUNT_PRIVACY", "online")), mode=get("BIOMOUNT_MODE", "open"),
            local_hosts=get("BIOMOUNT_LOCAL_HOSTS", "").split(","), genes=_genes(env),
            **{k: env["BIOMOUNT_" + k.upper()] for k in ("data_dir", "cache_dir") if "BIOMOUNT_" + k.upper() in env},
            prefer=get("BIOMOUNT_PREFER", "local"), ledger_path=get("BIOMOUNT_EGRESS_LEDGER"),
            ledger_key=get("BIOMOUNT_LEDGER_KEY"), hgnc_tsv=get("BIOMOUNT_HGNC_TSV"),
            reference_dir=get("BIOMOUNT_REFERENCE_DIR"), clinvar_index=get("BIOMOUNT_CLINVAR_INDEX"),
            l0_snapshot=get("BIOMOUNT_L0_SNAPSHOT"), l0_snapshot_id=get("BIOMOUNT_L0_ID"),
            deadline_s=_float(env, "BIOMOUNT_DEADLINE", 4.0), http_timeout_s=_float(env, "BIOMOUNT_HTTP_TIMEOUT", 60.0),
            cache_ttl_s=_float(env, "BIOMOUNT_CACHE_TTL_DAYS", 7.0) * 86400,
            clinvar_counts_ttl_s=_float(env, "BIOMOUNT_CLINVAR_COUNTS_TTL_DAYS", 7.0) * 86400,
            ncbi_api_key=get("NCBI_API_KEY", ""), contact_email=get("BIOMOUNT_EMAIL", ""),
            **{k: get("BIOMOUNT_" + k.upper(), default) for k, default in ENSEMBL.items()},
            _explicit_endpoints=frozenset(k for k in ENSEMBL if "BIOMOUNT_" + k.upper() in env),
            gnomad_dataset=get("BIOMOUNT_GNOMAD_DATASET", "gnomad_r4"),
            max_region_bp=int(_float(env, "BIOMOUNT_MAX_REGION_BP", 1_000_000)),
            workers=int(_float(env, "BIOMOUNT_WORKERS", 16)),
            project=get("BIOMOUNT_PROJECT"), snapshot=get("BIOMOUNT_SNAPSHOT"),
            language=get("BIOMOUNT_LANG", "en"),
        )

    def child_env(self):
        """Export just this explicit configuration for a trusted child CLI."""
        env = {k: v for k, v in os.environ.items() if not k.startswith("BIOMOUNT_") and k != "NCBI_API_KEY"}
        if self.ncbi_api_key:
            env["NCBI_API_KEY"] = self.ncbi_api_key
        for key in ("mode", "data_dir", "cache_dir", "prefer", "ledger_key", "hgnc_tsv", "reference_dir",
                    "l0_snapshot", "clinvar_index", "gnomad_dataset", "max_region_bp", "workers", "project", "snapshot"):
            value = getattr(self, key)
            if value is not None:
                env["BIOMOUNT_" + key.upper()] = str(value)
        for key, default in ENSEMBL.items():
            if key in self._explicit_endpoints or getattr(self, key) != default:
                env["BIOMOUNT_" + key.upper()] = getattr(self, key)
        for key, value in dict(privacy="local" if self.private else "online", lang=self.language,
                               local_hosts=",".join(sorted(self.local_hosts)), genes=",".join(self.genes),
                               egress_ledger=self.ledger_path, l0_id=self.l0_snapshot_id, deadline=self.deadline_s,
                               http_timeout=self.http_timeout_s, cache_ttl_days=self.cache_ttl_s / 86400,
                               clinvar_counts_ttl_days=self.clinvar_counts_ttl_s / 86400, email=self.contact_email).items():
            if value is not None:
                env["BIOMOUNT_" + key.upper()] = str(value)
        return env


_default = None
_default_lock = threading.RLock()
_active = ContextVar("biomount_config", default=None)


def current_config() -> RuntimeConfig:
    global _default
    config = _active.get()
    if config is not None:
        return config
    if _default is None:
        with _default_lock:
            if _default is None:
                _default = RuntimeConfig.from_env()
    return _default


class Config:
    """Compatibility facade. Existing attribute assignments replace a snapshot atomically."""

    @property
    def restricted(self):
        from .policy import current
        return current().mode != "open"

    def __getattr__(self, name):
        return getattr(current_config(), name)

    @property
    def __dict__(self):
        # patch.object needs to identify attributes as local to restore nested overrides.
        return vars(current_config()).copy()

    def __setattr__(self, name, value):
        global _default
        config = _active.get()
        if config is not None:
            _active.set(replace(config, **{name: value}))
        else:
            with _default_lock:
                _default = replace(current_config(), **{name: value})


CONFIG = Config()


class _Resources:
    def __init__(self):
        self.lock = threading.RLock()
        self.items = {}
        self.cleanup = ExitStack()
        self.owners = 1  # runtime() plus one reference per submitted job

    def release(self, _future=None):
        with self.lock:
            self.owners -= 1
            if self.owners:
                return
            self.items.clear()
        # The last release can run on a pool thread. Never join it, or hold
        # the registry lock across a close that may acquire another lock.
        self.cleanup.close()


_process_resources = _Resources()
_resources = ContextVar("biomount_resources", default=_process_resources)


def scoped():
    return _resources.get() is not _process_resources


_render_lang = ContextVar("biomount_render_lang", default=None)


@contextmanager
def render_language(language):
    """Replay the original presentation without changing the caller's settings."""
    token = _render_lang.set(language)
    try:
        yield
    finally:
        _render_lang.reset(token)


@lru_cache(maxsize=1)
def _chinese():
    import csv
    with Path(__file__).with_name("data").joinpath("zh.tsv").open(encoding="utf-8", newline="") as handle:
        return dict(csv.reader(handle, delimiter="\t"))


def msg(template, *values):
    """Translate fixed templates only. Never translate caller data or identifiers."""
    language = _render_lang.get() or (CONFIG.language if scoped() else os.getenv("BIOMOUNT_LANG", "en"))
    if language.lower().split("-")[0].split("_")[0] == "zh":
        template = _chinese().get(template, template)
    return template.format(*values) if values else template


def submit_runtime(pool, fn, *args):
    """Keep a scope alive for queued, running and nested work, even past exit."""
    resources = _resources.get()
    if resources is _process_resources:
        return pool.submit(copy_context().run, fn, *args)
    with resources.lock:
        if not resources.owners:
            raise RuntimeError("runtime has closed")
        resources.owners += 1
    try:
        future = pool.submit(copy_context().run, fn, *args)
    except BaseException:
        resources.release()
        raise
    # Unlike a finally inside fn, this also runs on pre-start cancellation.
    future.add_done_callback(resources.release)
    return future


def runtime_resource(name, key, factory, *, close=None):
    """Lazily share an object among workers of this scope, never across runtimes."""
    resources = _resources.get()
    with resources.lock:
        if not resources.owners:
            raise RuntimeError("runtime has closed")
        if name not in resources.items or resources.items[name][0] != key:
            obj = factory()
            if close is not None and resources is not _process_resources:
                # A worker can still hold an earlier configuration's resource.
                resources.cleanup.callback(close, obj)
            resources.items[name] = key, obj
        return resources.items[name][1]


_pin_defaults = {}


def runtime_pin(name, *, default):
    """Register a context-local data selection that must not cross runtime boundaries."""
    pin = ContextVar(name, default=default)
    _pin_defaults[pin] = default
    return pin


# A call may outlive its initiating context. Its workers retain copies of both
# the policy and the resource references until their background work finishes.
call_context = ContextVar("biomount_ctx", default=None)


@contextmanager
def runtime(config: RuntimeConfig):
    """Bind a fresh scope and restore the caller, including its provenance, on exit."""
    from . import policy
    if not isinstance(config, RuntimeConfig):
        raise TypeError("runtime requires a RuntimeConfig")
    # Keep process-level privacy restrictions even for the first explicit scope.
    # Do not load unrelated global paths, credentials or gene files to find them.
    parent = _active.get() or _default
    mode = parent.mode if parent else os.environ.get("BIOMOUNT_MODE", "open")
    legacy = parent.private if parent else privacy_mode(os.environ.get("BIOMOUNT_PRIVACY", "online"))
    pins = [(var, var.set(_pin_defaults[var])) for var in copy_context() if var in _pin_defaults]
    # start_call may set this variable even when the parent has never made a call.
    pins.append((call_context, call_context.set(None)))
    resources = _Resources()
    scope = _resources.set(resources)
    active = _active.set(config)
    try:
        with policy.mount(mode, legacy=legacy, _fresh_runtime=True):
            yield config
    finally:
        _active.reset(active)
        _resources.reset(scope)
        for var, token in reversed(pins):
            var.reset(token)
        resources.release()
