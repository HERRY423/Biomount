"""In-process, offline entry points. Keep evidence readers lazy at package import."""

from os import PathLike
from pathlib import Path
from types import SimpleNamespace
from typing import Any, Literal, Optional, Sequence, TYPE_CHECKING, TypedDict, Union, cast

_Path = Union[str, PathLike[str]]


class _ReleaseDetails(TypedDict, total=False):
    sigstore: dict[str, str]
    openssh_sha256: str
    since: str
    release_ids: list[str]
    earliest_observation: str


class _Observatory(_ReleaseDetails):
    release_id: str
    scope: Literal["full", "sample"]
    observed: str
    pinned: bool
    current_events: bool
    allele_projection: bool
    reference_windows: bool


class _ResolverDetails(TypedDict, total=False):
    mode: Literal["observatory"]
    literal_links: int
    no_delta_match: int
    probe_overlaps: int
    negative_scope: str
    vrs_version: str
    reference_version_sha256: str
    clinvar_version_sha256: str
    clinvar_index_missing: int
    clinvar_unmapped: int


class _Normalization(_ResolverDetails):
    assembly: Optional[Literal["GRCh37", "GRCh38"]]
    records: int
    provided_identifiers: int
    alleles: int
    multiallelic_records: int
    partial_records: int
    normalized: int
    clinvar_links: int
    failures: dict[str, int]


class _AuditDetails(TypedDict, total=False):
    demo: dict[str, Any]
    observatory: _Observatory
    normalization: _Normalization
    literature_notices: dict[str, int]
    clinvar_changes: dict[str, int]
    vcf_annotations: dict[str, int]


class WatchAudit(_AuditDetails):
    format: str
    feed_id: str
    audit_id: str
    baseline: str
    input_kind: str
    local_labels: bool
    software_sha256: str
    dependencies_sha256: Optional[str]
    readset_sha256: Optional[str]
    summary: dict[str, int]
    findings: list[dict[str, Any]]


class ClaimEvaluation(TypedDict):
    format: str
    evaluation_id: str
    rules_sha256: str
    software_sha256: str
    snapshots: dict[str, str]
    drift_id: str
    contains_sample_data: bool
    redacted: bool
    summary: dict[str, int]
    claims: list[dict[str, Any]]


class _Memo(TypedDict, total=False):
    profile: Literal["annotated_memo"]
    verified_evidence_sha256: str
    narrative_sha256: str
    narrative_verified: bool
    guarded_symbols: list[str]


class ReportProof(_Memo):
    format: str
    report_id: str
    evaluation_id: str
    scope: str
    rules_sha256: str
    snapshots: dict[str, str]
    machine_grounded: bool
    human_endorsed: bool
    coverage: list[dict[str, Any]]
    bindings: list[dict[str, Any]]
    files: dict[str, str]


def _path(value: Optional[_Path]) -> Optional[Path]:
    return None if value is None else Path(value)


def watch(
    path: Optional[_Path] = None, *, demo: bool = False,
    project: Optional[_Path] = None, snapshot: Optional[_Path] = None,
    manuscript: Optional[_Path] = None, vcf: Optional[_Path] = None, name: Optional[str] = None,
    assembly: Optional[Literal["GRCh37", "GRCh38"]] = None,
    stream: Optional[str] = None, revision: Optional[str] = None,
    observatory: Optional[_Path] = None, expect: Optional[str] = None,
    trusted_root: Optional[_Path] = None, sigstore_bundle: Optional[_Path] = None,
    signature: Optional[_Path] = None, identity: Optional[str] = None, allowed_signers: Optional[_Path] = None,
    max_age_days: Optional[int] = None, allow_sample: bool = False, local_reference: bool = False,
    since: Optional[str] = None, prior: Sequence[tuple[_Path, str]] = (),
    claims: Optional[_Path] = None, expect_lock: Optional[str] = None, rules: Optional[_Path] = None,
    dependencies: Optional[_Path] = None, read_set: Optional[_Path] = None,
    out: Optional[_Path] = None, html: Optional[_Path] = None, show_local_labels: bool = False,
    draft: bool = False,
) -> WatchAudit:
    """Check one local input or the bundled demo and return the complete audit.

    Supply a path for format detection, one explicit input keyword, a registered
    name or demo=True. Use since="YYYY-MM" with a verified Observatory history.
    The same feed trust, coverage and label rules apply as in bm watch. Optional
    private artifacts are written only to new paths. Treat the return value as
    sensitive even when local labels are suppressed.
    """
    if TYPE_CHECKING:
        from biomount._feeds.advisory_cli import _execute_audit
    else:
        from .advisory_cli import _execute_audit

    if any(type(v) is not bool for v in (demo, allow_sample, local_reference, show_local_labels, draft)):
        raise TypeError("watch flags must be booleans")
    if demo + sum(v is not None for v in (path, project, snapshot, manuscript, vcf, name)) != 1:
        raise ValueError("provide exactly one input path, registered name or demo=True")
    for value in (name, stream, revision, expect, identity, since, expect_lock):
        if value is not None and (not isinstance(value, str) or not value.strip()):
            raise ValueError("watch names, dates and pins must be nonempty strings")
    if isinstance(prior, (str, bytes)) or not isinstance(prior, Sequence) or any(
        not isinstance(pair, (tuple, list)) or len(pair) != 2 or not isinstance(pair[1], str)
        for pair in prior
    ):
        raise ValueError("prior must be a sequence of (directory, release ID) pairs")
    if assembly not in (None, "GRCh37", "GRCh38"):
        raise ValueError("expected GRCh37 or GRCh38")
    if max_age_days is not None and (type(max_age_days) is not int or max_age_days < 0):
        raise ValueError("max_age_days must be a nonnegative integer")
    return _execute_audit(SimpleNamespace(
        path=_path(path), demo=demo, assembly=assembly, stream=stream, revision=revision,
        observatory=_path(observatory), expect=expect, trusted_root=_path(trusted_root),
        sigstore_bundle=_path(sigstore_bundle), signature=_path(signature), identity=identity,
        allowed_signers=_path(allowed_signers), max_age_days=max_age_days, allow_sample=allow_sample,
        local_reference=local_reference, since=since, prior=[(Path(p), pin) for p, pin in prior],
        claims=_path(claims), expect_lock=expect_lock, rules=_path(rules),
        dependencies=_path(dependencies), read_set=_path(read_set),
        out=_path(out), html=Path(html).absolute() if html is not None else None,
        show_local_labels=show_local_labels, project=_path(project), snapshot=_path(snapshot),
        manuscript=_path(manuscript), vcf=_path(vcf), name=name, all=False, draft=draft,
    ))


def _inputs(baseline, current, workspace, out, verify):
    if (baseline is None) != (current is None) or (workspace is None) == (baseline is None):
        raise ValueError("supply a baseline and current snapshot pair or one workspace")
    if out is not None and verify is not None:
        raise ValueError("choose creation or replay")


def _finish(files, actual, expect, out, verify):
    from biomount import claims

    if expect is not None and actual != expect:
        raise ValueError("unexpected result ID")
    if out is not None or verify is not None:
        claims.publish(files, _path(out), _path(verify))


def evaluate_claims(
    rules: _Path, *, baseline: Optional[_Path] = None, current: Optional[_Path] = None,
    workspace: Optional[_Path] = None, out: Optional[_Path] = None,
    verify: Optional[_Path] = None, expect: Optional[str] = None,
) -> ClaimEvaluation:
    """Evaluate JSON or .claim rules on verified snapshots. Return the claims.json document."""
    import json
    if TYPE_CHECKING:
        from biomount._evidence import claim_dsl
    else:
        from . import claim_dsl
    from biomount import claim_v3, claims, drift, policy
    from biomount.snapshots import Snapshot
    from biomount.workspace import Workspace

    _inputs(baseline, current, workspace, out, verify)
    with policy.mount("offline"):
        if workspace is not None:
            view = Workspace(workspace)
            comparison = view.verify(replay=True)
            snaps = view.snapshots
        else:
            snaps = {"baseline": Snapshot(baseline), "current": Snapshot(current)}
            comparison = drift.compare(snaps["baseline"], snaps["current"])
        path = Path(rules)
        with path.open("rb") as stream:
            raw = stream.read(claim_v3.MAX_BYTES + 1)
        if len(raw) > claim_v3.MAX_BYTES:
            raise ValueError("oversized rules")
        spec = (claim_dsl.compile_rules(raw.decode("utf-8-sig"), snaps["baseline"].root)
                if path.suffix == ".claim" else claims.read_rules(raw))
        summary, files = claims.evaluate(snaps, comparison, spec)
        _finish(files, summary["evaluation_id"], expect, out, verify)
        return json.loads(files["claims.json"])


def build_report(
    rules: _Path, *, baseline: Optional[_Path] = None, current: Optional[_Path] = None,
    workspace: Optional[_Path] = None, template: Optional[str] = None, narrative: Optional[str] = None,
    citations: Optional[_Path] = None,
    out: Optional[_Path] = None, verify: Optional[_Path] = None, expect: Optional[str] = None,
) -> ReportProof:
    """Return proof.json for the strict template or default table.

    Optional narrative is an explicitly unverified note. Pass the same text
    and template on replay. Signing and legacy slots are outside this API.
    """
    from biomount import policy
    from biomount.report import ReportCompiler
    from biomount.workspace import Workspace

    _inputs(baseline, current, workspace, out, verify)
    with policy.mount("offline"):
        compiler = ReportCompiler(rules, baseline=_path(baseline), current=_path(current), citations=_path(citations),
                                  workspace=Workspace(workspace) if workspace is not None else None)
        text = compiler.anchored_table() if template is None else template
        proof, files = compiler.render(text, anchored=True, narrative=narrative)
        _finish(files, proof["report_id"], expect, out, verify)
        return cast(ReportProof, proof)


def _r_call():
    """Keep local paths and template text out of the command line."""
    import json
    import sys

    functions = {"watch": watch, "evaluate_claims": evaluate_claims, "build_report": build_report}
    try:
        operation, args = json.load(sys.stdin.buffer)
        result = functions[operation](**args)
        print(json.dumps(result, allow_nan=False))
    except Exception:
        raise SystemExit("Biomount rejected the request or could not verify local evidence.") from None
