"""Build an offline OCI review copy or draft local issues after signed-feed verification."""

import argparse
from collections import defaultdict
from contextlib import contextmanager
import hashlib
import json
from pathlib import Path
import tempfile

from biomount import execution, observatory, policy, watch_lock
from biomount.advisory_audit import Index
from biomount.feed_signature import LIMIT
from biomount.feed_sync import MAX_FILES, MAX_PACK, SIGNATURE
from biomount.projects import json_bytes
from biomount.recheck import _private_output
from scripts.living_paper import replay


@contextmanager
def authenticated(args, folder, signature):
    if not args.expect or not (
        (args.trusted_root and not any((args.signature, args.identity, args.allowed_signers)))
        or (not args.trusted_root and signature and args.identity and args.allowed_signers)
    ):
        raise ValueError("pin a release and choose exactly one signature policy")
    with observatory.watch_index(
        folder, expect=args.expect, require_full=not args.exercise, trusted_root=args.trusted_root,
        signature=signature, identity=args.identity, allowed_signers=args.allowed_signers,
        max_age_days=args.max_age_days,
    ) as index:
        if not index.info["current_events"] or not index.info["allele_projection"]:
            raise ValueError("expected current notices and ClinVar allele projection")
        yield index


def _read(path, limit):
    if path.is_symlink() or not path.is_file():
        raise ValueError("expected regular input")
    with path.open("rb") as stream:
        raw = stream.read(limit + 1)
    if not 0 < len(raw) <= limit:
        raise ValueError("unexpected input size")
    return raw


def _pack(args, target, staging):
    """Only package the bytes that pass signature and Parquet verification in private staging."""
    blobs = target / "layout/blobs/sha256"
    blobs.mkdir(parents=True)

    def blob(data, media, name=None):
        sha = hashlib.sha256(data).hexdigest()
        path = blobs / sha
        if not path.exists():
            path.write_bytes(data)
        desc = {"digest": "sha256:" + sha, "size": len(data), "mediaType": media}
        if name:
            desc["annotations"] = {"org.opencontainers.image.title": name}
        return desc

    source = args.release
    manifest = observatory._manifest(source, args.expect, not args.exercise)
    names = {"manifest.json": observatory.MAX_MANIFEST}
    names.update({"objects/" + obj["sha256"] + ".parquet": obj["bytes"]
                  for item in manifest["sources"].values() for obj in item["objects"]})
    if args.trusted_root:
        names[SIGNATURE] = LIMIT
    if (source.is_symlink() or {p.name for p in source.iterdir()} - {"objects", *names}
            or len(names) + bool(args.signature) > MAX_FILES):
        raise ValueError("unexpected release contents")
    (staging / "objects").mkdir(parents=True)
    layers, size = [], 0
    for name, limit in names.items():
        raw = _read(source / name, limit)
        size += len(raw)
        if size > MAX_PACK:
            raise ValueError("release exceeds size limit")
        (staging / name).write_bytes(raw)
        kind = "application/json" if name.endswith(".json") else "application/vnd.apache.parquet"
        layers.append(blob(raw, kind, name))
    signature = None
    if args.signature:
        signature = staging.parent / "manifest.sig"
        raw = _read(args.signature, 65536)
        signature.write_bytes(raw)
        layers.append(blob(raw, "application/octet-stream", "manifest.sig"))
    with authenticated(args, staging, signature) as leads:
        info = leads.info
    observed = info["observed"]
    manifest_type = "application/vnd.oci.image.manifest.v1+json"
    annotations = {"org.opencontainers.image.created": observed + "T00:00:00Z",
                   "dev.biomount.release": args.expect, "dev.biomount.scope": info["scope"],
                   "dev.biomount.trust": "openssh-local" if signature else "sigstore",
                   "dev.biomount.purpose": "offline-review"}
    document = {"schemaVersion": 2, "mediaType": manifest_type, "annotations": annotations,
                "artifactType": "application/vnd.biomount.observatory.v1",
                "config": blob(b"{}", "application/vnd.oci.empty.v1+json"), "layers": layers}
    desc = blob(json_bytes(document), manifest_type)
    desc["annotations"] = {"org.opencontainers.image.ref.name": "review"}
    (target / "layout/oci-layout").write_bytes(json_bytes({"imageLayoutVersion": "1.0.0"}))
    (target / "layout/index.json").write_bytes(json_bytes({"schemaVersion": 2, "manifests": [desc]}))
    metadata = {"title": f"Biomount Observatory | {observed}", "version": args.expect,
                "publication_date": observed, "resource_type": {"id": "dataset"},
                "description": "Observed differences and current notices for four source projections."}
    result = {"release_id": args.expect, "oci_digest": desc["digest"], "layers": len(layers),
              "trust": annotations["dev.biomount.trust"], "scope": info["scope"], "published": False}
    (target / "deposit-draft.json").write_bytes(json_bytes({
        **result, "metadata": metadata, "doi": None,
        "pending": ["creators", "source rights", "attribution", "publication date", "approval"]}))
    return result


class _Pairs:
    """Preserve claim/output pairs on lines with several references and claims."""

    def __init__(self, lock):
        self.lock, self.digest, self.links = lock, lock.digest, {}

    def on_reference(self, line, ref):
        pairs = []
        for claim, output in sorted(self.lock.on_reference(line, ref)):
            token = execution.digest([line, ref, claim, output])
            self.links[token] = claim, output
            pairs.append((token, output))
        return pairs

    def finish(self, checksum):
        self.lock.finish(checksum)


def _issues(args, target):
    if not args.expect_lock or not args.expect_evaluation:
        raise ValueError("independently pin the lock and evaluation")
    with authenticated(args, args.release, args.signature) as observations:
        snaps, spec, doc, _ = replay(args.baseline, args.current, args.rules, args.expect_evaluation)
        index = Index({"feed_id": args.expect}, observations=observations)
        links = _Pairs(watch_lock.load(args.lock, args.expect_lock))
        paper = index.mentions(args.paper, bindings=links, labels=True)
        baseline = index.scan(snaps["baseline"], labels=True, rules=spec)
        trust = "openssh-local" if args.signature else "sigstore"
        scope = observations.info["scope"]
    status = {row["id"]: row["status"] for row in doc["claims"]}
    if any(name not in status for name, _ in links.links.values()):
        raise ValueError("lock refers to an unknown claim")
    overlap = {(f["advisory_id"], name) for f in baseline["findings"] for name in f["claims"]}
    traces = defaultdict(set)
    for row in paper["findings"]:
        for token in row["claims"]:
            name, output = links.links[token]
            lead = row["advisory_id"]
            if status[name] == "now_false" and (lead, name) in overlap:
                traces[name].add((lead, row["record"], output))
    for name, rows in sorted(traces.items()):
        key = execution.digest([args.expect, links.digest, doc["evaluation_id"], name])
        trace = sorted(rows)
        graph = ["graph LR", f'  C["{name} · now_false"]']
        for i, (lead, line, output) in enumerate(trace):
            graph.append(f'  L{i}["{lead[:12]} / {line}"] -. review .-> C --> F{i}["{output}"]')
        body = (f"<!-- biomount-{key} -->\nLocal review only · {trust} · {scope}\n\n"
                f"Signed observation `{args.expect}` selected this claim for review. "
                f"Snapshot replay `{doc['evaluation_id']}` found it newly false. "
                "Check the cause and the declared outputs manually.\n\n"
                "```mermaid\n" + "\n".join(graph) + "\n```\n")
        draft = {"key": key, "state": "draft", "title": f"Review {name} after evidence update", "body": body,
                 "trace": trace, "release_id": args.expect, "lock_id": links.digest,
                 "evaluation_id": doc["evaluation_id"], "snapshots": doc["snapshots"]}
        (target / (key + ".json")).write_bytes(json_bytes(draft))
    return {"drafts": len(traces), "published": False, "trust": trust, "scope": scope,
            "summary": doc["summary"], "unresolved_dependencies": baseline["summary"]["unresolved_dependencies"]}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument("operation", choices=["pack", "issues"])
    for field in ("release", "out", "signature", "allowed-signers", "trusted-root",
                  "paper", "lock", "rules", "baseline", "current"):
        p.add_argument("--" + field, type=Path, required=field in ("release", "out"))
    p.add_argument("--expect", required=True)
    p.add_argument("--expect-lock")
    p.add_argument("--expect-evaluation")
    p.add_argument("--identity")
    p.add_argument("--max-age-days", type=int, default=14)
    p.add_argument("--exercise", action="store_true", help="also accept signed sample candidates")
    args = p.parse_args(argv)
    review = (args.paper, args.lock, args.rules, args.baseline, args.current, args.expect_lock, args.expect_evaluation)
    if args.operation == "issues" and not all(review) or args.operation == "pack" and any(review):
        p.error("supply paper, lock, rules, both snapshots and both extra pins only for issues")
    dest = args.out.resolve()
    _private_output(dest)
    if args.out.is_symlink() or dest.exists():
        raise ValueError("choose a fresh output directory")
    dest.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with policy.mount("offline"), tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        staged = Path(tmp) / "review"
        staged.mkdir(mode=0o700)
        result = _issues(args, staged) if args.operation == "issues" else _pack(args, staged, Path(tmp) / "release")
        staged.rename(dest)
    print(json.dumps(result))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
