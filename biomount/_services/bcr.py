"""Create or replay a local Biomount Claim Receipt and its RO-Crate. No upload."""

import argparse
from datetime import date, datetime, timezone
import json
from pathlib import Path
import re
from typing import NamedTuple

from . import __version__, attest, claim_signing, claim_v3, claims, drift, execution, feed_signature, policy
from .projects import json_bytes
from .recheck import _private_output
from .snapshots import Snapshot, digest, safe_path
from .workspace import Workspace

PREDICATE = "https://biomount.dev/claim/v1"
METADATA = "ro-crate-metadata.json"
STATEMENT = "statement.json"
SIGNATURE = "statement.sig"


class _Engine(NamedTuple):
    name: str
    version: str
    software_sha256: str


# Computed independently with execution.claim_kernel() at the 0.4.0 release.
# Never copy an arbitrary implementation identity out of a receipt.
_V040 = _Engine("Biomount", "0.4.0", "ca66369e2b98a2c05417b9ac91801a31d628f3cf93ad29de93bf4770b5a84326")
_RULES_040 = "8297c03fdf0e329defdfc0ddacca01cf758214ba60f7085dc7de4b2941479daf"


def _historical_engine():
    if execution.CLAIM_SEMANTICS != "1.0" or execution.claim_kernel().rules_sha256 != _RULES_040:
        raise ValueError("incompatible 0.4.0 comparison rules")
    return _V040


def session_engine(legacy_reader, *, quantitative=False):
    """Only a live, reconstructed session chooses the session receipt dialect."""
    from . import evaluator
    pin = evaluator.receipt_pin(quantitative=quantitative)
    if legacy_reader is not None:
        if legacy_reader not in (evaluator.SESSION_040, evaluator.LINKED_040, evaluator.EARLIER_LINKED,
                                 evaluator.EARLIER, evaluator.INITIAL):
            raise ValueError("unsupported historical session reader")
        return _historical_engine()
    return _Engine("Biomount session evaluator", evaluator.QUANTITATIVE if quantitative else evaluator.SEMANTICS, pin)


def _references(doc, files):
    """Index identifiers on resolved leaves. The read sets retain the exact source and pointer."""
    reads = json.loads(files["baseline.reads.json"])["reads"]
    references = {}
    for key, node in doc["proof_tree"].items():
        if node["operator"] != "predicate" or node.get("reason"):
            continue
        selector = node["selector"]
        entity = reads[node["baseline"]["receipt"]]["selection"]["entity"] or {}
        ids = []
        for field, pattern, prefix in (
            ("vrs_id", r"(ga4gh:VA\.[A-Za-z0-9_-]{32})", ""),
            ("refget", r"(SQ\.[A-Za-z0-9_-]{32})", "ga4gh:"),
            ("hgnc_id", r"(?:HGNC:)?([1-9][0-9]*)", "hgnc:"),
            ("ensembl_gene_id", r"(ENSG[0-9]{11})(?:\.[0-9]+)?", "ensembl:"),
        ):
            match = re.fullmatch(pattern, str(entity.get(field, "")))
            if match:
                ids.append(prefix + match[1])
        for field, prefix in (("variation_id", "clinvar:"), ("pmid", "pubmed:"), ("transcript", "ensembl:")):
            if field in selector:
                ids.append(prefix + str(selector[field]))
        if selector["field"] == "workflow.cell" and entity.get("curie"):
            ids.append(entity["curie"])
        if ids:
            references[key] = sorted(set(ids))
    return references


def _metadata(doc, issued, signed, engine):
    """Link the local proof files and external snapshot entities without embedding source records."""
    def ref(key):
        return {"@id": key}

    names = ["rules.json", *claims.GRAPH_FILES, STATEMENT]
    if signed:
        names.append(SIGNATURE)
    inputs = [ref("#" + side) for side in doc["snapshots"]]
    results = [ref(name) for name in claims.GRAPH_FILES]
    graph = [
        {"@id": METADATA, "@type": "CreativeWork", "about": ref("./"),
         "conformsTo": ref("https://w3id.org/ro/crate/1.1")},
        {"@id": "./", "@type": "Dataset", "name": "Biomount Claim Receipt " + doc["evaluation_id"],
         "description": "Claim evaluation with field receipts. Supply both frozen snapshots for full replay.",
         "datePublished": issued, "license": "Source terms apply. No redistribution rights granted.",
         "conformsTo": ref(PREDICATE), "mainEntity": ref("rules.json"),
         "mentions": ref("#evaluation"), "hasPart": list(map(ref, names))},
        {"@id": PREDICATE, "@type": "CreativeWork", "name": "Biomount Claim Receipt 1.0.0"},
        {"@id": "#language", "@type": "ComputerLanguage", "name": "Biomount Claim Graph", "version": "3"},
        {"@id": "#engine", "@type": ["SoftwareApplication", "prov:SoftwareAgent"], "name": engine.name,
         "softwareVersion": engine.version, "identifier": "sha256:" + doc["software_sha256"]},
        {"@id": "#evaluation", "@type": ["CreateAction", "prov:Activity"], "name": "Evaluate the claim graph",
         "instrument": ref("rules.json"), "object": inputs, "result": results,
         "prov:used": inputs + [ref("rules.json")], "prov:wasAssociatedWith": ref("#engine"),
         "prov:generated": results},
    ]

    def parameter(name):
        ref_id = "#parameter-" + name.lstrip("#")
        graph.append({"@id": ref_id, "@type": "FormalParameter", "name": name,
                      "additionalType": "Dataset" if name.startswith("#") else "File",
                      "workExample": ref(name)})
        return ref(ref_id)

    ports = {name: parameter(name) for name in [item["@id"] for item in inputs + results]}
    for side, pin in doc["snapshots"].items():
        graph.append({"@id": "#" + side, "@type": ["Dataset", "prov:Entity"],
                      "name": side + " snapshot", "identifier": "bio://snapshot/" + pin + "/",
                      "exampleOfWork": ports["#" + side]})
    for name in names:
        item = {"@id": name, "@type": ["File", "prov:Entity"], "name": name}
        if name == "rules.json":
            item["@type"].extend(["SoftwareSourceCode", "ComputationalWorkflow"])
            item.update(programmingLanguage=ref("#language"), softwareRequirements=ref("#engine"),
                        input=[ports["#" + side] for side in doc["snapshots"]],
                        output=[ports[key] for key in claims.GRAPH_FILES])
        elif name in claims.GRAPH_FILES:
            item["exampleOfWork"] = ports[name]
            item["prov:wasGeneratedBy"] = ref("#evaluation")
        graph.append(item)
    terms = {"prov": "http://www.w3.org/ns/prov#", "ComputationalWorkflow": "https://bioschemas.org/ComputationalWorkflow",
             "FormalParameter": "https://bioschemas.org/FormalParameter",
             "input": "https://bioschemas.org/terms/input", "output": "https://bioschemas.org/terms/output"}
    return {"@context": ["https://w3id.org/ro/crate/1.1/context", terms], "@graph": graph}


def _member(root, name, limit):
    path = safe_path(root, name)
    if not path.is_file():
        raise ValueError("missing receipt file " + name)
    with path.open("rb") as stream:
        data = stream.read(limit + 1)
    if not data or len(data) > limit:
        raise ValueError("empty or oversized receipt file " + name)
    return data


def _issued(args):
    value = args.date
    if value is None and args.verify:
        # The date is a publisher assertion. Never read paths or trust settings from a crate.
        try:
            value = json.loads(_member(args.verify.resolve(), METADATA, 65536))["@graph"][1]["datePublished"]
        except (KeyError, IndexError, TypeError, RecursionError) as exc:
            raise ValueError("invalid crate metadata") from exc
    elif value is None:
        value = datetime.now(timezone.utc).date().isoformat()
    if not isinstance(value, str) or date.fromisoformat(value).isoformat() != value:
        raise ValueError("expected YYYY-MM-DD")
    return value


def _statement(doc, files, issued, identity):
    predicate = {
        "version": "1.0.0", "datePublished": issued,
        **{k: doc[k] for k in ("evaluation_id", "rules_sha256", "software_sha256", "snapshots",
                              "drift_id", "semantics", "summary")},
        "claims": [{k: row[k] for k in ("id", "root", "status")} for row in doc["claims"]],
        "references": _references(doc, files),
    }
    if identity:
        predicate["sshPrincipal"] = identity
    subjects = [{"name": name, "digest": {"sha256": digest(data)}} for name, data in sorted(files.items())]
    return {"_type": "https://in-toto.io/Statement/v1", "predicateType": PREDICATE, "subject": subjects,
            "predicate": predicate}


def _trust(args, statement, files):
    blob = files[STATEMENT]
    if args.key:
        files[SIGNATURE] = claim_signing.sign("bcr", blob, args.identity, args.key)
        return {"signed_by": args.identity}
    if args.allowed_signers:
        trusted = attest._external(args.verify.resolve(), args.allowed_signers)
        files[SIGNATURE] = _member(args.verify.resolve(), SIGNATURE, 65536)
        claim_signing.verify("bcr", blob, args.identity, trusted, files[SIGNATURE])
        return {"verified_signer": args.identity}
    if args.sigstore_bundle:
        trusted = attest._external(args.verify.resolve(), args.trusted_root)
        return feed_signature._verify(statement, args.sigstore_bundle, trusted, args.certificate_identity, STATEMENT)
    return {}


def materialize(snaps, report, spec, issued, identity=None, *, engine=None):
    """Use identical statement bytes for local exports and pinned handoffs."""
    engine = engine or _Engine("Biomount", __version__, execution.claim_kernel().software_sha256)
    result, files = claim_v3.evaluate(snaps, report, spec, _receipt_engine=engine)
    doc = json.loads(files["claims.json"])
    if doc["redacted"] or doc["contains_sample_data"]:
        raise ValueError("cannot export redacted claims")
    files["rules.json"] = json_bytes(spec)
    claim_v3.parse(files["rules.json"])
    files[METADATA] = json_bytes(_metadata(doc, issued, bool(identity), engine))
    statement = _statement(doc, files, issued, identity)
    if "discovery" in report:
        statement["predicate"]["discovery"] = report["discovery"]
    files[STATEMENT] = json_bytes(statement)
    if "discovery" in report and len(files[STATEMENT]) > claim_v3.MAX_BYTES:
        raise ValueError("linked proof exceeds browser limits, split the study")
    pin = digest(files[STATEMENT])
    return result, files, statement, pin


def _run(args, prepared=None, engine=None):
    if bool(args.current) != bool(args.baseline):
        raise ValueError("use --baseline with --current, or --workspace alone")
    if args.verify and args.verify.is_symlink():
        raise ValueError("expected a local receipt directory")
    if args.out:
        _private_output(args.out)
    ssh = (args.identity, args.key, args.allowed_signers)
    cosign = (args.sigstore_bundle, args.trusted_root, args.certificate_identity)
    if any(x is not None for x in cosign):
        if any(x is not None for x in ssh) or not args.verify or not all(cosign):
            raise ValueError("Sigstore verification needs a bundle, root and exact certificate identity alone")
    if any(x is not None for x in ssh):
        if not args.identity or not (args.key if args.out else args.allowed_signers):
            raise ValueError("use --identity with --key to sign or --allowed-signers to verify")
    issued = _issued(args)
    if prepared is not None:
        snaps, report, spec = prepared
    elif args.workspace:
        view = Workspace(args.workspace)
        report = view.verify(replay=True)
        snaps = view.snapshots
    else:
        snaps = {"baseline": Snapshot(args.baseline), "current": Snapshot(args.current)}
        report = drift.compare(**snaps)
    if not all(claims.public_snapshot(s) for s in snaps.values()):
        raise ValueError("public claim receipts cannot include private or sample-derived evidence")
    if prepared is None:
        spec = claims.load_rules(args.rules, snaps["baseline"].root)
    if spec["format"] != claim_v3.FORMAT:
        raise ValueError("migrate legacy rules with bm claim v3 migrate")
    if args.verify and engine is None:
        # A standard snapshot receipt can request only the known old dialect.
        # Recompute every proof, subject hash, metadata byte and signature below.
        archived = claims._decode(_member(args.verify.resolve(), METADATA, 65536))
        if not isinstance(archived, dict) or not isinstance(archived.get("@graph"), list):
            raise ValueError("invalid crate metadata")
        if any(isinstance(row, dict) and row.get("@id") == "#engine" and
               row.get("identifier") == "sha256:" + _V040.software_sha256 for row in archived["@graph"]):
            engine = _historical_engine()
    result, files, statement, pin = materialize(snaps, report, spec, issued, args.identity, engine=engine)
    if args.expect is not None and args.expect != result["evaluation_id"]:
        raise ValueError("claim evaluation differs from expected digest")
    if args.expect_statement is not None and args.expect_statement != pin:
        raise ValueError("statement differs from expected digest")
    trust = _trust(args, statement, files)
    claims.publish(files, args.out, args.verify)
    return {**result, "statement_sha256": pin, "replayed": bool(args.verify), **trust}


def main(argv, *, prepared=None, engine=None):
    parser = argparse.ArgumentParser(prog="bm publish", description=__doc__, allow_abbrev=False,
        epilog="With a study lock, use bm publish --locked biomount.lock --out crate, "
               "then bm publish --locked biomount.lock --verify crate.")
    if prepared is None:
        source = parser.add_mutually_exclusive_group(required=True)
        source.add_argument("--workspace", type=Path)
        source.add_argument("--baseline", type=Path)
        parser.add_argument("--current", type=Path)
        parser.add_argument("--rules", type=Path, required=True)
    else:
        parser.set_defaults(current=None, baseline=None)
    target = parser.add_mutually_exclusive_group(required=True)
    target.add_argument("--out", type=Path, help="new local RO-Crate directory")
    target.add_argument("--verify", type=Path, help="replay against both snapshots and compare every byte")
    parser.add_argument("--date", help="crate date YYYY-MM-DD, defaults to today in UTC when creating")
    parser.add_argument("--expect", help="independently pinned evaluation ID")
    parser.add_argument("--expect-statement", help="independent SHA-256 of statement.json")
    parser.add_argument("--identity", help="OpenSSH principal")
    keys = parser.add_mutually_exclusive_group()
    keys.add_argument("--key", type=Path)
    keys.add_argument("--allowed-signers", type=Path)
    parser.add_argument("--sigstore-bundle", type=Path, help="detached Cosign blob bundle for statement.json")
    parser.add_argument("--trusted-root", type=Path, help="independently trusted Sigstore root")
    parser.add_argument("--certificate-identity", help="exact GitHub Actions signing identity")
    with policy.mount("offline"):
        result = _run(parser.parse_args(argv), prepared, engine)
    print(json.dumps(result, indent=2))
    return 0
