"""Offline, evidence-backed requests for independent review. There is no submission transport."""

import argparse
import csv
from datetime import datetime, timezone
import io
import json
import math
import os
from pathlib import Path
import re
import tempfile

from .. import advisory_store, attest, claim_signing, claims, drift, execution, policy, row_evidence
from ..discovery import at
from ..projects import json_bytes
from ..readset import ReadSet
from ..recheck import _atomic, _safe_output
from ..snapshots import Snapshot, digest, safe_path

FORMAT = "biomount.contribution.v1"
MAX_FILE = 4 * 1024**2
DOI = re.compile(r"10\.[0-9]{4,9}/[-._;()/:A-Za-z0-9+]{1,240}")
TOKEN = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,95}")
TEMPLATE = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/submission_templates/SubmissionTemplate.xlsx"
TEMPLATE_SHA = "7d94ac9d92e8c31c9b589f6044bc3e388ab29f5c2f6d6feeee111aee8b799781"


def _public(snapshot):
    snapshot.verify()
    spec = json.loads(snapshot.read("project.json")[1])
    if snapshot.contains_sample_data or spec.get("privacy", "open") not in ("open", "offline"):
        raise ValueError("private or sample-derived evidence cannot be contributed")


def _mapping(row):
    # ClinVar full spreadsheet 5.1. Column W accepts dbSNP/OMIM, never a VCV.
    chrom, pos, ref, alt = (row.get(k) for k in ("chrom", "pos_vcf", "ref_vcf", "alt_vcf"))
    snv = (re.fullmatch(r"[1-9]|1[0-9]|2[0-2]|X|Y|MT", chrom or "") and type(pos) is int and pos > 0
           and ref in ("A", "C", "G", "T") and alt in ("A", "C", "G", "T") and ref != alt)
    return {
        "variation_id": row["variation_id"], "assembly": row["assembly"],
        "coordinates": "check_snv" if snv else "manual_definition_required",
        "Variant": {
            "F Chromosome": chrom if snv else None, "G Start": pos if snv else None,
            "H Stop": pos if snv else None, "I Reference allele": ref if snv else None,
            "J Alternate allele": alt if snv else None, "AB Condition ID type": None,
            "AC Condition ID value": None, "AH Germline classification": None, "AJ Date last evaluated": None,
            "AM Classification citations": None, "AR Collection method": None, "AS Allele origin": None,
            "AT Affected status": None,
        },
    }


def _counterexample(args, current):
    from .action_cache import action_key

    if not (args.baseline and args.claim and args.rules):
        raise ValueError("a historical counterexample requires --baseline, --rules and --claim")
    baseline = Snapshot(args.baseline)
    _public(baseline)
    from .. import claim_v3
    rules = claims.read_rules(args.rules.read_bytes())
    key = action_key(baseline, current, rules, container_sha256=args.container_sha256)
    snaps = {"baseline": baseline, "current": current}
    _, files = claims.evaluate(snaps, drift.compare(**snaps), rules)
    result = json.loads(files["claims.json"])
    graph = rules["format"] == claim_v3.FORMAT
    rows = claim_v3.presentation(result) if graph else result["claims"]
    row = next((r for r in rows if r["id"] == args.claim), None)
    if result["redacted"] or not row or row["status"] != "now_false":
        raise ValueError("expected a public claim with a replayed true-to-false transition")
    reads = {s: json.loads(files[s + ".reads.json"])["reads"] for s in snaps}
    steps, mappings = [], {}
    # Under negation, a predicate becoming true can make the claim false.
    # Record changed leaves without attributing causality to any one of them.
    changed = [i for i, term in enumerate(row["premises"], 1) if term["baseline"]["pass"] != term["current"]["pass"]]
    for index in changed:
        term = row["premises"][index - 1]
        step = {k: term[k] for k in ("field", "op", "value", "variation_id", "stratum",
                                      "template", "dataset", "min_an", "vrs_id") if k in term}
        step["premise"] = index
        if graph:
            step["evaluation_pointer"] = f"/claims/{rows.index(row)}/root"
            step["node_sha256"] = execution.digest(term["node"])
            step["selector_sha256"] = execution.digest(rules["nodes"][term["node"]])
        else:
            step["evaluation_pointer"] = row["proof_tree"]["children"][index - 1]["ref"]
        for side, snap in snaps.items():
            observed = term[side]
            entry = reads[side][observed["receipt"]]
            sel = entry["selection"]
            # Retain only the typed measurement and the hashes needed to trace the delivery.
            step[side] = {**observed, "record_sha256": sel["record_sha256"],
                          "payload_sha256": sel["payload_sha256"], "delivered": entry["delivered"]}
            if "variation_id" in term:
                record = json.loads(snap.read(sel["path"])[1])
                variant = at(record, observed["pointer"].rsplit("/", 1)[0])
                acc = variant.get("vcv")
                if acc and re.fullmatch(rf"VCV{term['variation_id']:09d}\.[1-9][0-9]*", acc):
                    step[side]["vcv"] = acc
                if side == "current":
                    mappings[term["variation_id"]] = _mapping(variant)
        steps.append(step)
    proof = {k: result[k] for k in ("snapshots", "evaluation_id", "rules_sha256",
                                    "software_sha256", "drift_id")}
    proof.update(kind="historical_counterexample", action_key=key, action="claim_evaluation",
                 container_sha256=args.container_sha256, claim_sha256=execution.digest(args.claim),
                 read_sets_sha256={s: digest(files[s + ".reads.json"]) for s in snaps})
    proof["changed_premises" if graph else "failed_premises"] = steps
    if graph:
        proof["root_sha256"] = execution.digest(row["root"])
    extra = {}
    if mappings:
        extra["clinvar-scv.json"] = json_bytes({
            "template": TEMPLATE, "template_sha256": TEMPLATE_SHA, "version": "5.1",
            "status": "incomplete", "rows": list(mappings.values()),
            "review": "请核对组装、坐标和原始记录。疾病、提交者判读及独立依据均须由有资质的提交人补充。",
        })
    return proof, extra


def _family(raw, cell, feature):
    table = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""), delimiter="\t", strict=True)
    fields = table.fieldnames or []
    if len(set(fields)) != len(fields) or not {"cell_type", "feature_id", "p_value", "q_value"} <= set(fields):
        raise ValueError("expected unique supplement columns cell_type, feature_id, p_value and q_value")
    family = {}
    for row in table:
        if None in row or None in row.values():
            raise ValueError("incomplete supplement row")
        if row["cell_type"] != cell:
            continue
        ident = row["feature_id"]
        if not ident or ident in family or row.get("status", "tested") != "tested":
            raise ValueError("expected unique tested features in the supplement family")
        try:
            p, q = float(row["p_value"]), float(row["q_value"])
        except ValueError:
            raise ValueError("missing or nonnumeric supplement probability") from None
        if not (0 <= p <= 1 and 0 <= q <= 1):
            raise ValueError("invalid supplement probability")
        family[ident] = p, q
    if feature not in family:
        raise ValueError("supplement lacks the selected feature")
    values = sorted(((cell, gene), p) for gene, (p, _) in family.items())
    adjusted = 1.
    for rank, ((_, gene), p) in enumerate(sorted(values, key=lambda r: r[1], reverse=True)):
        adjusted = min(adjusted, p * len(values) / (len(values) - rank))
        if gene == feature:
            return execution.digest(values), family[feature][1], adjusted


def _supplement(args, current):
    if (not all((args.result, args.doi, args.expect_table, args.gene))
            or not DOI.fullmatch(args.doi) or not TOKEN.fullmatch(args.gene)
            or not TOKEN.fullmatch(args.cell_type) or not 0 <= args.atol <= 1
            or not re.fullmatch(r"transcriptome/[A-Za-z0-9_.-]+/differential\.tsv", args.result)):
        raise ValueError("provide --doi, --expect-table, --gene and a frozen differential.tsv in --result")
    with args.supplement.open("rb") as stream:
        raw = stream.read(64 * 1024**2 + 1)
    if len(raw) > 64 * 1024**2 or digest(raw) != args.expect_table:
        raise ValueError("supplement is too large or differs from --expect-table")
    row = {"feature_id": args.gene, "cell_type": args.cell_type}
    try:
        family, reported, adjusted = _family(raw, args.cell_type, args.gene)
    except csv.Error:
        raise ValueError("malformed supplement table") from None
    path, selector = row_evidence.from_path(args.result, row, "q_value")
    record = json.loads(current.read(path)[1])
    chosen = row_evidence.resolve(current, path, record, selector)
    meta = chosen["evidence"]
    _, frozen = row_evidence.decision(chosen, None)
    if family != meta["family_sha256"] or not math.isclose(frozen, adjusted, rel_tol=1e-12):
        raise ValueError("the tested family, raw p values or adjustment method differ")
    if abs(reported - adjusted) <= args.atol or abs(reported - frozen) <= args.atol:
        raise ValueError("no q-value discrepancy beyond the supplied absolute tolerance")
    engine = record["design"].get("engine", "permutation")
    if engine not in ("permutation", "DESeq2", "edgeR"):
        raise ValueError("unsupported frozen differential engine")

    def consume(block):
        if json.loads(block) != frozen:
            raise ValueError("delivered q-value differs from the checked row")
        return len(block)

    with tempfile.TemporaryDirectory() as tmp:
        ledger = ReadSet(current, Path(tmp) / "reads.json", private=True)
        receipt = ledger.deliver(args.result, consume, row=row, column="q_value")
        ledger.cite(args.result, None, "bh-check", row=row, column="q_value")
        ledger.verified(require=["bh-check"])
        reads_sha = digest(ledger.path.read_bytes())
    inputs = {"action": "supplement_bh_check.v1", "snapshot_id": current.id,
              "frozen_engine": engine, "result_path_sha256": execution.digest(args.result),
              "software_sha256": execution.implementation().software_sha256, "doi": args.doi,
              "supplement_sha256": args.expect_table, "atol": args.atol, **row}
    proof = {**inputs, "action_key": execution.digest(inputs), "kind": "bh_discrepancy",
             "receipt": receipt, "reads_sha256": reads_sha, **meta, "reported_q": reported,
             "recomputed_q": adjusted, "frozen_q": frozen, "absolute_difference": abs(reported - adjusted)}
    text = (f"Draft for review of DOI {args.doi}\n\n"
            f"For {args.cell_type} / {args.gene}, the supplied table reports q={reported}. "
            f"Applying Benjamini-Hochberg to the matching {meta['family_size']} tested p-values "
            f"gives q={adjusted}. The frozen table gives q={frozen}. "
            "Could you confirm the correction method, test family and rounding used for this entry? "
            "The table's provenance and relationship to the paper still need independent confirmation.\n\n"
            f"Table SHA-256 {args.expect_table}\nAction key {proof['action_key']}\n")
    return proof, {"pubpeer.txt": text.encode()}


def _nanopub(proof, evidence_id):
    """A TriG nanopublication draft about this comparison, not a clinical assertion."""
    if proof["kind"] == "historical_counterexample":
        assertion = (f'b:predicateTransition "true to false" ; b:claim <urn:sha256:{proof["claim_sha256"]}> ; '
                     f'b:evaluation <urn:sha256:{proof["evaluation_id"]}>')
        sources = list(proof["snapshots"].values())
    else:
        assertion = (f'b:reportedQ {proof["reported_q"]} ; b:bhQ {proof["recomputed_q"]} ; '
                     f'b:feature "{proof["feature_id"]}" ; b:cellType "{proof["cell_type"]}"')
        sources = [proof["snapshot_id"], proof["supplement_sha256"]]
    refs = ", ".join(f"<urn:sha256:{v}>" for v in sources)
    return f"""@prefix np: <http://www.nanopub.org/nschema#> .
@prefix prov: <http://www.w3.org/ns/prov#> .
@prefix b: <https://github.com/HERRY423/Biomount#> .
@prefix : <urn:sha256:{evidence_id}#> .

:head {{
  :np a np:Nanopublication ; np:hasAssertion :assertion ;
      np:hasProvenance :provenance ; np:hasPublicationInfo :pubinfo .
}}
:assertion {{ :comparison {assertion} . }}
:provenance {{
  :assertion prov:wasDerivedFrom {refs} ;
      prov:wasGeneratedBy <urn:sha256:{proof['action_key']}> .
}}
:pubinfo {{ :np b:status "draft" ; b:evidence <urn:sha256:{evidence_id}> . }}
""".encode()


def _generate(args):
    if not args.public or not args.current:
        raise ValueError("replay requires --public and --current")
    current = Snapshot(args.current)
    _public(current)
    if args.supplement:
        if args.rules or args.claim or args.baseline or args.container_sha256:
            raise ValueError("choose a claim transition or a supplement check")
        proof, files = _supplement(args, current)
    else:
        if args.doi or args.expect_table or args.gene or args.result:
            raise ValueError("missing --supplement")
        proof, files = _counterexample(args, current)
    files["evidence.json"] = json_bytes(proof)
    files["nanopub.trig"] = _nanopub(proof, digest(files["evidence.json"]))
    notice = ("历史记录使原先的前提不再成立。请核对版本、字段和适用范围。版本变化本身不能证明来源有误。"
              if args.baseline else
              "按补充表的原始 p 值复算 BH 校正结果与表中 q 值不同。请核查论文出处、检验集合、方法和舍入精度。")
    files["README.md"] = (
        "# 本地核对草稿\n\n" + notice + "\n\n请审核披露许可。公开标识及其组合可能暴露研究兴趣。"
        "本包不含临床判读，不可直接提交。签名只确认文件出处和完整性。人工审核凭据另行保存。\n"
    ).encode()
    if any(len(data) > MAX_FILE for data in files.values()):
        raise ValueError("draft too large, review one smaller claim")
    receipt = {"format": FORMAT, "state": "draft", "kind": proof["kind"], "author": args.identity,
               "action_key": proof["action_key"], "files": {name: digest(data) for name, data in files.items()}}
    return receipt, files


def _output(path):
    root = path.resolve()
    _safe_output(root)
    if (path.is_symlink() or root.exists() or advisory_store._root() in (root, *root.parents)
            or any((p / "receipt.json").exists() for p in root.parents)):
        raise ValueError("use a new destination outside the public registry and existing evidence")
    root.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    return root


def _draft(args):
    if (args.key is None) != (args.identity is None):
        raise ValueError("supply both --key and --identity")
    root = _output(args.out)
    receipt, files = _generate(args)
    raw = files["receipt.json"] = json_bytes(receipt)
    if args.key:
        files["receipt.sig"] = claim_signing.sign("contribution", raw, args.identity, attest._external(root, args.key))
    with tempfile.TemporaryDirectory(dir=root.parent) as tmp:
        folder = Path(tmp) / "draft"
        folder.mkdir(mode=0o700)
        for name, data in files.items():
            _atomic(folder / name, data)
        folder.rename(root)
    return {"draft_id": digest(raw), "state": "draft", "kind": receipt["kind"], "signed": bool(args.key)}


def _read(path, limit=MAX_FILE):
    if not path.is_file() or path.is_symlink() or path.stat().st_size > limit:
        raise ValueError("expected a bounded, regular contribution file")
    return path.read_bytes()


def _verify(args):
    root = args.directory.resolve()
    raw = _read(safe_path(root, "receipt.json"))
    if digest(raw) != args.expect:
        raise ValueError("unexpected draft digest")
    receipt = json.loads(raw)
    if (not isinstance(receipt, dict) or not isinstance(receipt.get("files"), dict)
            or set(receipt) != {"author", "kind", "format", "action_key", "files", "state"}):
        raise ValueError("malformed draft receipt")
    signed = receipt["author"] is not None
    names = {"README.md", "nanopub.trig", "evidence.json"}
    if receipt["kind"] == "bh_discrepancy":
        names.add("pubpeer.txt")
    elif receipt["kind"] == "historical_counterexample":
        if "clinvar-scv.json" in receipt["files"]:
            names.add("clinvar-scv.json")
    else:
        raise ValueError("unknown draft type")
    allowed = names | {"receipt.json"} | ({"receipt.sig"} if signed else set())
    if (args.directory.is_symlink() or receipt["format"] != FORMAT or receipt["state"] != "draft"
            or raw != json_bytes(receipt) or set(receipt["files"]) != names or {p.name for p in root.iterdir()} != allowed
            or any(digest(_read(safe_path(root, name))) != receipt["files"][name] for name in names)):
        raise ValueError("draft contents do not match the receipt")
    if signed:
        if args.identity != receipt["author"] or not args.allowed_signers:
            raise ValueError("expected the trusted author and --allowed-signers")
        claim_signing.verify("contribution", raw, args.identity, attest._external(root, args.allowed_signers),
                             _read(safe_path(root, "receipt.sig"), 65536))
    elif args.identity or args.allowed_signers or args.action == "approve" or args.approval:
        raise ValueError("only signed drafts support authenticated review")
    return {"state": "draft", "draft_id": args.expect, "kind": receipt["kind"], "signed": signed}


def _approval(args, result):
    root = args.directory.resolve()
    trust = attest._external(root, args.allowed_signers)
    data = {"format": "biomount.review-approval.v1", "draft_id": result["draft_id"],
            "decision": "approved_for_manual_followup", "reviewer": args.reviewer}
    if args.action == "approve":
        path = _output(args.out)
        data["reviewed_at"] = datetime.now(timezone.utc).isoformat()
        signature = claim_signing.sign("approval", json_bytes(data), args.reviewer, attest._external(root, args.key))
    else:
        approval = _read(args.approval, 65536)
        signed = json.loads(approval)
        if (not isinstance(signed, dict) or not isinstance(signed.get("signature"), str)
                or not isinstance(signed.get("reviewed_at"), str)):
            raise ValueError("malformed approval")
        data["reviewed_at"] = signed["reviewed_at"]
        signature = signed["signature"].encode("ascii")
        if (json_bytes({**data, "signature": signed["signature"]}) != approval or
                datetime.fromisoformat(data["reviewed_at"]).tzinfo is None):
            raise ValueError("approval does not refer to this draft and reviewer")
    claim_signing.verify("approval", json_bytes(data), args.reviewer, trust, signature)
    if args.action == "approve":
        with os.fdopen(os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600), "wb") as out:
            out.write(json_bytes({**data, "signature": signature.decode("ascii")}))
    result["state"] = data["decision"]


def _inputs(p, required):
    p.add_argument("--public", action="store_true", required=required,
                   help="confirm these inputs and the projected differences are cleared for disclosure")
    p.add_argument("--current", type=Path, required=required)
    p.add_argument("--baseline", type=Path)
    p.add_argument("--rules", type=Path)
    p.add_argument("--claim")
    p.add_argument("--container-sha256")
    p.add_argument("--result", help="snapshot-relative transcriptome/.../differential.tsv")
    p.add_argument("--supplement", type=Path, help="independent tested family TSV with raw p and reported BH q")
    p.add_argument("--expect-table")
    p.add_argument("--doi")
    p.add_argument("--gene", "--feature", help="exact feature_id from both tables")
    p.add_argument("--cell-type", default="bulk")
    p.add_argument("--atol", type=float, default=1e-8)


def command(argv):
    p = argparse.ArgumentParser(prog="bm exp contribute", description=__doc__, allow_abbrev=False)
    actions = p.add_subparsers(dest="action", required=True)
    for name in ("draft", "verify", "approve"):
        sub = actions.add_parser(name, allow_abbrev=False)
        sub.add_argument("--identity", required=name == "approve", help="draft author principal")
        if name != "approve":
            _inputs(sub, name == "draft")
        if name != "verify":
            sub.add_argument("--key", type=Path, required=name == "approve")
            sub.add_argument("--out", type=Path, required=True)
        if name != "draft":
            sub.add_argument("directory", type=Path)
            sub.add_argument("--expect", required=True, help="independently checked draft ID")
            sub.add_argument("--allowed-signers", type=Path, required=name == "approve")
            sub.add_argument("--reviewer", required=name == "approve")
        if name == "verify":
            sub.add_argument("--approval", type=Path)
    args = p.parse_args(argv)
    with policy.mount("offline"):
        if args.action == "draft":
            result = _draft(args)
        else:
            result = _verify(args)
            if args.action == "verify":
                if bool(args.approval) != bool(args.reviewer):
                    raise ValueError("verify an approval using both --reviewer and --approval")
                result["replayed"] = False
                if any((args.current, args.public, args.baseline, args.rules, args.supplement,
                        args.gene, args.claim, args.doi, args.result, args.container_sha256, args.expect_table)):
                    if digest(json_bytes(_generate(args)[0])) != args.expect:
                        raise ValueError("draft differs from independent replay")
                    result["replayed"] = True
            if args.action == "approve" or args.approval:
                _approval(args, result)
    print(json.dumps(result, indent=2))
    return 0
